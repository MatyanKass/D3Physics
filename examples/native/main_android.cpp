// Android: NativeActivity through native_app_glue, EGL, fingers and keys. This thread draws; the physics has its own.
#include <EGL/egl.h>
#include <android/configuration.h>
#include <android/input.h>
#include <android/log.h>
#include <android/native_activity.h>
#include <android/window.h>
#include <android_native_app_glue.h>
#include <dlfcn.h>
#include <jni.h>

#include <cmath>
#include <memory>

#include "app.h"

namespace app {
void logLine(const std::string& s) { __android_log_write(ANDROID_LOG_INFO, "D3Physics", s.c_str()); }
void* glProc(const char* name) { return reinterpret_cast<void*>(eglGetProcAddress(name)); }
}  // namespace app

using namespace app;

namespace {

struct Engine {
    android_app* android = nullptr;
    JNIEnv* env = nullptr;
    std::unique_ptr<App> app;
    EGLDisplay display = EGL_NO_DISPLAY;
    EGLConfig config = nullptr;
    EGLContext context = EGL_NO_CONTEXT;
    EGLSurface surface = EGL_NO_SURFACE;
    bool resumed = false, focused = false, made = false;
    View2D win;
    double asked = 0;

    bool canDraw() const { return resumed && surface != EGL_NO_SURFACE && made; }

    // ---- Java
    jmethodID method(const char* name, const char* type) {
        jclass c = env->GetObjectClass(android->activity->clazz);
        jmethodID m = c ? env->GetMethodID(c, name, type) : nullptr;
        if (env->ExceptionCheck()) { env->ExceptionClear(); m = nullptr; }
        if (c) env->DeleteLocalRef(c);
        return m;
    }
    void ok() { if (env->ExceptionCheck()) env->ExceptionClear(); }
    void askInsets() {
        const jmethodID m = method("safeInsets", "()[I");
        auto a = m ? static_cast<jintArray>(env->CallObjectMethod(android->activity->clazz, m)) : nullptr;
        ok();
        if (!a) return;
        jint v[4] = {};
        if (env->GetArrayLength(a) == 4) env->GetIntArrayRegion(a, 0, 4, v);
        env->DeleteLocalRef(a);
        for (int i = 0; i < 4; ++i) win.inset[i] = float(v[i]);
    }
    void askDevice() {   // now and then: every question is a call into Java
        jobject me = android->activity->clazz;
        if (const jmethodID m = method("refreshRate", "()F")) { win.hz = env->CallFloatMethod(me, m); ok(); }
        if (const jmethodID m = method("thermalStatus", "()I")) { win.thermal = env->CallIntMethod(me, m); ok(); }
        askInsets();
    }
    void askHeadroom() {   // the system answers this one at most every ten seconds
        if (const jmethodID m = method("thermalHeadroom", "()F")) { const float h = env->CallFloatMethod(android->activity->clazz, m); ok(); win.headroom = std::isfinite(h) ? h : -1; }
    }
    std::string askText(const char* what) {
        const jmethodID m = method(what, "()Ljava/lang/String;");
        auto s = m ? static_cast<jstring>(env->CallObjectMethod(android->activity->clazz, m)) : nullptr;
        ok();
        std::string out;
        if (!s) return out;
        if (const char* c = env->GetStringUTFChars(s, nullptr)) { out = c; env->ReleaseStringUTFChars(s, c); }
        env->DeleteLocalRef(s);
        return out;
    }

    void complain(const std::string& text) {
        logLine(text);
        jstring s = env->NewStringUTF(text.c_str());
        if (const jmethodID m = method("showError", "(Ljava/lang/String;)V")) env->CallVoidMethod(android->activity->clazz, m, s);
        ok();
        env->DeleteLocalRef(s);
    }

    // ---- EGL. The context outlives the window: when the app comes back nothing has to be made again.
    bool makeContext() {
        if (display == EGL_NO_DISPLAY) {
            display = eglGetDisplay(EGL_DEFAULT_DISPLAY);
            if (!eglInitialize(display, nullptr, nullptr)) { logLine("no EGL"); display = EGL_NO_DISPLAY; return false; }
        }
        if (!config) {
            constexpr EGLint kEs3 = 0x40;   // EGL_OPENGL_ES3_BIT_KHR
            const EGLint want[] = {EGL_SURFACE_TYPE, EGL_WINDOW_BIT, EGL_RENDERABLE_TYPE, kEs3, EGL_RED_SIZE, 8, EGL_GREEN_SIZE, 8, EGL_BLUE_SIZE, 8, EGL_NONE};
            EGLConfig all[64]; EGLint n = 0;
            if (!eglChooseConfig(display, want, all, 64, &n) || n < 1) { logLine("no EGL config"); return false; }
            config = all[0];
            for (EGLint i = 0; i < n; ++i) {   // no more than is needed: no depth, no samples, no alpha
                auto of = [&](EGLint what) { EGLint v = 0; eglGetConfigAttrib(display, all[i], what, &v); return v; };
                if (of(EGL_RED_SIZE) == 8 && of(EGL_ALPHA_SIZE) == 0 && of(EGL_DEPTH_SIZE) == 0 && of(EGL_SAMPLES) == 0) { config = all[i]; break; }
            }
        }
        if (context == EGL_NO_CONTEXT) {
            const EGLint a[] = {EGL_CONTEXT_CLIENT_VERSION, 3, EGL_NONE};
            context = eglCreateContext(display, config, EGL_NO_CONTEXT, a);
            if (context == EGL_NO_CONTEXT) { complain("Нет OpenGL ES 3.0"); return false; }
        }
        return true;
    }
    float bestRate() {
        const jobject me = android->activity->clazz;
        float r = 0;
        if (const jmethodID m = method("bestRate", "()F")) { r = env->CallFloatMethod(me, m); ok(); }
        return r;
    }
    void openWindow() {
        if (!android->window || !makeContext()) return;
        EGLint format = 0;
        eglGetConfigAttrib(display, config, EGL_NATIVE_VISUAL_ID, &format);
        ANativeWindow_setBuffersGeometry(android->window, 0, 0, format);
        surface = eglCreateWindowSurface(display, config, android->window, nullptr);
        if (surface == EGL_NO_SURFACE || !use()) { logLine("no window surface"); closeWindow(); return; }
        // tell the display how fast this app draws (Android 11 and newer)
        askDevice();
        using SetRate = int32_t (*)(ANativeWindow*, float, int8_t);
        if (const auto set = reinterpret_cast<SetRate>(dlsym(RTLD_DEFAULT, "ANativeWindow_setFrameRate"))) { const float best = bestRate(); if (best > 1) set(android->window, best, 0); logLine("display: " + std::to_string(win.hz) + " of " + std::to_string(best) + " Hz"); }
        eglSwapInterval(display, 1);
        if (!made && !(made = app->makeGl())) complain(win.device + "\n" + app->error);
    }
    bool use() {
        if (eglMakeCurrent(display, surface, surface, context)) return true;
        if (eglGetError() == EGL_CONTEXT_LOST) { lostContext(); return makeContext() && eglMakeCurrent(display, surface, surface, context); }
        return false;
    }
    void lostContext() {
        logLine("context lost");
        app->dropGl(true); made = false;
        eglMakeCurrent(display, EGL_NO_SURFACE, EGL_NO_SURFACE, EGL_NO_CONTEXT);
        eglDestroyContext(display, context); context = EGL_NO_CONTEXT;
    }
    void closeWindow() {
        if (display == EGL_NO_DISPLAY) return;
        eglMakeCurrent(display, EGL_NO_SURFACE, EGL_NO_SURFACE, EGL_NO_CONTEXT);
        if (surface != EGL_NO_SURFACE) eglDestroySurface(display, surface);
        surface = EGL_NO_SURFACE;
    }

    void draw() {
        EGLint w = 0, h = 0;
        eglQuerySurface(display, surface, EGL_WIDTH, &w); eglQuerySurface(display, surface, EGL_HEIGHT, &h);
        const double now = seconds();
        if (w != win.w || h != win.h || now - asked > 2) { asked = now; askDevice(); }
        static double heat = -100;
        if (now - heat > 12) { heat = now; askHeadroom(); win.power = askText("powerMode"); }
        win.w = w; win.h = h;
        app->frame(win, now);
        if (!eglSwapBuffers(display, surface)) {
            const EGLint e = eglGetError();
            if (e == EGL_CONTEXT_LOST) { lostContext(); closeWindow(); openWindow(); }
            else if (e == EGL_BAD_SURFACE || e == EGL_BAD_NATIVE_WINDOW) { closeWindow(); openWindow(); }
        }
    }
};

void onCommand(android_app* a, int32_t cmd) {
    Engine& e = *static_cast<Engine*>(a->userData);
    switch (cmd) {
        case APP_CMD_INIT_WINDOW: e.closeWindow(); e.openWindow(); break;
        case APP_CMD_TERM_WINDOW: e.closeWindow(); break;
        case APP_CMD_RESUME: e.resumed = true; e.app->pause(false); break;
        case APP_CMD_PAUSE: e.resumed = false; e.app->pause(true); break;
        case APP_CMD_LOST_FOCUS: e.focused = false; e.app->letGo(); break;   // a shade over the picture: it goes on
        case APP_CMD_GAINED_FOCUS: e.focused = true; e.asked = 0; break;
        case APP_CMD_CONFIG_CHANGED: e.asked = 0; e.win.density = float(std::max(120, AConfiguration_getDensity(a->config))) / 160; break;
        default: break;
    }
}

int32_t onInput(android_app* a, AInputEvent* ev) {
    Engine& e = *static_cast<Engine*>(a->userData);
    if (AInputEvent_getType(ev) == AINPUT_EVENT_TYPE_KEY) {
        const bool down = AKeyEvent_getAction(ev) == AKEY_EVENT_ACTION_DOWN;
        const int32_t code = AKeyEvent_getKeyCode(ev);
        if (code == AKEYCODE_BACK) {   // closes the table; otherwise Android does what it always does
            if (!e.app->testDone()) return 0;
            if (!down) e.app->key(Key::Back, true);
            return 1;
        }
        const struct { int32_t code; Key key; } map[] = {{AKEYCODE_W, Key::Up}, {AKEYCODE_DPAD_UP, Key::Up}, {AKEYCODE_S, Key::Down}, {AKEYCODE_DPAD_DOWN, Key::Down}, {AKEYCODE_A, Key::Left}, {AKEYCODE_DPAD_LEFT, Key::Left},
            {AKEYCODE_D, Key::Right}, {AKEYCODE_DPAD_RIGHT, Key::Right}, {AKEYCODE_SPACE, Key::Hand}, {AKEYCODE_SHIFT_LEFT, Key::Nitro}, {AKEYCODE_C, Key::Car}, {AKEYCODE_F, Key::Ball}, {AKEYCODE_B, Key::Blast},
            {AKEYCODE_X, Key::Crates}, {AKEYCODE_T, Key::Slow}, {AKEYCODE_V, Key::Cam}, {AKEYCODE_R, Key::Upright}, {AKEYCODE_N, Key::Reset}, {AKEYCODE_M, Key::Sound}};
        for (const auto& m : map) if (m.code == code) { if (AKeyEvent_getRepeatCount(ev) == 0) e.app->key(m.key, down); return 1; }
        return 0;
    }
    if (AInputEvent_getType(ev) != AINPUT_EVENT_TYPE_MOTION) return 0;
    const int32_t action = AMotionEvent_getAction(ev), what = action & AMOTION_EVENT_ACTION_MASK;
    const size_t i = size_t(action & AMOTION_EVENT_ACTION_POINTER_INDEX_MASK) >> AMOTION_EVENT_ACTION_POINTER_INDEX_SHIFT;
    switch (what) {
        case AMOTION_EVENT_ACTION_DOWN: case AMOTION_EVENT_ACTION_POINTER_DOWN: e.app->finger(AMotionEvent_getPointerId(ev, i), true, AMotionEvent_getX(ev, i), AMotionEvent_getY(ev, i)); break;
        case AMOTION_EVENT_ACTION_UP: case AMOTION_EVENT_ACTION_POINTER_UP: e.app->finger(AMotionEvent_getPointerId(ev, i), false, 0, 0); break;
        case AMOTION_EVENT_ACTION_MOVE: for (size_t k = 0; k < AMotionEvent_getPointerCount(ev); ++k) e.app->move(AMotionEvent_getPointerId(ev, k), AMotionEvent_getX(ev, k), AMotionEvent_getY(ev, k)); break;
        case AMOTION_EVENT_ACTION_CANCEL: e.app->letGo(); break;
        default: return 0;
    }
    return 1;
}

}  // namespace

void android_main(android_app* a) {
    Engine e;   // Android may start the activity again in the same process: nothing is kept in globals
    e.android = a; a->userData = &e; a->onAppCmd = onCommand; a->onInputEvent = onInput;
    a->activity->vm->AttachCurrentThread(&e.env, nullptr);
    ANativeActivity_setWindowFlags(a->activity, AWINDOW_FLAG_KEEP_SCREEN_ON | AWINDOW_FLAG_FULLSCREEN, 0);
    raisePriority(-8);
    e.win.density = float(std::max(120, AConfiguration_getDensity(a->config))) / 160;
    e.win.device = e.askText("deviceName");
    logLine(e.win.device + ", cores big/all " + findCores().text);
    e.app = std::make_unique<App>(0, false, 1024);
    e.app->pause(true);
    while (!a->destroyRequested) {
        int events; android_poll_source* source = nullptr;
        while (ALooper_pollOnce(e.canDraw() ? 0 : -1, nullptr, &events, reinterpret_cast<void**>(&source)) >= 0) {
            if (source) source->process(a, source);
            source = nullptr;
            if (a->destroyRequested) break;
        }
        if (!a->destroyRequested && e.canDraw()) e.draw();
    }
    if (e.surface == EGL_NO_SURFACE && e.context != EGL_NO_CONTEXT) e.app->dropGl(true); else e.app->dropGl(false);
    e.app.reset();
    e.closeWindow();
    if (e.context != EGL_NO_CONTEXT) eglDestroyContext(e.display, e.context);
    if (e.display != EGL_NO_DISPLAY) eglTerminate(e.display);
    a->activity->vm->DetachCurrentThread();
}
