// Linux: a window through X11 and EGL, or pictures without any window (--shot), for tests.
#include <algorithm>
#include <EGL/egl.h>
#include <EGL/eglext.h>
#include <X11/XKBlib.h>
#include <X11/Xlib.h>
#include <X11/Xutil.h>
#include <X11/keysym.h>

#include <cstdio>
#include <cstdlib>
#include <cstring>

#include "app.h"
#include "d3/core/image.h"
#include "gl.h"

namespace app {
void logLine(const std::string& s) { std::fprintf(stderr, "%s\n", s.c_str()); }
void* glProc(const char* name) { return reinterpret_cast<void*>(eglGetProcAddress(name)); }
}  // namespace app

using namespace app;

namespace {

struct Options {
    bool haze = true;
    bool stat = false, plain = false, menu = false;
    std::string shot;
    int w = 1280, h = 720, steps = 60, threads = 0, look = 2, shadow = 2048;
    float density = 1, scale = 0, live = 0;
    bool fixed = false, ride = false, hud = true, touch = false, test = false, press = false;
    V3 eye, at;
    std::vector<Command> commands;
    std::vector<int> shots, blasts;
    int fire = -1, warm = 0, span = 0;
    struct Press { int step, key, down; };   // --key: Key of app.h, held from that step on (down 1) or let go (0)
    std::vector<Press> keys;
    std::vector<std::pair<int, Command>> props;   // at that step
    int thenStep = -1; Command then{Command::Place, {}};   // put the car elsewhere later
};

void save(const std::string& file, int w, int h) {
    std::vector<uint8_t> px(size_t(w) * size_t(h) * 4);
    glBindFramebuffer(GL_FRAMEBUFFER, 0);
    glReadPixels(0, 0, w, h, GL_RGBA, GL_UNSIGNED_BYTE, px.data());
    d3::Image img(w, h);
    for (int y = 0; y < h; ++y) for (int x = 0; x < w; ++x) { const uint8_t* p = &px[(size_t(h - 1 - y) * size_t(w) + size_t(x)) * 4]; img.set(x, y, {p[0], p[1], p[2], 255}); }
    std::printf("%s: %s\n", file.c_str(), img.savePng(file) ? "written" : "NOT written");
}

EGLConfig choose(EGLDisplay d, EGLint surface, EGLint visual) {
    const EGLint want[] = {EGL_SURFACE_TYPE, surface, EGL_RENDERABLE_TYPE, EGL_OPENGL_ES3_BIT, EGL_RED_SIZE, 8, EGL_GREEN_SIZE, 8, EGL_BLUE_SIZE, 8, EGL_NONE};
    EGLConfig c[64]; EGLint n = 0;
    if (!eglChooseConfig(d, want, c, 64, &n) || n < 1) return nullptr;
    for (EGLint i = 0; visual && i < n; ++i) { EGLint v = 0; eglGetConfigAttrib(d, c[i], EGL_NATIVE_VISUAL_ID, &v); if (v == visual) return c[i]; }
    return c[0];
}
EGLContext context(EGLDisplay d, EGLConfig c) { const EGLint a[] = {EGL_CONTEXT_MAJOR_VERSION, 3, EGL_NONE}; return eglCreateContext(d, c, EGL_NO_CONTEXT, a); }

int pictures(const Options& o) {
    auto get = reinterpret_cast<PFNEGLGETPLATFORMDISPLAYEXTPROC>(eglGetProcAddress("eglGetPlatformDisplayEXT"));
    EGLDisplay d = get ? get(EGL_PLATFORM_SURFACELESS_MESA, EGL_DEFAULT_DISPLAY, nullptr) : eglGetDisplay(EGL_DEFAULT_DISPLAY);
    if (!eglInitialize(d, nullptr, nullptr)) { std::fprintf(stderr, "no EGL\n"); return 1; }
    eglBindAPI(EGL_OPENGL_ES_API);
    const EGLConfig c = choose(d, EGL_PBUFFER_BIT, 0);
    const EGLContext x = context(d, c);
    const EGLint size[] = {EGL_WIDTH, o.w, EGL_HEIGHT, o.h, EGL_NONE};
    const EGLSurface s = eglCreatePbufferSurface(d, c, size);
    if (!eglMakeCurrent(d, s, s, x)) { std::fprintf(stderr, "no context: 0x%x\n", eglGetError()); return 1; }
    int bad = 0;
    {
        const bool live = o.live > 0;
        App app(o.threads, !live, o.shadow, o.plain);
        app.atOnce = !live;
        if (!app.makeGl()) return 1;
        View2D win; win.w = o.w; win.h = o.h; win.density = o.density; win.touch = o.touch; win.device = "Linux, no window";
        app.waterLook = o.look; if (o.fire >= 0) app.fireLook = o.fire; app.haze = o.haze; app.forceScale = o.scale; app.showHud = o.hud;
        if (o.fixed) app.fix(o.eye, o.at);
        if (o.ride) app.ride(o.eye, o.at);
        for (const Command& k : o.commands) app.sim().send(k);
        if (o.stat) app.showAll();
        if (o.menu) app.key(Key::Worlds, true);
        if (live) {   // as it runs in the hand, with fingers, a lost context and a pause
            const double from = seconds();
            int n = 0;
            if (o.test) { while (seconds() - from < 0.5) app.frame(win, seconds()); app.startTest(); }
            while (o.test ? !app.testDone() && seconds() - from < double(o.live) : seconds() - from < double(o.live)) {
                app.frame(win, seconds()); eglSwapBuffers(d, s); ++n;
                if (o.press) {
                    if (n == 5) app.finger(1, true, float(o.w) - 60 * o.density, float(o.h) - 60 * o.density);
                    if (n % 40 == 20) app.finger(2, true, 100 * o.density + float(n % 7) * 50 * o.density, 20 * o.density);
                    if (n % 40 == 22) app.finger(2, false, 0, 0);
                    if (n == 60) { app.pause(true); app.dropGl(false); app.makeGl(); app.pause(false); }
                }
            }
            app.frame(win, seconds());
            std::printf("%d frames in %.1f s\n", n, seconds() - from);
        } else {
            const auto near = [&](int i) { for (int k : o.shots) if (k >= i && k < i + 4) return true; return false; };
            const auto in = [](const std::vector<int>& v, int i) { return std::find(v.begin(), v.end(), i) != v.end(); };
            for (int i = 0; i < o.steps; ++i) {
                for (const auto& k : o.keys) if (k.step == i) app.key(Key(k.key), k.down != 0);
                for (const auto& p : o.props) if (p.first == i) app.sim().send(p.second);
                if (i == o.thenStep) app.sim().send(o.then);
                if (in(o.blasts, i)) app.sim().send({Command::Blast, {}});
                app.advance(1);
                const bool shown = i == 0 || i + 40 >= o.steps || near(i + 1) || std::any_of(o.keys.begin(), o.keys.end(), [&](const auto& k) { return k.step == i; }); app.flowOnly = !shown;
                if (shown || (o.warm > 0 && i + 4 + o.warm >= (o.shots.empty() ? o.steps : *std::max_element(o.shots.begin(), o.shots.end()) ) - o.span)) app.frame(win, seconds());   // the water needs a few pictures to carry its patterns
                if (in(o.shots, i + 1)) { glFinish(); save(o.shot.substr(0, o.shot.rfind('.')) + "-" + std::to_string(i + 1) + ".png", o.w, o.h); }
            }
            app.frame(win, seconds());
        }
        glFinish();
        if (!o.shot.empty() && o.shots.empty()) save(o.shot, o.w, o.h);
        const GLenum e = glGetError();
        if (e) { std::fprintf(stderr, "OpenGL error 0x%04x\n", e); bad = 1; }
        app.dropGl(false);
    }
    eglMakeCurrent(d, EGL_NO_SURFACE, EGL_NO_SURFACE, EGL_NO_CONTEXT);
    eglDestroySurface(d, s); eglDestroyContext(d, x); eglTerminate(d);
    return bad;
}

int window(const Options& o) {
    XInitThreads();
    Display* x = XOpenDisplay(nullptr);
    if (!x) { std::fprintf(stderr, "no X display; pictures without a window: --shot file.png\n"); return 1; }
    EGLDisplay d = eglGetDisplay(reinterpret_cast<EGLNativeDisplayType>(x));
    if (!eglInitialize(d, nullptr, nullptr)) { std::fprintf(stderr, "no EGL\n"); return 1; }
    eglBindAPI(EGL_OPENGL_ES_API);
    const EGLConfig c = choose(d, EGL_WINDOW_BIT, EGLint(XVisualIDFromVisual(DefaultVisual(x, DefaultScreen(x)))));
    const ::Window root = DefaultRootWindow(x), w = XCreateSimpleWindow(x, root, 0, 0, unsigned(o.w), unsigned(o.h), 0, 0, 0);
    XStoreName(x, w, "D3 Physics");
    XSelectInput(x, w, KeyPressMask | KeyReleaseMask | ButtonPressMask | ButtonReleaseMask | PointerMotionMask | StructureNotifyMask | FocusChangeMask);
    Atom gone = XInternAtom(x, "WM_DELETE_WINDOW", False);
    XSetWMProtocols(x, w, &gone, 1);
    XkbSetDetectableAutoRepeat(x, True, nullptr);
    XMapWindow(x, w);
    const EGLContext ctx = context(d, c);
    const EGLSurface s = eglCreateWindowSurface(d, c, reinterpret_cast<EGLNativeWindowType>(w), nullptr);
    if (!eglMakeCurrent(d, s, s, ctx)) { std::fprintf(stderr, "no context: 0x%x\n", eglGetError()); return 1; }
    eglSwapInterval(d, 1);
    {
        App app(o.threads, false, o.shadow, o.plain);
        if (!app.makeGl()) return 1;
        View2D win; win.w = o.w; win.h = o.h; win.density = o.density; win.touch = o.touch; win.device = "Linux";
        const struct { KeySym sym; Key key; } map[] = {{XK_w, Key::Up}, {XK_Up, Key::Up}, {XK_s, Key::Down}, {XK_Down, Key::Down}, {XK_a, Key::Left}, {XK_Left, Key::Left}, {XK_d, Key::Right}, {XK_Right, Key::Right},
            {XK_space, Key::Hand}, {XK_Shift_L, Key::Nitro}, {XK_c, Key::Car}, {XK_f, Key::Ball}, {XK_b, Key::Blast}, {XK_x, Key::Crates}, {XK_t, Key::Slow}, {XK_v, Key::Cam}, {XK_r, Key::Upright},
            {XK_n, Key::Reset}, {XK_m, Key::Sound}, {XK_F1, Key::Test}, {XK_F2, Key::Worlds}, {XK_Escape, Key::Back}};
        for (bool run = true; run;) {
            while (XPending(x)) {
                XEvent e; XNextEvent(x, &e);
                if (e.type == ClientMessage && Atom(e.xclient.data.l[0]) == gone) run = false;
                else if (e.type == ConfigureNotify) { win.w = e.xconfigure.width; win.h = e.xconfigure.height; }
                else if (e.type == FocusOut) app.letGo();
                else if (e.type == KeyPress || e.type == KeyRelease) {   // by place on the keyboard: works with a Russian layout, too
                    const KeySym k = XkbKeycodeToKeysym(x, KeyCode(e.xkey.keycode), 0, 0);
                    static bool held[256];
                    const bool down = e.type == KeyPress, again = down && held[e.xkey.keycode & 255];
                    held[e.xkey.keycode & 255] = down;
                    if (!again) for (const auto& m : map) if (m.sym == k) app.key(m.key, down);
                } else if ((e.type == ButtonPress || e.type == ButtonRelease) && e.xbutton.button == 1) app.finger(0, e.type == ButtonPress, float(e.xbutton.x), float(e.xbutton.y));
                else if (e.type == MotionNotify) app.move(0, float(e.xmotion.x), float(e.xmotion.y));
            }
            app.frame(win, seconds());
            eglSwapBuffers(d, s);
        }
        app.dropGl(false);
    }
    eglTerminate(d);
    XCloseDisplay(x);
    return 0;
}

}  // namespace

int main(int argc, char** argv) {
    Options o;
    for (int i = 1; i < argc; ++i) {
        const std::string a = argv[i];
        auto next = [&] { return i + 1 < argc ? argv[++i] : "0"; };
        if (a == "--shot") o.shot = next();
        else if (a == "--size") std::sscanf(next(), "%dx%d", &o.w, &o.h);
        else if (a == "--steps") o.steps = std::atoi(next());
        else if (a == "--threads") o.threads = std::atoi(next());
        else if (a == "--look") o.look = std::atoi(next());
        else if (a == "--shadow") o.shadow = std::atoi(next());
        else if (a == "--density") o.density = float(std::atof(next()));
        else if (a == "--scale") o.scale = float(std::atof(next()));
        else if (a == "--live") o.live = float(std::atof(next()));   // s, in real time and on two threads
        else if (a == "--test") o.test = true;
        else if (a == "--press") o.press = true;
        else if (a == "--no-hud") o.hud = false;
        else if (a == "--touch") o.touch = true;
        else if (a == "--full") o.commands.push_back({Command::Quality, {0}});
        else if (a == "--volume") o.commands.push_back({Command::Volume, {float(std::atof(next()))}});
        else if (a == "--world") o.commands.push_back({Command::World, {float(std::atof(next()))}});
        else if (a == "--plain") o.plain = true;
        else if (a == "--stat") o.stat = true;
        else if (a == "--menu") o.menu = true;
        else if (a == "--blasts" || a == "--shots") { std::vector<int>& v = a == "--shots" ? o.shots : o.blasts; for (const char* c = next(); *c;) { char* e; v.push_back(int(std::strtol(c, &e, 10))); if (e == c) break; c = *e ? e + 1 : e; } }   // steps, 6,18,42
        else if (a == "--kind") o.commands.push_back({Command::Kind_, {float(std::atof(next()))}});
        else if (a == "--no-haze") o.haze = false;
        else if (a == "--warm") std::sscanf(next(), "%d,%d", &o.warm, &o.span);   // steps of live fire before the first picture; steps from the first to the last
        else if (a == "--fire") o.fire = std::atoi(next());
        else if (a == "--weather") { Command c{Command::Weather, {}}; std::sscanf(next(), "%f,%f,%f,%f,%f,%f", &c.a[0], &c.a[1], &c.a[2], &c.a[3], &c.a[4], &c.a[5]); o.commands.push_back(c); }   // m/s, to (rad), humidity, degrees C, wetness, night
        else if (a == "--blast") o.commands.push_back({Command::Blast, {}});
        else if (a == "--car") o.commands.push_back({Command::Car, {float(std::atof(next()))}});
        else if (a == "--crates") o.commands.push_back({Command::Crates, {50}});
        else if (a == "--coarse") o.commands.push_back({Command::Pond, {0.25f}});
        else if (a == "--prop") { int at = 0; Command c{Command::Prop, {}}; std::sscanf(next(), "%d,%f,%f,%f,%f,%f,%f", &at, &c.a[0], &c.a[1], &c.a[2], &c.a[3], &c.a[4], &c.a[5]); o.props.push_back({at, c}); }
        else if (a == "--place") { Command c{Command::Place, {}}; std::sscanf(next(), "%f,%f,%f,%f,%f,%f", &c.a[0], &c.a[1], &c.a[2], &c.a[3], &c.a[4], &c.a[5]); o.commands.push_back(c); }
        else if (a == "--then") std::sscanf(next(), "%d,%f,%f,%f,%f,%f,%f", &o.thenStep, &o.then.a[0], &o.then.a[1], &o.then.a[2], &o.then.a[3], &o.then.a[4], &o.then.a[5]);   // --place at that step
        else if (a == "--key") { Options::Press k{}; if (std::sscanf(next(), "%d,%d,%d", &k.step, &k.key, &k.down) == 3 && k.key >= 0 && k.key <= int(Key::Back)) o.keys.push_back(k); }
        else if (a == "--eye") { o.fixed = true; std::sscanf(next(), "%f,%f,%f", &o.eye.x, &o.eye.y, &o.eye.z); }
        else if (a == "--fill") o.commands.push_back({Command::Fill, {float(std::atof(next()))}});
        else if (a == "--ride") { o.ride = true; std::sscanf(next(), "%f,%f,%f,%f,%f,%f", &o.eye.x, &o.eye.y, &o.eye.z, &o.at.x, &o.at.y, &o.at.z); }   // eye and what it looks at, in the axes of the car
        else if (a == "--at") std::sscanf(next(), "%f,%f,%f", &o.at.x, &o.at.y, &o.at.z);
        else { std::fprintf(stderr, "unknown: %s\n", a.c_str()); return 2; }
    }
    return o.shot.empty() && o.live <= 0 ? window(o) : pictures(o);
}
