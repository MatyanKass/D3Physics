// Windows: a window through Win32 and WGL. Asks for an OpenGL ES 3.0 context (NVIDIA, AMD and Intel offer one), else for
// OpenGL 4.3, which understands the same shaders.
#define WIN32_LEAN_AND_MEAN
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#include <mmsystem.h>
#include <windowsx.h>

#include "gl.h"

#include <memory>
#include <string>

#include "app.h"

#define D3_GL_DEFINE(result, name, args) result(APIENTRY* gl##name) args = nullptr;
D3_GL_FUNCTIONS(D3_GL_DEFINE)
#undef D3_GL_DEFINE

namespace app {
void logLine(const std::string& s) { OutputDebugStringA((s + "\n").c_str()); if (FILE* f = std::fopen("d3physicsdemo.log", "a")) { std::fprintf(f, "%s\n", s.c_str()); std::fclose(f); } }
void* glProc(const char* name) { return reinterpret_cast<void*>(wglGetProcAddress(name)); }
}  // namespace app

// a laptop with two graphics chips uses the fast one
extern "C" { __declspec(dllexport) DWORD NvOptimusEnablement = 1; __declspec(dllexport) int AmdPowerXpressRequestHighPerformance = 1; }

using namespace app;

namespace {

App* running = nullptr;
View2D view;
bool closing = false;

struct Bind { int scan; Key key; };   // by place on the keyboard: works with a Russian layout, too
const Bind kKeys[] = {{0x11, Key::Up}, {0x148, Key::Up}, {0x1F, Key::Down}, {0x150, Key::Down}, {0x1E, Key::Left}, {0x14B, Key::Left}, {0x20, Key::Right}, {0x14D, Key::Right},
    {0x39, Key::Hand}, {0x2A, Key::Nitro}, {0x2E, Key::Car}, {0x21, Key::Ball}, {0x30, Key::Blast}, {0x2D, Key::Crates}, {0x14, Key::Slow}, {0x2F, Key::Cam}, {0x13, Key::Upright},
    {0x31, Key::Reset}, {0x32, Key::Sound}, {0x3B, Key::Test}, {0x3C, Key::Worlds}, {0x01, Key::Back}};

LRESULT CALLBACK proc(HWND w, UINT m, WPARAM a, LPARAM b) {
    switch (m) {
        case WM_CLOSE: closing = true; return 0;
        case WM_SIZE: view.w = LOWORD(b); view.h = HIWORD(b); if (running) running->pause(a == SIZE_MINIMIZED); return 0;
        case WM_KILLFOCUS: if (running) running->letGo(); return 0;
        case WM_KEYDOWN: case WM_KEYUP: {
            const int scan = int((b >> 16) & 0x1FF);
            if (running && !(m == WM_KEYDOWN && (b & (1 << 30)))) for (const Bind& k : kKeys) if (k.scan == scan) running->key(k.key, m == WM_KEYDOWN);
            return 0;
        }
        case WM_LBUTTONDOWN: SetCapture(w); if (running) running->finger(0, true, float(GET_X_LPARAM(b)), float(GET_Y_LPARAM(b))); return 0;
        case WM_LBUTTONUP: ReleaseCapture(); if (running) running->finger(0, false, 0, 0); return 0;
        case WM_MOUSEMOVE: if (running) running->move(0, float(GET_X_LPARAM(b)), float(GET_Y_LPARAM(b))); return 0;
        default: return DefWindowProcW(w, m, a, b);
    }
}

HWND makeWindow(HINSTANCE inst, int w, int h, bool show) {
    RECT r{0, 0, w, h};
    AdjustWindowRect(&r, WS_OVERLAPPEDWINDOW, FALSE);
    HWND wnd = CreateWindowExW(0, L"D3Physics", L"D3 Physics", WS_OVERLAPPEDWINDOW | (show ? WS_VISIBLE : 0), CW_USEDEFAULT, CW_USEDEFAULT, r.right - r.left, r.bottom - r.top, nullptr, nullptr, inst, nullptr);
    PIXELFORMATDESCRIPTOR p{};
    p.nSize = sizeof p; p.nVersion = 1; p.dwFlags = PFD_DRAW_TO_WINDOW | PFD_SUPPORT_OPENGL | PFD_DOUBLEBUFFER; p.iPixelType = PFD_TYPE_RGBA; p.cColorBits = 24;
    HDC dc = GetDC(wnd);
    SetPixelFormat(dc, ChoosePixelFormat(dc, &p), &p);
    return wnd;
}
int fail(const std::string& why) {
    logLine(why);
    std::wstring w(size_t(MultiByteToWideChar(CP_UTF8, 0, why.c_str(), -1, nullptr, 0)), L'\0');
    MultiByteToWideChar(CP_UTF8, 0, why.c_str(), -1, w.data(), int(w.size()));
    MessageBoxW(nullptr, w.c_str(), L"D3 Physics", MB_ICONERROR);
    return 1;
}

}  // namespace

int WINAPI WinMain(HINSTANCE inst, HINSTANCE, LPSTR, int) {
    using Aware = BOOL(WINAPI*)();
    if (auto f = reinterpret_cast<Aware>(reinterpret_cast<void*>(GetProcAddress(GetModuleHandleW(L"user32.dll"), "SetProcessDPIAware")))) f();
    WNDCLASSW c{}; c.style = CS_OWNDC; c.lpfnWndProc = proc; c.hInstance = inst; c.hCursor = LoadCursor(nullptr, IDC_ARROW); c.lpszClassName = L"D3Physics";
    RegisterClassW(&c);
    // the functions that make a modern context are only there once an old one exists
    HWND first = makeWindow(inst, 64, 64, false);
    HGLRC old = wglCreateContext(GetDC(first));
    if (!old || !wglMakeCurrent(GetDC(first), old)) return fail("Нет OpenGL");
    using Create = HGLRC(WINAPI*)(HDC, HGLRC, const int*);
    const auto create = reinterpret_cast<Create>(glProc("wglCreateContextAttribsARB"));
    if (!create) return fail("Видеокарта или её драйвер слишком старые");
    HDC screen = GetDC(nullptr);
    view.density = float(GetDeviceCaps(screen, LOGPIXELSX)) / 96;
    const int hz = GetDeviceCaps(screen, VREFRESH);
    ReleaseDC(nullptr, screen);
    HWND wnd = makeWindow(inst, int(1280 * view.density), int(720 * view.density), true);
    HDC dc = GetDC(wnd);
    const int es[] = {0x2091, 3, 0x2092, 0, 0x9126, 4, 0}, full[] = {0x2091, 4, 0x2092, 3, 0x9126, 1, 0};   // version, profile
    HGLRC ctx = create(dc, nullptr, es);
    if (!ctx) ctx = create(dc, nullptr, full);
    if (!ctx || !wglMakeCurrent(dc, ctx)) return fail("Нет OpenGL ES 3.0 и нет OpenGL 4.3");
    wglDeleteContext(old); DestroyWindow(first); closing = false;
    const char* missing = nullptr;
#define D3_GL_LOAD(result, name, args) gl##name = reinterpret_cast<result(APIENTRY*) args>(glProc("gl" #name)); if (!gl##name) missing = "gl" #name;
    D3_GL_FUNCTIONS(D3_GL_LOAD)
#undef D3_GL_LOAD
    if (missing) return fail(std::string("Нет функции ") + missing);
    if (auto f = reinterpret_cast<BOOL(WINAPI*)(int)>(glProc("wglSwapIntervalEXT"))) f(1);
    timeBeginPeriod(1);   // sleep to the millisecond: the physics wakes up 60 times a second
    {
        auto app = std::make_unique<App>(0, false, 2048);
        if (!app->makeGl()) return fail(app->error);
        view.touch = false; view.hz = hz > 1 ? float(hz) : 0; view.device = "Windows";
        RECT r; GetClientRect(wnd, &r); view.w = r.right; view.h = r.bottom;
        running = app.get();
        while (!closing) {
            MSG m;
            while (PeekMessageW(&m, nullptr, 0, 0, PM_REMOVE)) { TranslateMessage(&m); DispatchMessageW(&m); }
            if (IsIconic(wnd)) { WaitMessage(); continue; }
            app->frame(view, seconds());
            SwapBuffers(dc);
        }
        running = nullptr;
        app->dropGl(false);
    }
    timeEndPeriod(1);
    wglMakeCurrent(nullptr, nullptr); wglDeleteContext(ctx); DestroyWindow(wnd);
    return 0;
}
