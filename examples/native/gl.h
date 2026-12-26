// OpenGL ES 3.0, wherever it comes from.
#pragma once
#if defined(_WIN32)
#include "gl_win.h"
#else
#include <GLES3/gl3.h>
#endif
namespace app { void* glProc(const char* name); }   // an extension's function, or null; each platform has its own
