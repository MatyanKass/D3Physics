// Windows has OpenGL 1.1 in its headers; the functions and numbers of ES 3.0 beyond that, as far as they are used here.
#pragma once
#define WIN32_LEAN_AND_MEAN
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#include <GL/gl.h>
#undef near
#undef far
#include <cstddef>
#include <cstdint>

using GLchar = char; using GLsizeiptr = std::ptrdiff_t; using GLintptr = std::ptrdiff_t; using GLsync = struct GlSync_*; using GLbitfield64 = std::uint64_t;
#define D3_GL_FUNCTIONS(X) \
    X(void, ActiveTexture, (GLenum)) X(void, AttachShader, (GLuint, GLuint)) X(void, BindBuffer, (GLenum, GLuint)) X(void, BindFramebuffer, (GLenum, GLuint)) \
    X(void, BindRenderbuffer, (GLenum, GLuint)) X(void, BindVertexArray, (GLuint)) X(void, BlendEquation, (GLenum)) X(void, BlendEquationSeparate, (GLenum, GLenum)) X(void, BlendFuncSeparate, (GLenum, GLenum, GLenum, GLenum)) \
    X(void, BlitFramebuffer, (GLint, GLint, GLint, GLint, GLint, GLint, GLint, GLint, GLbitfield, GLenum)) X(void, BufferData, (GLenum, GLsizeiptr, const void*, GLenum)) \
    X(GLenum, CheckFramebufferStatus, (GLenum)) X(GLenum, ClientWaitSync, (GLsync, GLbitfield, std::uint64_t)) X(void, CompileShader, (GLuint)) X(GLuint, CreateProgram, ()) \
    X(GLuint, CreateShader, (GLenum)) X(void, DeleteBuffers, (GLsizei, const GLuint*)) X(void, DeleteFramebuffers, (GLsizei, const GLuint*)) X(void, DeleteProgram, (GLuint)) \
    X(void, DeleteRenderbuffers, (GLsizei, const GLuint*)) X(void, DeleteShader, (GLuint)) X(void, DeleteSync, (GLsync)) X(void, DeleteVertexArrays, (GLsizei, const GLuint*)) \
    X(void, DrawArraysInstanced, (GLenum, GLint, GLsizei, GLsizei)) X(void, DrawElementsInstanced, (GLenum, GLsizei, GLenum, const void*, GLsizei)) X(void, DrawBuffers, (GLsizei, const GLenum*)) X(void, EnableVertexAttribArray, (GLuint)) \
    X(GLsync, FenceSync, (GLenum, GLbitfield)) X(void, FramebufferRenderbuffer, (GLenum, GLenum, GLenum, GLuint)) X(void, FramebufferTexture2D, (GLenum, GLenum, GLenum, GLuint, GLint)) \
    X(void, GenBuffers, (GLsizei, GLuint*)) X(void, GenFramebuffers, (GLsizei, GLuint*)) X(void, GenRenderbuffers, (GLsizei, GLuint*)) X(void, GenVertexArrays, (GLsizei, GLuint*)) \
    X(void, GenerateMipmap, (GLenum)) X(void, GetActiveUniform, (GLuint, GLuint, GLsizei, GLsizei*, GLint*, GLenum*, GLchar*)) X(void, GetProgramInfoLog, (GLuint, GLsizei, GLsizei*, GLchar*)) \
    X(void, GetProgramiv, (GLuint, GLenum, GLint*)) X(void, GetShaderInfoLog, (GLuint, GLsizei, GLsizei*, GLchar*)) X(void, GetShaderiv, (GLuint, GLenum, GLint*)) \
    X(const GLubyte*, GetStringi, (GLenum, GLuint)) X(GLint, GetUniformLocation, (GLuint, const GLchar*)) X(void, ClearBufferfv, (GLenum, GLint, const GLfloat*)) X(void, InvalidateFramebuffer, (GLenum, GLsizei, const GLenum*)) \
    X(void, LinkProgram, (GLuint)) X(void, RenderbufferStorage, (GLenum, GLenum, GLsizei, GLsizei)) X(void, ShaderSource, (GLuint, GLsizei, const GLchar* const*, const GLint*)) \
    X(void, Uniform1f, (GLint, GLfloat)) X(void, Uniform1i, (GLint, GLint)) X(void, Uniform2f, (GLint, GLfloat, GLfloat)) X(void, Uniform2i, (GLint, GLint, GLint)) X(void, Uniform3f, (GLint, GLfloat, GLfloat, GLfloat)) \
    X(void, Uniform4f, (GLint, GLfloat, GLfloat, GLfloat, GLfloat)) X(void, Uniform1fv, (GLint, GLsizei, const GLfloat*)) X(void, Uniform4fv, (GLint, GLsizei, const GLfloat*)) X(void, UniformMatrix4fv, (GLint, GLsizei, GLboolean, const GLfloat*)) \
    X(void, UseProgram, (GLuint)) X(void, VertexAttrib2fv, (GLuint, const GLfloat*)) X(void, VertexAttrib3fv, (GLuint, const GLfloat*)) X(void, VertexAttrib4fv, (GLuint, const GLfloat*)) \
    X(void, TexImage3D, (GLenum, GLint, GLint, GLsizei, GLsizei, GLsizei, GLint, GLenum, GLenum, const void*)) \
    X(void, TexSubImage3D, (GLenum, GLint, GLint, GLint, GLint, GLsizei, GLsizei, GLsizei, GLenum, GLenum, const void*)) \
    X(void, VertexAttribDivisor, (GLuint, GLuint)) X(void, VertexAttribPointer, (GLuint, GLint, GLenum, GLboolean, GLsizei, const void*))
#define D3_GL_DECLARE(result, name, args) extern result(APIENTRY* gl##name) args;
D3_GL_FUNCTIONS(D3_GL_DECLARE)
#undef D3_GL_DECLARE

enum : GLenum {
    GL_ACTIVE_UNIFORMS = 0x8B86, GL_ARRAY_BUFFER = 0x8892, GL_CLAMP_TO_EDGE = 0x812F, GL_COLOR_ATTACHMENT0 = 0x8CE0, GL_COMPARE_REF_TO_TEXTURE = 0x884E, GL_COMPILE_STATUS = 0x8B81,
    GL_DEPTH_ATTACHMENT = 0x8D00, GL_DEPTH_COMPONENT24 = 0x81A6, GL_DRAW_FRAMEBUFFER = 0x8CA9, GL_ELEMENT_ARRAY_BUFFER = 0x8893, GL_FRAGMENT_SHADER = 0x8B30, GL_FRAMEBUFFER = 0x8D40,
    GL_FRAMEBUFFER_COMPLETE = 0x8CD5, GL_FUNC_ADD = 0x8006, GL_MAX = 0x8008, GL_HALF_FLOAT = 0x140B, GL_LINK_STATUS = 0x8B82, GL_NUM_EXTENSIONS = 0x821D, GL_R32F = 0x822E, GL_R8 = 0x8229, GL_RG = 0x8227, GL_RG8 = 0x822B, GL_READ_FRAMEBUFFER = 0x8CA8,
    GL_RENDERBUFFER = 0x8D41, GL_RGBA16F = 0x881A, GL_RGBA32F = 0x8814, GL_STATIC_DRAW = 0x88E4, GL_STREAM_DRAW = 0x88E0, GL_SYNC_FLUSH_COMMANDS_BIT = 1, GL_SYNC_GPU_COMMANDS_COMPLETE = 0x9117,
    GL_TEXTURE0 = 0x84C0, GL_TEXTURE1 = 0x84C1, GL_TEXTURE2 = 0x84C2, GL_TEXTURE3 = 0x84C3, GL_TEXTURE4 = 0x84C4, GL_TEXTURE5 = 0x84C5, GL_TEXTURE6 = 0x84C6, GL_TEXTURE7 = 0x84C7, GL_TEXTURE8 = 0x84C8, GL_TEXTURE_MAX_LEVEL = 0x813D, GL_TEXTURE_COMPARE_FUNC = 0x884D, GL_TEXTURE_COMPARE_MODE = 0x884C, GL_TEXTURE_3D = 0x806F, GL_TEXTURE_2D_ARRAY = 0x8C1A, GL_TEXTURE_WRAP_R = 0x8072, GL_VERTEX_SHADER = 0x8B31
};
