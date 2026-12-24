# The driving demo as a program of its own: Android (tools/build_apk.sh), Linux and Windows.
#   cmake -S examples/native -B build/native -DCMAKE_BUILD_TYPE=Release && cmake --build build/native -j4
cmake_minimum_required(VERSION 3.22)
project(D3PhysicsDemo LANGUAGES C CXX)
set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_POSITION_INDEPENDENT_CODE ON)
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release)
endif()
set(CMAKE_CXX_FLAGS_RELEASE "-O3 -DNDEBUG")
if(MSVC)
  set(CMAKE_CXX_FLAGS_RELEASE "/O2 /DNDEBUG")
endif()
add_subdirectory(../.. d3 EXCLUDE_FROM_ALL)

add_library(demosim STATIC sim.cpp cores.cpp)
target_link_libraries(demosim PUBLIC d3physics)
if(NOT MSVC)
  set_source_files_properties(sim.cpp PROPERTIES COMPILE_OPTIONS "-Wno-attributes;-Wno-unknown-attributes;-Wno-ignored-attributes")
endif()

add_executable(d3demo_check check.cpp)
target_link_libraries(d3demo_check PRIVATE demosim)

# ---- the program: shaders become text inside it
find_package(Python3 REQUIRED COMPONENTS Interpreter)
file(GLOB DEMO_SHADERS CONFIGURE_DEPENDS ${CMAKE_CURRENT_SOURCE_DIR}/../phone/shaders/*.glsl ${CMAKE_CURRENT_SOURCE_DIR}/shaders/*.glsl)
set(DEMO_TOOLS ${CMAKE_CURRENT_SOURCE_DIR}/../../tools)
add_custom_command(OUTPUT ${CMAKE_CURRENT_BINARY_DIR}/shaders.gen.h
  COMMAND ${Python3_EXECUTABLE} ${DEMO_TOOLS}/embed_shaders.py ${CMAKE_CURRENT_BINARY_DIR}/shaders.gen.h
  COMMAND ${CMAKE_COMMAND} -E touch ${CMAKE_CURRENT_BINARY_DIR}/shaders.gen.h
  DEPENDS ${DEMO_SHADERS} ${DEMO_TOOLS}/embed_shaders.py ${DEMO_TOOLS}/shaders.py)
add_library(demoapp STATIC app.cpp font.cpp render_gl.cpp sound.cpp ${CMAKE_CURRENT_BINARY_DIR}/shaders.gen.h)
target_include_directories(demoapp PRIVATE ${CMAKE_CURRENT_BINARY_DIR})
target_link_libraries(demoapp PUBLIC demosim)
if(NOT MSVC)
  target_compile_options(demoapp PRIVATE -Wall -Wextra)
endif()

if(ANDROID)
  set(GLUE ${ANDROID_NDK}/sources/android/native_app_glue)
  add_library(d3physicsdemo SHARED main_android.cpp sound_android.cpp ${GLUE}/android_native_app_glue.c)
  target_include_directories(d3physicsdemo PRIVATE ${GLUE})
  target_link_libraries(d3physicsdemo PRIVATE demoapp android EGL GLESv3 OpenSLES log)
  target_link_options(d3physicsdemo PRIVATE -u ANativeActivity_onCreate -Wl,--gc-sections -Wl,-z,max-page-size=16384)
elseif(WIN32)
  add_executable(d3physicsdemo WIN32 main_win.cpp sound_win.cpp)
  target_link_libraries(d3physicsdemo PRIVATE demoapp opengl32 gdi32 user32 winmm)
elseif(UNIX)
  add_executable(d3physicsdemo main_linux.cpp sound_linux.cpp)
  target_link_libraries(d3physicsdemo PRIVATE demoapp EGL GLESv2 X11 ${CMAKE_DL_LIBS})
endif()
