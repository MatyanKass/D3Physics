#!/bin/bash
# Quick build of the 3D part only, without CMake.
#   tools/build3d.sh [-s] test_name|path/to/file.cpp ...   builds and runs each against the 3D part
#   -s: with address and undefined-behaviour sanitizers;  -t: with the thread sanitizer
# Objects go to build/3d* in this checkout. CXX and J (parallel compilers, default 2) are respected.
set -e
cd "$(dirname "$0")/.."
CXX=${CXX:-g++}; OUT=build/3d; OPT="-O2"
if [ "$1" = "-s" ]; then OUT=build/3d-asan; OPT="-O1 -g -fsanitize=address,undefined -fno-sanitize-recover=undefined"; shift; fi
if [ "$1" = "-t" ]; then OUT=build/3d-tsan; OPT="-O1 -g -fsanitize=thread"; shift; fi
mkdir -p $OUT
export FL="-std=c++20 $OPT -Wall -Wextra -ffp-contract=off -fno-fast-math -Id3core/include -Id3physics/include" CXX OUT
NEW=$(ls -t $(find d3physics/src/d3 d3physics/include d3core/include -name '*.h') | head -1); export NEW
ls d3physics/src/d3/*.cpp d3core/src/*.cpp d3physics/src/sound.cpp d3physics/src/chem.cpp | xargs -P${J:-2} -I{} sh -c 'o=$OUT/$(basename {} .cpp).o; if [ ! -f $o ] || [ {} -nt $o ] || [ $NEW -nt $o ]; then $CXX $FL -c {} -o $o || exit 255; fi'
# objects of files that no longer exist must not linger
for o in $OUT/*.o; do n=$(basename $o .o); [ -f d3physics/src/d3/$n.cpp ] || [ -f d3core/src/$n.cpp ] || [ -f d3physics/src/$n.cpp ] || rm -f $o; done
rm -f $OUT/libd3.a; ar rcs $OUT/libd3.a $OUT/*.o
bad=0
for t in "$@"; do
  f=$t; [ -f "$f" ] || f=tests/$t.cpp; [ -f "$f" ] || f=tests/test_$t.cpp
  x=$OUT/$(basename "$f" .cpp).out
  $CXX $FL "$f" $OUT/libd3.a -lpthread -o "$x" && "$x" || bad=1
done
exit $bad
