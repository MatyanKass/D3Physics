#!/bin/sh
# Links the whole library once with link-time optimisation and -Wodr. It finds two different types of one name in
# one namespace: compilers accept that, the linker mixes up their vector code, and memory is damaged silently.
# Usage: tools/check_names.sh [folder for objects]. Takes about half a minute on 4 cores. Needs g++.
set -e
cd "$(dirname "$0")/.."
out=${1:-build/names}; mkdir -p "$out"; rm -f "$out"/*.o
find d3core/src d3physics/src -name '*.cpp' | sort > "$out/list"
xargs -P"${J:-4}" -I{} sh -c 'g++ -std=c++20 -O1 -flto -fPIC -ffp-contract=off -Id3physics/include -Id3core/include -c {} -o '"$out"'/$(echo {} | tr / _).o' < "$out/list"
g++ -flto="${J:-4}" -shared -fPIC -Wodr -O1 "$out"/*.o -o "$out/all.so" -lpthread 2> "$out/log" || { cat "$out/log"; exit 1; }
if grep -q "Wodr" "$out/log"; then cat "$out/log"; exit 1; fi
echo "names: $(wc -l < "$out/list") files, no two types of one name"
