#!/bin/bash
# Builds examples/phone into one HTML file that works offline: build/d3physics-demo.html
# WASM_CXX: a clang that targets wasm32-wasi, e.g. "zig c++ -target wasm32-wasi" or the wasi-sdk's clang++.
set -e
cd "$(dirname "$0")/.."
WASM_CXX=${WASM_CXX:-zig c++ -target wasm32-wasi}
OUT=build/demo; mkdir -p $OUT
export WASM_CXX OUT FL="-std=c++20 -O3 -msimd128 -fno-exceptions -fno-rtti -ffp-contract=off -fno-fast-math -Id3core/include -Id3physics/include"
NEW=$(ls -t $(find d3physics/src/d3 d3physics/include d3core/include examples/phone -name '*.h') | head -1); export NEW
(ls d3physics/src/d3/*.cpp d3core/src/*.cpp d3physics/src/chem*.cpp | grep -v c_api3d; echo examples/phone/demo.cpp) | xargs -P${J:-2} -I{} sh -c 'o=$OUT/$(basename {} .cpp).o; if [ ! -f $o ] || [ {} -nt $o ] || [ $NEW -nt $o ]; then $WASM_CXX $FL -c {} -o $o || exit 255; fi'
$WASM_CXX -O3 -msimd128 -mexec-model=reactor -Wl,--strip-all,-z,stack-size=1048576 $OUT/*.o -o $OUT/demo.wasm
# the sound: a module of its own, for the audio thread
$WASM_CXX -std=c++20 -O2 -msimd128 -fno-exceptions -fno-rtti -ffp-contract=off -mexec-model=reactor -Wl,--strip-all examples/phone/sound_wasm.cpp -o build/demo/sound.wasm
python3 - <<'PY'
import base64, json, sys, zlib
sys.path.insert(0, 'tools'); sys.dont_write_bytecode = True
import shaders
html = open('examples/phone/index.html', encoding='utf-8').read()
wasm = open('build/demo/demo.wasm', 'rb').read()
def pack(data):
    z = zlib.compressobj(9, zlib.DEFLATED, 31)
    return z.compress(data) + z.flush()
packed, sound = pack(wasm), pack(open('build/demo/sound.wasm', 'rb').read())
assert html.count('@SOUND@') == 1
html = html.replace('@SOUND@', base64.b64encode(sound).decode())
assert html.count('@WASM@') == 1 and html.count('/*@SHADERS@*/{}') == 1
used = {k: v for k, v in shaders.load().items() if '.' in k or k == 'common'}
films = open('examples/phone/fire.films', 'rb').read()
assert html.count('@FILMS@') == 1
html = html.replace('@FILMS@', base64.b64encode(films).decode())
html = html.replace('/*@SHADERS@*/{}', json.dumps(used, ensure_ascii=False).replace('</', '<\\/'))
open('build/d3physics-demo.html', 'w', encoding='utf-8').write(html.replace('@WASM@', base64.b64encode(packed).decode()))
print('build/d3physics-demo.html: wasm %d kB, packed %d kB, films %d kB, sound %d kB' % (len(wasm) // 1024, len(packed) // 1024, len(films) // 1024, len(sound) // 1024))
PY
