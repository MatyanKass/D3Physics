#!/usr/bin/env python3
"""tools/embed_shaders.py OUT.h   the shaders of examples/phone (through shaders.py) and examples/native as C++ text."""
import os, sys
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import shaders

own = os.path.join(HERE, '..', 'examples', 'native', 'shaders')
all_ = {k: v for k, v in shaders.load().items() if '.' in k}
for n in sorted(os.listdir(own)):
    all_[n[:-5]] = '#version 300 es\n' + open(os.path.join(own, n), encoding='utf-8').read()
out = '// Made by tools/embed_shaders.py.\nstruct ShaderText { const char* name; const char* text; };\nstatic const ShaderText kShaders[] = {\n'
for k, v in all_.items():
    parts = [v[i:i + 8000] for i in range(0, len(v), 8000)]   # some compilers limit one literal
    out += '{"%s", %s},\n' % (k, ' '.join('R"GLSL(%s)GLSL"' % p for p in parts))
out += '};\n'
if not os.path.exists(sys.argv[1]) or open(sys.argv[1], encoding='utf-8').read() != out:
    open(sys.argv[1], 'w', encoding='utf-8').write(out)
