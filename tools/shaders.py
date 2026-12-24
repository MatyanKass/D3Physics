#!/usr/bin/env python3
"""The shaders of examples/phone, each with its #include lines replaced by the files (once each) and the version line on top.

tools/shaders.py OUTDIR   writes OUTDIR/pond.frag.glsl and so on, ready for the compiler of OpenGL ES 3.0
import shaders; shaders.load()   {'pond.frag': source, ...}
"""
import os, re, sys

HERE = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'examples', 'phone', 'shaders')


def expand(name, seen):
    if name in seen:
        return ''
    seen.add(name)
    with open(os.path.join(HERE, name), encoding='utf-8') as f:
        return re.sub(r'^#include "([^"]+)"\n', lambda m: expand(m.group(1), seen), f.read(), flags=re.M)


def load():
    return {n[:-5]: '#version 300 es\n' + expand(n, set()) for n in sorted(os.listdir(HERE)) if n.endswith('.glsl')}


if __name__ == '__main__':
    os.makedirs(sys.argv[1], exist_ok=True)
    for name, text in load().items():
        if '.' in name:   # the others are only included
            with open(os.path.join(sys.argv[1], name + '.glsl'), 'w', encoding='utf-8') as f:
                f.write(text)
