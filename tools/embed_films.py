#!/usr/bin/env python3
"""tools/embed_films.py IN OUT.h   the films of fire (examples/phone/fire.films) as an array of C++."""
import os, sys
data = open(sys.argv[1], 'rb').read() if os.path.exists(sys.argv[1]) else b''
size = len(data)
data += b'\0' * (-size % 8)
words = ['0x%x' % int.from_bytes(data[i:i + 8], 'little') for i in range(0, len(data), 8)] or ['0']
lines = '\n'.join(','.join(words[i:i + 12]) + ',' for i in range(0, len(words), 12))
with open(sys.argv[2], 'w') as f:
    f.write('// Made by tools/embed_films.py.\n#include <cstddef>\nstatic const unsigned long long kFilmWords[] = {\n%s\n};\nstatic constexpr std::size_t kFilmSize = %d;\n' % (lines, size))
