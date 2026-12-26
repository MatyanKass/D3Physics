#!/usr/bin/env python3
"""The program icon for Windows, the same picture as on Android: three crates and a ball. make_icon.py out.ico"""
import struct
import sys
import zlib

BACK, CRATE, BALL, GROUND = (0x20, 0x26, 0x2B), (0xC9, 0x8A, 0x4B), (0xFF, 0x8A, 0x3D), (0xF2, 0xF0, 0xEA)


def at(x, y):
    """Colour and cover at a place of the 72 x 72 picture (the middle of Android's 108)."""
    r = 14
    dx, dy = max(r - x, x - (72 - r), 0), max(r - y, y - (72 - r), 0)
    if dx * dx + dy * dy > r * r:
        return None
    x, y = x + 18, y + 18
    for a, b in ((30, 56), (49, 56), (39.5, 37)):
        if a <= x <= a + 17 and b <= y <= b + 17:
            return CRATE
    if (x - 72) ** 2 + (y - 64.5) ** 2 <= 8.5 ** 2:
        return BALL
    return GROUND if 27 <= x <= 82 and 74.25 <= y <= 76.75 else BACK


def picture(n):
    rows = []
    s = 4   # samples a side
    for j in range(n):
        row = []
        for i in range(n):
            hits = [c for c in (at((i + (a + 0.5) / s) * 72 / n, (j + (b + 0.5) / s) * 72 / n) for a in range(s) for b in range(s)) if c]
            row.append(tuple(sum(c[k] for c in hits) // max(1, len(hits)) for k in range(3)) + (255 * len(hits) // (s * s),))
        rows.append(row)
    return rows


def bitmap(n):   # 32 bits, from the bottom up, with an empty mask behind it
    body = b"".join(bytes((c[2], c[1], c[0], c[3])) for row in reversed(picture(n)) for c in row)
    mask = bytes((n + 31) // 32 * 4 * n)
    return struct.pack("<IiiHHIIiiII", 40, n, 2 * n, 1, 32, 0, len(body) + len(mask), 0, 0, 0, 0) + body + mask


def png(n):
    raw = b"".join(b"\0" + b"".join(bytes(c) for c in row) for row in picture(n))
    part = lambda name, data: struct.pack(">I", len(data)) + name + data + struct.pack(">I", zlib.crc32(name + data))
    return b"\x89PNG\r\n\x1a\n" + part(b"IHDR", struct.pack(">IIBBBBB", n, n, 8, 6, 0, 0, 0)) + part(b"IDAT", zlib.compress(raw, 9)) + part(b"IEND", b"")


images = [(16, bitmap(16)), (32, bitmap(32)), (48, bitmap(48)), (256, png(256))]
place = 6 + 16 * len(images)
out = struct.pack("<HHH", 0, 1, len(images))
for n, data in images:
    out += struct.pack("<BBBBHHII", n % 256, n % 256, 0, 0, 1, 32, len(data), place)
    place += len(data)
with open(sys.argv[1], "wb") as f:
    f.write(out + b"".join(d for _, d in images))
