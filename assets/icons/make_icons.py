#!/usr/bin/env python3
"""rea-box palette icons: one SVG per material or tool (an object that says what it is, like a
sand pile with a shovel or a steel beam), on a background colour of its group. Run it to write
svg/*.svg, png/*.png (128 px) and atlas.png. Original drawings for rea-box."""
import os, sys, subprocess

OUT = os.path.dirname(os.path.abspath(__file__))
K = '#1a1a1a'   # outline
SW = 'stroke="#1a1a1a" stroke-width="3" stroke-linejoin="round" stroke-linecap="round"'
GROUP = {  # background per group
    'solid': '#f2f2f2', 'liquid': '#86dcf7', 'burn': '#fff38a', 'hot': '#f57d0e', 'powder': '#c9f27e',
    'gas': '#d9ecf2', 'elec': '#dde3ea', 'machine': '#b7c3cc', 'nuclear': '#a6e08a', 'tool': '#7a7a7a',
}

def svg(body, group):
    return (f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 100 100" width="100" height="100">'
            f'<rect width="100" height="100" fill="{GROUP[group]}"/>{body}</svg>')

def flame(cx, cy, s, outer='#ff8a00', inner='#ffe14d'):
    return (f'<path d="M{cx} {cy-30*s} C{cx+22*s} {cy-8*s} {cx+20*s} {cy+18*s} {cx} {cy+22*s} C{cx-20*s} {cy+18*s} {cx-22*s} {cy-6*s} {cx-6*s} {cy-16*s} '
            f'C{cx-6*s} {cy-6*s} {cx-2*s} {cy-2*s} {cx+2*s} {cy-4*s} C{cx+4*s} {cy-14*s} {cx+2*s} {cy-22*s} {cx} {cy-30*s}Z" fill="{outer}" {SW}/>'
            f'<path d="M{cx} {cy-6*s} C{cx+10*s} {cy+4*s} {cx+9*s} {cy+16*s} {cx} {cy+17*s} C{cx-9*s} {cy+16*s} {cx-9*s} {cy+4*s} {cx} {cy-6*s}Z" fill="{inner}"/>')

def drop(cx, cy, s, fill):
    return (f'<path d="M{cx} {cy-26*s} C{cx+6*s} {cy-12*s} {cx+18*s} {cy-2*s} {cx+18*s} {cy+10*s} A{18*s} {18*s} 0 0 1 {cx-18*s} {cy+10*s} '
            f'C{cx-18*s} {cy-2*s} {cx-6*s} {cy-12*s} {cx} {cy-26*s}Z" fill="{fill}" {SW}/>'
            f'<path d="M{cx-8*s} {cy+6*s} Q{cx-8*s} {cy+16*s} {cx+2*s} {cy+18*s}" fill="none" stroke="#ffffff" stroke-width="{4*s}" stroke-linecap="round"/>')

def pile(fill, dots):
    p = f'<path d="M12 80 Q30 40 50 36 Q70 40 88 80 Z" fill="{fill}" {SW}/>'
    for (x, y) in [(36, 66), (46, 56), (58, 62), (68, 72), (30, 76), (52, 74), (62, 50)]:
        p += f'<circle cx="{x}" cy="{y}" r="2" fill="{dots}"/>'
    return p

def barrel(fill, mark):
    return (f'<rect x="28" y="16" width="44" height="68" rx="5" fill="{fill}" {SW}/>'
            f'<line x1="28" y1="34" x2="72" y2="34" {SW}/><line x1="28" y1="66" x2="72" y2="66" {SW}/>'
            f'<circle cx="50" cy="50" r="9" fill="#fff4d6" {SW}/>{mark}')

def bricks(fill, mortar, star=False):
    b = ''
    for r in range(4):
        y = 20 + r * 15
        off = 0 if r % 2 == 0 else 11
        for c in range(-1, 4):
            x = 14 + off + c * 22
            x0, x1 = max(x, 14), min(x + 20, 86)
            if x1 - x0 > 4:
                b += f'<rect x="{x0}" y="{y}" width="{x1-x0}" height="12" rx="2" fill="{fill}" stroke="{mortar}" stroke-width="2.5"/>'
    if star:
        b = ('<path d="M50 6 L58 30 L84 24 L66 44 L90 58 L64 60 L70 86 L50 70 L30 86 L36 60 L10 58 L34 44 L16 24 L42 30 Z" fill="#ffb64d"/>' + b)
    return b


def ibeam():
    """A steel I-beam: its I-shaped end towards us, the beam going back up and to the right."""
    I = [(14, 46), (50, 46), (50, 54), (36, 54), (36, 76), (50, 76), (50, 84), (14, 84), (14, 76), (28, 76), (28, 54), (14, 54)]
    dx, dy = 34, -30
    pts = lambda pp, ox=0, oy=0: ' '.join(f'{x+ox},{y+oy}' for x, y in pp)
    out = f'<polygon points="{pts(I, dx, dy)}" fill="#7d848f" {SW}/>'
    # faces seen from above-right: top of the upper flange, right ends of the flanges, right side of the web
    # far to near: the lower flange and the web first, the upper flange over them
    faces = [((36, 76), (50, 76)), ((50, 76), (50, 84)), ((36, 54), (36, 76)), ((50, 46), (50, 54)), ((14, 46), (50, 46))]
    shades = ['#dfe3e8', '#a3aab5', '#b6bcc6', '#a3aab5', '#e9edf2']
    for (a, b), col in zip(faces, shades):
        quad = [a, b, (b[0] + dx, b[1] + dy), (a[0] + dx, a[1] + dy)]
        out += f'<polygon points="{pts(quad)}" fill="{col}" {SW}/>'
    out += f'<polygon points="{pts(I)}" fill="#c9ced6" {SW}/>'
    out += '<path d="M18 50 H46" stroke="#f4f6f8" stroke-width="3" stroke-linecap="round"/>'
    return out

def plate(sym, num, fill='#ffffff', ink='#1a1a1a', extra=''):
    """A chemical element like a cell of the periodic table: number in the corner, big symbol."""
    n = len(sym.replace('₂', '').replace('₄', ''))
    size = 44 if n == 1 else (36 if n == 2 else 28)
    return (f'<rect x="12" y="12" width="76" height="76" rx="8" fill="{fill}" {SW}/>' +
            (f'<text x="20" y="30" font-family="DejaVu Sans, sans-serif" font-weight="bold" font-size="14" fill="{ink}">{num}</text>' if num != '' else '') +
            f'<text x="50" y="72" font-family="DejaVu Sans, sans-serif" font-weight="bold" font-size="{size}" text-anchor="middle" fill="{ink}">{sym}</text>' + extra)

ICONS = {
    # solids
    'wall': ('solid', bricks('#9a9a9a', K)),
    'wall-strong': ('solid', bricks('#6a6a6a', K, star=True)),
    'iron': ('solid', ibeam()),
    'copper': ('elec', plate('Cu', 29, '#f0a060')),
    'nichrome': ('elec', '<path d="M14 50 ' + ' '.join(f'Q{20+i*12} {30 if i%2==0 else 70} {26+i*12} 50' for i in range(6)) + '" fill="none" stroke="#ff7a20" stroke-width="7" stroke-linecap="round"/><path d="M14 50 ' + ' '.join(f'Q{20+i*12} {30 if i%2==0 else 70} {26+i*12} 50' for i in range(6)) + '" fill="none" stroke="#1a1a1a" stroke-width="2"/>'),
    'graphite': ('nuclear', plate('C', 6, '#3a3a42', '#f0f0f4')),
    'sieve': ('machine', '<path d="M36 34 V12 M28 20 L36 10 L44 20" stroke="#ffffff" stroke-width="5" fill="none" stroke-linecap="round" stroke-linejoin="round"/>'
        '<path d="M56 30 Q50 24 56 18 Q62 12 56 6" stroke="#ffffff" stroke-width="4" fill="none" stroke-linecap="round"/>'
        '<rect x="10" y="42" width="80" height="14" fill="#c9ced6" ' + SW + '/>' + ''.join(f'<rect x="{x}" y="46" width="4" height="6" fill="#2a2e34"/>' for x in range(16, 86, 8)) +
        drop(34, 78, 0.45, '#2a8cff') + drop(62, 82, 0.45, '#2a8cff')),
    'turbine': ('machine', '<path d="M8 40 Q16 30 22 38 Q28 28 34 38" stroke="#ffffff" stroke-width="5" fill="none" stroke-linecap="round"/>'
        '<path d="M16 46 L44 36 V80 L16 70 Z" fill="#9aa3ae" ' + SW + '/>' + ''.join(f'<line x1="{x}" y1="{46-(x-16)*10/28+3}" x2="{x}" y2="{70+(x-16)*10/28-3}" stroke="#4a525c" stroke-width="2.5"/>' for x in (22, 28, 34, 40)) +
        '<rect x="44" y="54" width="14" height="8" fill="#6a717a" ' + SW + '/><rect x="58" y="42" width="32" height="32" rx="4" fill="#3a4a6a" ' + SW + '/>'
        '<path d="M77 46 L66 60 H74 L70 70 L82 56 H74 Z" fill="#ffd21a" stroke="#1a1a1a" stroke-width="1.5"/>'),
    'cooler': ('liquid', '<rect x="18" y="30" width="64" height="44" rx="4" fill="#9ad8f0" ' + SW + '/>' + ''.join(f'<line x1="{x}" y1="30" x2="{x}" y2="74" stroke="#3a90b0" stroke-width="4"/>' for x in range(28, 80, 10)) + '<path d="M50 10 V26 M43 14 L57 22 M57 14 L43 22" stroke="#ffffff" stroke-width="4" stroke-linecap="round"/>'),
    'control rod': ('nuclear', '<rect x="40" y="14" width="20" height="72" rx="3" fill="#b8c0ca" ' + SW + '/>' + ''.join(f'<rect x="40" y="{y}" width="20" height="5" fill="#e8c020"/>' for y in (26, 46, 66)) + '<path d="M20 30 L20 70 M12 38 L20 28 L28 38 M12 62 L20 72 L28 62" ' + SW + ' fill="none"/>'),
    # powders
    'sand': ('powder', pile('#e6c77a', '#a8884a') + '<path d="M66 20 L56 56" stroke="#8a5a2a" stroke-width="5" stroke-linecap="round"/><path d="M50 52 L62 54 L58 68 L48 64 Z" fill="#8a8f96" ' + SW + '/>'),
    'earth': ('powder', pile('#7a5232', '#3e2614') + '<path d="M50 36 Q46 22 38 20 M50 36 Q54 24 64 22" stroke="#4a9a30" stroke-width="5" fill="none" stroke-linecap="round"/>'),
    # liquids
    'water': ('liquid', drop(50, 52, 1.1, '#2a8cff')),
    'ice': ('liquid', '<path d="M22 44 L50 30 L78 44 L78 72 L50 86 L22 72 Z" fill="#7fb8ff" ' + SW + '/><path d="M22 44 L50 58 L78 44 M50 58 V86" ' + SW + ' fill="none"/><path d="M30 46 L48 37" stroke="#e8f4ff" stroke-width="4" stroke-linecap="round"/>'),
    'oil': ('burn', barrel('#5a4420', '<path d="M50 44 C54 50 55 52 50 56 C45 52 46 50 50 44Z" fill="#1a1a1a"/>')),
    'molten iron': ('hot', '<path d="M18 30 H66 L60 58 H24 Z" fill="#6a6e76" ' + SW + '/><path d="M66 34 L82 30" ' + SW + '/><path d="M58 52 Q70 60 66 86" stroke="#ffb040" stroke-width="9" fill="none" stroke-linecap="round"/><rect x="24" y="32" width="38" height="8" fill="#ffb040"/>'),
    'corium': ('nuclear', '<path d="M16 70 Q20 44 42 48 Q56 30 74 46 Q90 52 84 72 Z" fill="#ff6020" ' + SW + '/>' + ''.join(f'<circle cx="{x}" cy="{y}" r="3.5" fill="#80ff40"/>' for x, y in [(40, 60), (60, 54), (70, 66)])),
    # gases
    'air': ('gas', '<path d="M16 38 H60 A10 10 0 1 0 50 28 M16 54 H74 A10 10 0 1 1 64 64 M22 70 H48" stroke="#5a7a8a" stroke-width="6" fill="none" stroke-linecap="round"/>'),
    'steam': ('gas', '<path d="M30 70 H70 L66 86 H34 Z" fill="#c9ced6" ' + SW + '/>' + ''.join(f'<path d="M{x} 62 Q{x-8} 50 {x} 40 Q{x+8} 30 {x} 18" stroke="#ffffff" stroke-width="5" fill="none" stroke-linecap="round"/>' for x in (38, 50, 62))),
    'smoke': ('gas', '<circle cx="38" cy="62" r="16" fill="#5a5a5a" ' + SW + '/><circle cx="60" cy="50" r="18" fill="#6e6e6e" ' + SW + '/><circle cx="46" cy="34" r="13" fill="#868686" ' + SW + '/>'),
    'hydrogen': ('gas', plate('H₂', 1, '#80ffff')),
    'oxygen': ('gas', plate('O₂', 8, '#7aa0ff')),
    # fire and fuel
    'fire': ('hot', flame(50, 56, 1.25)),
    'wood': ('burn', '<path d="M14 62 L58 30 L88 46 L44 78 Z" fill="#c57a3a" ' + SW + '/><path d="M14 62 L44 78 L44 86 L14 70 Z" fill="#8a4a1a" ' + SW + '/><path d="M44 78 L88 46 L88 54 L44 86Z" fill="#a05a24" ' + SW + '/><ellipse cx="54" cy="52" rx="8" ry="4" fill="none" stroke="#7a3a10" stroke-width="2.5"/>'),
    # electric
    # nuclear
    'uranium': ('nuclear', plate('U', 92, '#c8f07a')),
    'decay': ('nuclear', '<path d="M50 50 L18 20 M50 50 L86 30 M50 50 L80 84 M50 50 L22 78" stroke="#d01010" stroke-width="6" stroke-linecap="round"/><circle cx="50" cy="50" r="10" fill="#ff3030" ' + SW + '/>' + ''.join(f'<circle cx="{x}" cy="{y}" r="4" fill="#801010"/>' for x, y in [(18, 20), (86, 30), (80, 84), (22, 78)])),
    # machines
    'pump': ('machine', '<rect x="26" y="40" width="26" height="44" rx="3" fill="#2a3a5a" ' + SW + '/><path d="M52 50 H82 V62 H70" fill="none" stroke="#2a3a5a" stroke-width="9" stroke-linecap="round"/><path d="M39 40 V22 Q39 14 50 14 L74 22" stroke="#2a3a5a" stroke-width="6" fill="none" stroke-linecap="round"/><path d="M58 78 L82 78 L74 70 M82 78 L74 86" ' + SW + ' fill="none"/>'),
    'conveyor': ('machine', '<path d="M30 50 Q40 30 50 28 Q60 30 70 50 Z" fill="#e6c77a" ' + SW + '/><rect x="12" y="50" width="76" height="18" rx="9" fill="#5a5048" ' + SW + '/><circle cx="21" cy="59" r="6" fill="#c9ced6"/><circle cx="79" cy="59" r="6" fill="#c9ced6"/><circle cx="50" cy="59" r="6" fill="#c9ced6"/><path d="M40 80 H64 L56 74 M64 80 L56 86" ' + SW + ' fill="none"/>'),
    # more elements
    'gallium': ('elec', plate('Ga', 31, '#c8ccd4')),
    'aluminium': ('elec', plate('Al', 13, '#e4e8ec')),
    'nitrogen': ('gas', plate('N₂', 7, '#b8c0e8')),
    'liquid nitrogen': ('liquid', plate('N₂', 7, '#d8f0ff', extra=drop(74, 30, 0.32, '#7ac8ff'))),
    # our blocks
    'battery': ('elec', '<rect x="16" y="32" width="68" height="36" rx="5" fill="#e0c030" ' + SW + '/><rect x="84" y="42" width="8" height="16" fill="#d0d4da" ' + SW + '/>'
                '<rect x="16" y="32" width="28" height="36" rx="5" fill="#3048e0" ' + SW + '/><path d="M24 50 H36" stroke="#fff" stroke-width="5" stroke-linecap="round"/>'
                '<path d="M64 50 H76 M70 44 V56" stroke="#d02020" stroke-width="5" stroke-linecap="round"/>'),
    'electromagnet': ('elec', '<path d="M24 18 V60 A26 26 0 0 0 76 60 V18" fill="none" stroke="#9ca0a8" stroke-width="16" stroke-linecap="butt"/>'
                '<path d="M24 18 V60 A26 26 0 0 0 76 60 V18" fill="none" stroke="#1a1a1a" stroke-width="3"/>'
                + ''.join(f'<line x1="14" y1="{y}" x2="34" y2="{y+4}" stroke="#c8743a" stroke-width="4"/>' for y in range(22, 56, 7))
                + '<rect x="14" y="10" width="20" height="10" fill="#d03030" ' + SW + '/><rect x="66" y="10" width="20" height="10" fill="#3048e0" ' + SW + '/>'
                '<path d="M42 30 L36 26 M58 30 L64 26 M50 28 V20" stroke="#ffd21a" stroke-width="4" stroke-linecap="round"/>'),
    'source': ('machine', '<rect x="8" y="22" width="18" height="22" fill="#8a8f96" ' + SW + '/><path d="M26 28 H62 Q74 28 74 40 V50" fill="none" stroke="#c9ced6" stroke-width="12"/>'
                '<path d="M26 28 H62 Q74 28 74 40 V50" fill="none" stroke="#1a1a1a" stroke-width="2"/><rect x="40" y="12" width="12" height="12" fill="#d03030" ' + SW + '/><rect x="32" y="8" width="28" height="6" rx="3" fill="#d03030" ' + SW + '/>'
                + drop(74, 72, 0.5, '#2a8cff')),
    # matter
    'stone': ('solid', '<path d="M16 76 L24 44 L46 30 L72 36 L86 58 L80 78 Z" fill="#8a8a90" ' + SW + '/><path d="M24 44 L44 52 L72 36 M44 52 L48 78" stroke="#5e5e64" stroke-width="3" fill="none"/><path d="M30 46 L40 40" stroke="#c0c0c6" stroke-width="3" stroke-linecap="round"/>'),
    'lava': ('hot', '<path d="M10 60 Q30 46 50 58 Q70 70 90 56 V90 H10 Z" fill="#ff5a10" ' + SW + '/><path d="M20 72 Q34 64 48 72 M58 80 Q70 72 82 78" stroke="#ffe060" stroke-width="5" fill="none" stroke-linecap="round"/>'
                '<path d="M30 52 L40 40 L52 52 Z" fill="#3a2a22" ' + SW + '/><circle cx="66" cy="34" r="4" fill="#ffb040"/><circle cx="58" cy="22" r="3" fill="#ffb040"/>'),
    'glass': ('solid', '<rect x="22" y="14" width="56" height="72" fill="#c8eaf4" fill-opacity="0.9" ' + SW + '/><path d="M30 40 L50 22 M30 58 L64 26 M54 80 L70 64" stroke="#ffffff" stroke-width="5" stroke-linecap="round"/>'),
    'diamond': ('solid', '<path d="M22 38 L36 22 H64 L78 38 L50 84 Z" fill="#c8f4ff" ' + SW + '/><path d="M22 38 H78 M36 22 L44 38 L50 84 L56 38 L64 22 M44 38 L50 22 L56 38" stroke="#1a1a1a" stroke-width="2" fill="none"/><path d="M28 36 L38 26" stroke="#ffffff" stroke-width="3"/>'),
    'coal': ('powder', '<path d="M18 74 L24 54 L42 48 L50 62 L40 78 Z" fill="#2a2a30" ' + SW + '/><path d="M46 76 L52 50 L70 42 L84 56 L78 78 Z" fill="#202024" ' + SW + '/><path d="M34 36 L46 24 L62 30 L58 44 L42 46 Z" fill="#34343a" ' + SW + '/>'
                '<path d="M28 56 L36 52 M56 52 L66 48 M44 30 L52 28" stroke="#7a7a86" stroke-width="3" stroke-linecap="round"/>'),
    'snow': ('liquid', '<path d="M12 84 Q30 60 50 58 Q72 60 88 84 Z" fill="#ffffff" ' + SW + '/><path d="M50 12 V44 M36 20 L64 36 M64 20 L36 36" stroke="#ffffff" stroke-width="5" stroke-linecap="round"/><path d="M50 12 V44 M36 20 L64 36 M64 20 L36 36" stroke="#5aa0d8" stroke-width="2" stroke-linecap="round"/>'),
    'petrol': ('burn', '<path d="M24 26 H64 L78 40 V86 H24 Z" fill="#d03030" ' + SW + '/><rect x="30" y="14" width="22" height="12" rx="2" fill="#8a8f96" ' + SW + '/><path d="M32 48 L68 76 M68 48 L32 76" stroke="#ffffff" stroke-width="4"/>'
                + drop(74, 22, 0.35, '#e8d060')),
    'crude oil': ('burn', '<path d="M30 86 L44 20 H56 L70 86" fill="none" ' + SW + '/><path d="M34 66 H66 M38 46 H62" ' + SW + '/><path d="M20 30 H80 L76 20 H24 Z" fill="#4a4a52" ' + SW + '/>' + drop(50, 70, 0.55, '#1a1410')),
    'acid': ('powder', '<path d="M40 14 H60 V38 L80 80 Q82 86 76 86 H24 Q18 86 20 80 L40 38 Z" fill="#f2f2f2" ' + SW + '/><path d="M30 62 H70 L78 80 Q80 84 76 84 H24 Q20 84 22 80 Z" fill="#60ff30"/>'
                '<circle cx="44" cy="72" r="4" fill="#d8ffc8"/><circle cx="58" cy="66" r="3" fill="#d8ffc8"/><circle cx="52" cy="50" r="3" fill="#60ff30"/><path d="M40 38 L20 80 Q18 86 24 86 H76 Q82 86 80 80 L60 38" fill="none" ' + SW + '/>'),
    'methane': ('gas', '<rect x="30" y="56" width="40" height="30" rx="4" fill="#5a6a7a" ' + SW + '/><rect x="44" y="46" width="12" height="10" fill="#8a8f96" ' + SW + '/>'
                '<path d="M50 14 C62 26 62 40 50 46 C38 40 38 26 50 14 Z" fill="#3a8aff" ' + SW + '/><path d="M50 26 C56 32 56 40 50 44 C44 40 44 32 50 26Z" fill="#c8e8ff"/><text x="50" y="78" font-family="DejaVu Sans, sans-serif" font-weight="bold" font-size="13" text-anchor="middle" fill="#ffffff">CH₄</text>'),
    'paraffin': ('burn', '<rect x="36" y="40" width="28" height="46" rx="3" fill="#f8f2dc" ' + SW + '/><path d="M36 46 Q42 54 44 46 Q48 58 52 46" fill="#f8f2dc" stroke="#1a1a1a" stroke-width="2"/><path d="M50 40 V32" ' + SW + '/>' + flame(50, 24, 0.45)),
    # signals
    'wire': ('elec', '<path d="M10 70 Q30 70 40 50 T70 30 H90" fill="none" stroke="#2a2a30" stroke-width="14" stroke-linecap="round"/><path d="M10 70 Q30 70 40 50 T70 30 H90" fill="none" stroke="#5a5a64" stroke-width="9" stroke-linecap="round"/><path d="M4 70 H12 M88 30 H96" stroke="#e08a48" stroke-width="5" stroke-linecap="round"/>'),
    'switch': ('elec', '<rect x="18" y="58" width="64" height="18" rx="4" fill="#606870" ' + SW + '/><circle cx="30" cy="58" r="6" fill="#1a1a1a"/><circle cx="72" cy="58" r="6" fill="#1a1a1a"/>'
                '<path d="M30 58 L68 32" stroke="#e05050" stroke-width="7" stroke-linecap="round"/><circle cx="68" cy="32" r="6" fill="#e05050" ' + SW + '/>'),
    'lamp': ('elec', '<path d="M50 14 A24 24 0 0 1 64 58 V66 H36 V58 A24 24 0 0 1 50 14 Z" fill="#ffe860" ' + SW + '/><rect x="36" y="66" width="28" height="16" rx="3" fill="#9ca0a8" ' + SW + '/>'
                '<path d="M42 50 L46 40 L50 50 L54 40 L58 50" stroke="#c88a20" stroke-width="3" fill="none"/><path d="M14 30 L22 34 M86 30 L78 34 M50 4 V10" stroke="#ffd21a" stroke-width="4" stroke-linecap="round"/>'),
    'gate': ('elec', '<path d="M24 22 H50 A28 28 0 0 1 50 78 H24 Z" fill="#8affb0" ' + SW + '/><path d="M8 36 H24 M8 64 H24 M78 50 H94" ' + SW + '/>'
                '<text x="46" y="58" font-family="DejaVu Sans, sans-serif" font-weight="bold" font-size="20" text-anchor="middle" fill="#1a1a1a">И</text>'),
    'bus': ('elec', ''.join(f'<path d="M8 {y} H92" stroke="{c}" stroke-width="4"/>' for y, c in zip(range(26, 78, 7), ['#e05050', '#e0a030', '#e0e040', '#50c050', '#40a0e0', '#6060e0', '#c060e0', '#e0e0e0']))
                + '<rect x="6" y="20" width="88" height="56" rx="6" fill="none" ' + SW + '/><text x="50" y="94" font-family="DejaVu Sans, sans-serif" font-weight="bold" font-size="14" text-anchor="middle" fill="#1a1a1a">16</text>'),
    'bus writer': ('elec', '<path d="M8 50 H40" stroke="#5a5a64" stroke-width="8" stroke-linecap="round"/><path d="M2 50 H8" stroke="#e08a48" stroke-width="4"/><path d="M40 24 L70 38 V62 L40 76 Z" fill="#a0c0ff" ' + SW + '/>' + ''.join(f'<path d="M70 {y} H92" stroke="#3a4a7a" stroke-width="3"/>' for y in range(40, 62, 5)) + '<path d="M50 44 L58 50 L50 56" stroke="#1a1a1a" stroke-width="3" fill="none"/>'),
    'bus reader': ('elec', ''.join(f'<path d="M8 {y} H30" stroke="#3a4a7a" stroke-width="3"/>' for y in range(40, 62, 5)) + '<path d="M30 38 L60 24 V76 L30 62 Z" fill="#c0a0ff" ' + SW + '/><path d="M60 50 H92" stroke="#5a5a64" stroke-width="8" stroke-linecap="round"/><path d="M92 50 H98" stroke="#e08a48" stroke-width="4"/><path d="M40 44 L48 50 L40 56" stroke="#1a1a1a" stroke-width="3" fill="none"/>'),
    'laser': ('elec', '<rect x="10" y="38" width="44" height="24" rx="4" fill="#6a6e76" ' + SW + '/><rect x="54" y="44" width="10" height="12" fill="#3a3a42" ' + SW + '/>'
                '<path d="M64 50 H94" stroke="#ff3030" stroke-width="6" stroke-linecap="round"/><path d="M64 50 H94" stroke="#ffd0d0" stroke-width="2"/><circle cx="22" cy="50" r="5" fill="#ff3030"/>'),
    'carbon dioxide': ('gas', plate('CO₂', '', '#b8c4b8')),
    'toxic smoke': ('gas', '<circle cx="36" cy="58" r="18" fill="#8a9a40" ' + SW + '/><circle cx="60" cy="46" r="20" fill="#9aaa50" ' + SW + '/><circle cx="48" cy="30" r="13" fill="#aaba60" ' + SW + '/>'
                '<path d="M50 52 L70 88 H30 Z" fill="#ffd21a" ' + SW + '/><path d="M50 62 V76 M50 80 V82" stroke="#1a1a1a" stroke-width="4" stroke-linecap="round"/>'),
    'rubble': ('powder', '<path d="M14 84 L20 66 L34 62 L40 76 L30 86 Z" fill="#7a7068" ' + SW + '/><path d="M38 84 L44 58 L62 52 L70 70 L60 86 Z" fill="#8a8078" ' + SW + '/><path d="M64 86 L70 70 L84 68 L88 86 Z" fill="#6a625a" ' + SW + '/><path d="M30 50 L40 40 L52 46 L46 58 Z" fill="#9a9088" ' + SW + '/>'),
    'glass shards': ('powder', '<path d="M16 80 L30 50 L40 82 Z" fill="#c8eaf4" ' + SW + '/><path d="M44 84 L56 40 L70 84 Z" fill="#b0dcea" ' + SW + '/><path d="M70 70 L84 56 L88 84 Z" fill="#c8eaf4" ' + SW + '/><path d="M52 56 L56 46" stroke="#ffffff" stroke-width="3"/>'),
    'molten copper': ('hot', '<path d="M18 30 H66 L60 58 H24 Z" fill="#6a6e76" ' + SW + '/><path d="M66 34 L82 30" ' + SW + '/><path d="M58 52 Q70 60 66 86" stroke="#ff9050" stroke-width="9" fill="none" stroke-linecap="round"/><rect x="24" y="32" width="38" height="8" fill="#ff9050"/><text x="40" y="54" font-family="DejaVu Sans, sans-serif" font-weight="bold" font-size="13" text-anchor="middle" fill="#ffffff">Cu</text>'),
    # tools
    'physics-select': ('tool', '<rect x="16" y="20" width="56" height="50" fill="none" stroke="#ffffff" stroke-width="4" stroke-dasharray="8 5"/>'
                '<rect x="28" y="34" width="30" height="24" fill="#c57a3a" ' + SW + '/><path d="M74 62 Q86 70 80 86" stroke="#ffd21a" stroke-width="5" fill="none" stroke-linecap="round"/><path d="M72 80 L80 88 L88 78" stroke="#ffd21a" stroke-width="5" fill="none" stroke-linecap="round"/>'),
    'physics-edit': ('tool', '<rect x="22" y="30" width="34" height="34" fill="#9ca0a8" ' + SW + ' transform="rotate(-25 39 47)"/>'
                '<path d="M66 22 A22 22 0 1 1 30 78" stroke="#ffffff" stroke-width="5" fill="none"/><path d="M22 72 L30 80 L40 72" stroke="#ffffff" stroke-width="5" fill="none" stroke-linecap="round"/>'
                '<text x="74" y="90" font-family="DejaVu Sans, sans-serif" font-weight="bold" font-size="16" text-anchor="middle" fill="#ffd21a">45°</text>'),
    'hand': ('tool', '<path d="M34 86 L26 60 Q24 52 30 52 L36 64 V26 Q36 20 41 20 Q46 20 46 26 V52 V22 Q46 16 51 16 Q56 16 56 22 V52 V26 Q56 20 61 20 Q66 20 66 26 V54 V36 Q66 30 71 30 Q76 30 76 36 V64 Q76 80 64 86 Z" fill="#f2c8a0" ' + SW + '/>'),
    'tool-erase': ('tool', '<path d="M24 62 L56 30 L78 52 L50 80 L34 80 Z" fill="#2a2e34" ' + SW + '/><path d="M24 62 L40 46 L62 68 L50 80 L34 80 Z" fill="#ffffff" ' + SW + '/><line x1="22" y1="86" x2="80" y2="86" stroke="#2a2e34" stroke-width="3"/>'),
    'tool-pause': ('tool', '<rect x="30" y="24" width="14" height="52" rx="7" fill="#ffffff" ' + SW + '/><rect x="56" y="24" width="14" height="52" rx="7" fill="#ffffff" ' + SW + '/>'),
    'tool-save': ('tool', '<rect x="20" y="18" width="60" height="64" rx="4" fill="#2a3a6a" ' + SW + '/><rect x="32" y="18" width="34" height="18" fill="#c9ced6" ' + SW + '/><rect x="28" y="50" width="44" height="28" fill="#ffffff" ' + SW + '/>'),
    'tool-settings': ('tool', '<circle cx="50" cy="50" r="22" fill="#ffffff" ' + SW + '/>' + ''.join(f'<rect x="45" y="18" width="10" height="14" fill="#ffffff" {SW} transform="rotate({a} 50 50)"/>' for a in range(0, 360, 45)) + '<circle cx="50" cy="50" r="10" fill="#7a7a7a" ' + SW + '/>'),
    'tool-view': ('tool', '<defs><linearGradient id="hm" x1="0" x2="1"><stop offset="0" stop-color="#2a48d0"/><stop offset="0.5" stop-color="#40d040"/><stop offset="1" stop-color="#e03030"/></linearGradient></defs>'
        '<rect x="12" y="18" width="62" height="46" rx="3" fill="url(#hm)" ' + SW + '/>'
        '<circle cx="58" cy="58" r="16" fill="#ffffff" fill-opacity="0.55" ' + SW + '/><path d="M70 70 L86 86" stroke="#1a1a1a" stroke-width="8" stroke-linecap="round"/>'),
    'tool-heat': ('hot', flame(40, 58, 1.0) + '<path d="M70 70 V30 M62 40 L70 28 L78 40" stroke="#ffffff" stroke-width="6" fill="none" stroke-linecap="round"/>'),
    'tool-cool': ('liquid', '<path d="M40 22 V78 M24 34 L56 66 M56 34 L24 66" stroke="#ffffff" stroke-width="6" stroke-linecap="round"/><path d="M74 30 V70 M66 60 L74 72 L82 60" stroke="#1a3a6a" stroke-width="6" fill="none" stroke-linecap="round"/>'),
    'tool-probe': ('tool', '<rect x="40" y="14" width="20" height="56" rx="10" fill="#ffffff" ' + SW + '/><circle cx="50" cy="76" r="12" fill="#e03030" ' + SW + '/><rect x="46" y="40" width="8" height="34" fill="#e03030"/>' + ''.join(f'<line x1="60" y1="{y}" x2="66" y2="{y}" {SW}/>' for y in (24, 34, 44, 54))),
    'tool-current': ('elec', '<path d="M56 10 L26 56 H48 L40 90 L76 40 H54 Z" fill="#ffd21a" ' + SW + '/>'),
}


NAMES_RU = {
    'wall': 'Кирпич', 'wall-strong': 'Неуязвимый кирпич', 'iron': 'Сталь', 'copper': 'Медь (провод)',
    'nichrome': 'Нихром (нагрев)', 'graphite': 'Графит', 'sieve': 'Сито', 'turbine': 'Турбина',
    'cooler': 'Охладитель', 'control rod': 'Регулир. стержень', 'sand': 'Песок', 'earth': 'Земля',
    'water': 'Вода', 'ice': 'Лёд', 'oil': 'Масло', 'molten iron': 'Жидкое железо', 'corium': 'Кориум',
    'air': 'Воздух', 'steam': 'Пар', 'smoke': 'Дым', 'hydrogen': 'Водород', 'oxygen': 'Кислород',
    'fire': 'Огонь', 'wood': 'Дерево', 'battery+': 'Батарея +', 'battery-': 'Батарея −',
    'uranium': 'Уран', 'decay': 'Частица распада', 'pump': 'Насос', 'conveyor': 'Конвейер',
    'tool-erase': 'Ластик', 'tool-pause': 'Пауза', 'tool-save': 'Сохранить', 'tool-settings': 'Настройки',
    'tool-view': 'Режим просмотра', 'tool-heat': 'Нагреть', 'tool-cool': 'Охладить',
    'tool-probe': 'Термометр', 'tool-current': 'Ток',
    'gallium': 'Галлий', 'aluminium': 'Алюминий', 'nitrogen': 'Азот', 'liquid nitrogen': 'Жидкий азот',
    'battery': 'Батарея', 'electromagnet': 'Электромагнит', 'carbon dioxide': 'Углекислый газ', 'toxic smoke': 'Ядовитый дым', 'rubble': 'Щебень', 'glass shards': 'Осколки стекла', 'molten copper': 'Жидкая медь',
    'physics-select': 'Физ. выделение', 'physics-edit': 'Свойства физики', 'hand': 'Рука',
    'source': 'Кран', 'stone': 'Камень', 'lava': 'Лава', 'glass': 'Стекло', 'diamond': 'Алмаз', 'coal': 'Уголь',
    'wire': 'Провод', 'switch': 'Выключатель', 'lamp': 'Лампа', 'gate': 'Вентиль', 'bus': 'Шина',
    'bus writer': 'Кодировщик шины', 'bus reader': 'Декодер шины', 'laser': 'Лазер',
    'snow': 'Снег', 'petrol': 'Бензин', 'crude oil': 'Нефть', 'acid': 'Кислота', 'methane': 'Метан', 'paraffin': 'Парафин',
}

def main():
    os.makedirs(os.path.join(OUT, 'svg'), exist_ok=True)
    os.makedirs(os.path.join(OUT, 'png'), exist_ok=True)
    names = list(ICONS)
    for name in names:
        group, body = ICONS[name]
        fn = name.replace(' ', '_').replace('+', 'plus').replace('-', '_minus' if name.endswith('-') and name.startswith('battery') else '-')
        path = os.path.join(OUT, 'svg', fn + '.svg')
        with open(path, 'w') as f:
            f.write(svg(body, group))
        subprocess.run(['rsvg-convert', '-w', '128', '-h', '128', path, '-o', os.path.join(OUT, 'png', fn + '.png')], check=True)
    # atlas: 8 per row with a dark grid like a palette
    per, cell, gap, lab = 8, 128, 6, 26
    rows = (len(names) + per - 1) // per
    parts = []
    for k, name in enumerate(names):
        fn = name.replace(' ', '_').replace('+', 'plus').replace('-', '_minus' if name.endswith('-') and name.startswith('battery') else '-')
        x, y = gap + (k % per) * (cell + gap), gap + (k // per) * (cell + gap + lab)
        with open(os.path.join(OUT, 'svg', fn + '.svg')) as f:
            inner = f.read().replace('<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 100 100" width="100" height="100">', '').replace('</svg>', '')
        parts.append(f'<g transform="translate({x} {y}) scale({cell/100})">{inner}</g>')
        parts.append(f'<text x="{x + cell/2}" y="{y + cell + 19}" font-family="DejaVu Sans, sans-serif" font-size="{15 if len(NAMES_RU[name]) < 16 else 12.5}" text-anchor="middle" fill="#ffffff">{NAMES_RU[name]}</text>')
    W, H = gap + per * (cell + gap), gap + rows * (cell + gap + lab)
    atlas = f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}"><rect width="{W}" height="{H}" fill="#2e2e2e"/>{"".join(parts)}</svg>'
    with open(os.path.join(OUT, 'atlas.svg'), 'w') as f:
        f.write(atlas)
    subprocess.run(['rsvg-convert', os.path.join(OUT, 'atlas.svg'), '-o', os.path.join(OUT, 'atlas.png')], check=True)
    print(len(names), 'icons')

if __name__ == '__main__':
    main()
