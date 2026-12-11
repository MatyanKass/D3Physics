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

ICONS = {
    # solids
    'wall': ('solid', bricks('#9a9a9a', K)),
    'wall-strong': ('solid', bricks('#6a6a6a', K, star=True)),
    'iron': ('solid', ibeam()),
    'copper': ('elec', '<rect x="30" y="20" width="40" height="60" fill="#c8743a" ' + SW + '/>' + ''.join(f'<path d="M30 {y} Q50 {y+5} 70 {y}" stroke="#7a3a10" stroke-width="2" fill="none"/>' for y in range(26, 80, 6)) +
        '<rect x="22" y="14" width="56" height="8" rx="2" fill="#8a8f96" ' + SW + '/><rect x="22" y="78" width="56" height="8" rx="2" fill="#8a8f96" ' + SW + '/>'
        '<path d="M70 50 Q86 50 88 70" stroke="#e08a48" stroke-width="5" fill="none" stroke-linecap="round"/>'),
    'nichrome': ('elec', '<path d="M14 50 ' + ' '.join(f'Q{20+i*12} {30 if i%2==0 else 70} {26+i*12} 50' for i in range(6)) + '" fill="none" stroke="#ff7a20" stroke-width="7" stroke-linecap="round"/><path d="M14 50 ' + ' '.join(f'Q{20+i*12} {30 if i%2==0 else 70} {26+i*12} 50' for i in range(6)) + '" fill="none" stroke="#1a1a1a" stroke-width="2"/>'),
    'graphite': ('nuclear', '<path d="M20 40 L50 26 L80 40 L80 72 L50 86 L20 72 Z" fill="#2e2e34" ' + SW + '/><path d="M20 40 L50 54 L80 40 M50 54 V86" ' + SW + ' fill="none"/>'
        '<path d="M26 44 L46 53" stroke="#9a9ca6" stroke-width="3" stroke-linecap="round"/>'
        '<text x="66" y="72" font-family="DejaVu Sans, sans-serif" font-weight="bold" font-size="20" text-anchor="middle" fill="#e8e8ee">C</text>'),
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
    'hydrogen': ('gas', '<ellipse cx="50" cy="40" rx="24" ry="28" fill="#80ffff" ' + SW + '/><path d="M50 68 Q44 78 52 88" stroke="#1a1a1a" stroke-width="2.5" fill="none"/><text x="50" y="50" font-family="DejaVu Sans, sans-serif" font-weight="bold" font-size="26" text-anchor="middle" fill="#1a1a1a">H₂</text>'),
    'oxygen': ('gas', '<rect x="32" y="22" width="36" height="66" rx="14" fill="#3a6ad0" ' + SW + '/><rect x="42" y="12" width="16" height="12" fill="#8a8f96" ' + SW + '/><text x="50" y="64" font-family="DejaVu Sans, sans-serif" font-weight="bold" font-size="22" text-anchor="middle" fill="#ffffff">O₂</text>'),
    # fire and fuel
    'fire': ('hot', flame(50, 56, 1.25)),
    'wood': ('burn', '<path d="M14 62 L58 30 L88 46 L44 78 Z" fill="#c57a3a" ' + SW + '/><path d="M14 62 L44 78 L44 86 L14 70 Z" fill="#8a4a1a" ' + SW + '/><path d="M44 78 L88 46 L88 54 L44 86Z" fill="#a05a24" ' + SW + '/><ellipse cx="54" cy="52" rx="8" ry="4" fill="none" stroke="#7a3a10" stroke-width="2.5"/>'),
    # electric
    'battery+': ('elec', '<rect x="30" y="22" width="40" height="64" rx="6" fill="#d03030" ' + SW + '/><rect x="42" y="14" width="16" height="9" fill="#d0d4da" ' + SW + '/><path d="M50 42 V66 M38 54 H62" stroke="#ffffff" stroke-width="7" stroke-linecap="round"/>'),
    'battery-': ('elec', '<rect x="30" y="22" width="40" height="64" rx="6" fill="#2a48d0" ' + SW + '/><rect x="42" y="14" width="16" height="9" fill="#d0d4da" ' + SW + '/><path d="M38 54 H62" stroke="#ffffff" stroke-width="7" stroke-linecap="round"/>'),
    # nuclear
    'uranium': ('nuclear', '<circle cx="50" cy="50" r="32" fill="#ffe14d" ' + SW + '/>' + ''.join(f'<path d="M50 50 L{50+28*__import__("math").cos(a)} {50+28*__import__("math").sin(a)} A28 28 0 0 1 {50+28*__import__("math").cos(a+1.047)} {50+28*__import__("math").sin(a+1.047)} Z" fill="#1a1a1a"/>' for a in (-1.571-0.524, 0.524, 2.618-0.0)) + '<circle cx="50" cy="50" r="8" fill="#ffe14d" stroke="#1a1a1a" stroke-width="3"/><circle cx="50" cy="50" r="4" fill="#1a1a1a"/>'),
    'decay': ('nuclear', '<path d="M50 50 L18 20 M50 50 L86 30 M50 50 L80 84 M50 50 L22 78" stroke="#d01010" stroke-width="6" stroke-linecap="round"/><circle cx="50" cy="50" r="10" fill="#ff3030" ' + SW + '/>' + ''.join(f'<circle cx="{x}" cy="{y}" r="4" fill="#801010"/>' for x, y in [(18, 20), (86, 30), (80, 84), (22, 78)])),
    # machines
    'pump': ('machine', '<rect x="26" y="40" width="26" height="44" rx="3" fill="#2a3a5a" ' + SW + '/><path d="M52 50 H82 V62 H70" fill="none" stroke="#2a3a5a" stroke-width="9" stroke-linecap="round"/><path d="M39 40 V22 Q39 14 50 14 L74 22" stroke="#2a3a5a" stroke-width="6" fill="none" stroke-linecap="round"/><path d="M58 78 L82 78 L74 70 M82 78 L74 86" ' + SW + ' fill="none"/>'),
    'conveyor': ('machine', '<path d="M30 50 Q40 30 50 28 Q60 30 70 50 Z" fill="#e6c77a" ' + SW + '/><rect x="12" y="50" width="76" height="18" rx="9" fill="#5a5048" ' + SW + '/><circle cx="21" cy="59" r="6" fill="#c9ced6"/><circle cx="79" cy="59" r="6" fill="#c9ced6"/><circle cx="50" cy="59" r="6" fill="#c9ced6"/><path d="M40 80 H64 L56 74 M64 80 L56 86" ' + SW + ' fill="none"/>'),
    # tools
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
    'wall': 'Стена', 'wall-strong': 'Неуязвимая стена', 'iron': 'Сталь', 'copper': 'Медь (провод)',
    'nichrome': 'Нихром (нагрев)', 'graphite': 'Графит', 'sieve': 'Сито', 'turbine': 'Турбина',
    'cooler': 'Охладитель', 'control rod': 'Регулир. стержень', 'sand': 'Песок', 'earth': 'Земля',
    'water': 'Вода', 'ice': 'Лёд', 'oil': 'Масло', 'molten iron': 'Жидкое железо', 'corium': 'Кориум',
    'air': 'Воздух', 'steam': 'Пар', 'smoke': 'Дым', 'hydrogen': 'Водород', 'oxygen': 'Кислород',
    'fire': 'Огонь', 'wood': 'Дерево', 'battery+': 'Батарея +', 'battery-': 'Батарея −',
    'uranium': 'Уран', 'decay': 'Частица распада', 'pump': 'Насос', 'conveyor': 'Конвейер',
    'tool-erase': 'Ластик', 'tool-pause': 'Пауза', 'tool-save': 'Сохранить', 'tool-settings': 'Настройки',
    'tool-view': 'Режим просмотра', 'tool-heat': 'Нагреть', 'tool-cool': 'Охладить',
    'tool-probe': 'Термометр', 'tool-current': 'Ток',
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
