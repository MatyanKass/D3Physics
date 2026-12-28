#!/usr/bin/env python3
"""A map of the code: where things are and what is connected to what, so that nobody reads whole files.

  tools/code_map.py find NAME      where NAME is defined (part of a name will do)
  tools/code_map.py show NAME      the text of that function or type only
  tools/code_map.py callers NAME   who uses it, as function and line
  tools/code_map.py calls NAME     what it uses itself, with places
  tools/code_map.py path A B       the shortest way of calls from A to B
  tools/code_map.py file PATH      what is in a file, with lines
  tools/code_map.py files [WORD]   files with size and first comment, and who includes them

Names only, no types: functions of the same name are taken together. Works on the repository it is called in. Runs on Python alone; keeps what it has read in
build/code_map.json and reads only changed files again.
"""
import collections, json, os, re, subprocess, sys

def top():
    """The repository one stands in (also another one, or another worktree), else the one of this file."""
    r = subprocess.run(['git', 'rev-parse', '--show-toplevel'], capture_output=True, text=True).stdout.strip()
    return r or os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


ROOT = top()
CACHE, VERSION = os.path.join(ROOT, 'build', 'code_map.json'), 2
KINDS = ('.cpp', '.h', '.c', '.glsl', '.vert', '.frag', '.comp', '.html', '.mjs', '.js', '.java')
NOT_CALLS = set('if for while switch return sizeof catch alignof decltype static_assert defined constexpr else do new delete throw case'.split())
BLANK = re.compile(r'//[^\n]*|/\*.*?\*/|R"(\w*)\(.*?\)\1"|"(?:\\.|[^"\\\n])*"|(?<![0-9a-fA-F])\'(?:\\.|[^\'\\\n])*\'', re.S)
TYPE = re.compile(r'\b(?:struct|class|union|enum(?:\s+class)?)\s+(?:alignas\([^)]*\)\s*)?([A-Za-z_]\w*)[^;=()]*$')
CALLED = re.compile(r'\b([A-Za-z_]\w*)\s*(?:<[^<>;(){}]*>)?\s*\(')


def function_name(head):
    """The name in front of the outermost first '(' of a head such as `static Vec3 World::pull(int a) const`."""
    head = re.sub(r'\b(?:EX|__attribute__|alignas|layout)\s*\((?:[^()]|\([^()]*\))*\)', ' ', head)
    m = re.search(r'(~?[A-Za-z_]\w*(?:\s*::\s*~?[A-Za-z_]\w*)*|operator\s*\S+?)\s*\(', head)
    if m and m.group(1).split('::')[-1].strip() not in NOT_CALLS and '=' not in head[:m.start()]:
        return re.sub(r'\s', '', m.group(1))
    m = re.search(r'([A-Za-z_]\w*)\s*=\s*(?:async\s*)?(?:\[[^\]]*\]\s*)?(?:\([^()]*(?:\([^()]*\)[^()]*)*\)|\w+)\s*(?:=>|mutable|->[^{]*)?\s*$', head)
    return m.group(1) if m else None


def read(path):
    raw = open(path, encoding='utf-8', errors='replace').read()
    text = BLANK.sub(lambda m: re.sub(r'[^\n]', ' ', m.group(0)), raw)
    text = re.sub(r'^[ \t]*#(?:[^\n\\]|\\.|\\\n)*', lambda m: re.sub(r'[^\n]', ' ', m.group(0)), text, flags=re.M)
    starts = [0] + [m.end() for m in re.finditer('\n', text)]
    import bisect
    line = lambda at: bisect.bisect_right(starts, at)
    items, stack, head = [], [], 0          # stack: (kind, name, item)
    for m in re.finditer(r'[{};]', text):
        c, at = m.group(0), m.start()
        if c == '{':
            h = text[head:at]
            inside = next((s for s in reversed(stack) if s[0] == 'f'), None)
            kind, name, t = 'b', None, TYPE.search(h)
            if re.search(r'\bnamespace\b[^()]*$|\bextern\s+$', h): kind = 'n'
            elif t: kind, name = 't', t.group(1)
            elif function_name(h) and (not inside or re.search(r'(?:\]|=>|\))\s*(?:mutable)?\s*(?:->[^{]*)?$', h) and re.search(r'\w\s*=\s*(?:\[|\(|\w+\s*=>)', h)):
                kind, name = 'f', function_name(h)
            item = None
            if name:
                owner = '::'.join(s[1] for s in stack if s[0] == 't')
                begin = head + len(h) - len(h.lstrip())
                item = len(items)
                items.append([('type ' if kind == 't' else '') + (owner + '::' if owner else '') + name, line(begin), 0, {}])
            stack.append((kind, name, item)); head = at + 1
        elif c == '}':
            if stack:
                _, _, item = stack.pop()
                if item is not None: items[item][2] = line(at)
            head = at + 1
        else: head = at + 1
    for it in items: it[2] = it[2] or len(starts)
    # every call belongs to the smallest function around it
    owner = [None] * (len(starts) + 2)
    for k, it in sorted(enumerate(items), key=lambda e: e[1][1] - e[1][2]):
        for l in range(it[1], it[2] + 1): owner[l] = k
    loose = {}
    for m in CALLED.finditer(text):
        n, l = m.group(1), line(m.start())
        if n in NOT_CALLS: continue
        k = owner[l]
        if k is not None and l == items[k][1] and re.split('::| ', items[k][0])[-1] == n: continue
        (loose if k is None else items[k][3]).setdefault(n, []).append(l)
    note = re.search(r'(?://|/\*+)\s*([^\n]{8,})', raw[:1500])
    return {'items': items, 'loose': loose, 'lines': len(starts), 'note': note.group(1).strip()[:110] if note else '',
            'inc': re.findall(r'#include\s+"([^"]+)"', raw)}


def load():
    try:
        old = json.load(open(CACHE)); old = old['files'] if old.get('version') == VERSION else {}
    except (OSError, ValueError): old = {}
    names = subprocess.run(['git', '-C', ROOT, 'ls-files', '-co', '--exclude-standard'], capture_output=True, text=True).stdout.split('\n')
    new, changed = {}, False
    for n in names:
        if not n.endswith(KINDS) or 'third_party/' in n: continue
        try: s = os.stat(os.path.join(ROOT, n))
        except OSError: continue
        stamp = [s.st_mtime_ns, s.st_size]
        if n in old and old[n]['stamp'] == stamp: new[n] = old[n]
        else: new[n] = dict(read(os.path.join(ROOT, n)), stamp=stamp); changed = True
    if changed or len(new) != len(old):
        os.makedirs(os.path.dirname(CACHE), exist_ok=True)
        tmp = CACHE + str(os.getpid())
        with open(tmp, 'w') as f: json.dump({'version': VERSION, 'files': new}, f)
        os.replace(tmp, CACHE)
    return new


short = lambda name: re.split('::| ', name)[-1]


def look(files, name):
    """Whole names first, else parts of names."""
    everything = [(f, it) for f, d in files.items() for it in d['items']]
    full = [e for e in everything if e[1][0].replace('type ', '') == name or e[1][0].endswith('::' + name) or short(e[1][0]) == name]
    return full or [e for e in everything if name.lower() in e[1][0].lower()]


def out(rows, limit=60):
    for r in rows[:limit]: print(r)
    if len(rows) > limit: print(f'... and {len(rows) - limit} more: give a longer name')
    if not rows: print('nothing found')


def main(a):
    if len(a) < 1 or a[0] not in ('find', 'show', 'callers', 'calls', 'path', 'file', 'files') or (a[0] != 'files' and len(a) < 2): print(__doc__); return 2
    files, what = load(), a[0]
    place = lambda f, it: f'{f}:{it[1]}-{it[2]}  {it[0]}'
    if what == 'find': out([place(*e) for e in look(files, a[1])])
    elif what == 'show':
        hits = look(files, a[1])
        if len(hits) > 6: out([place(*e) for e in hits]); return 0
        for f, it in hits:
            print('== ' + place(f, it))
            text = open(os.path.join(ROOT, f), encoding='utf-8', errors='replace').read().split('\n')
            print('\n'.join(f'{l}\t{text[l - 1]}' for l in range(it[1], min(it[2], it[1] + 400) + 1)))
        if not hits: print('nothing found')
    elif what == 'callers':
        n, rows = short(a[1]), []
        for f, d in files.items():
            rows += [f'{f}:{",".join(map(str, it[3][n][:6]))}  in {it[0]}' for it in d['items'] if n in it[3]]
            if n in d['loose']: rows.append(f'{f}:{",".join(map(str, d["loose"][n][:6]))}  (outside functions)')
        out(sorted(rows, key=lambda r: (r.startswith(('tests/', 'bench/')), r)))
    elif what == 'calls':
        known = collections.defaultdict(list)
        for f, d in files.items():
            for it in d['items']: known[short(it[0])].append(f'{f}:{it[1]}')
        for f, it in look(files, a[1])[:6]:
            print('== ' + place(f, it))
            for n in it[3]:
                if n in known: print(f'  {n}  {", ".join(known[n][:3])}{" ..." if len(known[n]) > 3 else ""}')
    elif what == 'path':
        if len(a) < 3: print(__doc__); return 2
        g, known = collections.defaultdict(set), set()
        for d in files.values():
            for it in d['items']: known.add(short(it[0])); g[short(it[0])].update(it[3])
        a0, b0 = short(a[1]), short(a[2]); came, queue = {a0: None}, collections.deque([a0])
        while queue and b0 not in came:
            x = queue.popleft()
            for y in sorted(g[x]):
                if y in known and y not in came: came[y] = x; queue.append(y)
        if b0 not in came: print('no way found'); return 1
        way = [b0]
        while came[way[-1]] is not None: way.append(came[way[-1]])
        print(' -> '.join(reversed(way)))
    elif what == 'file':
        for f, d in files.items():
            if f == a[1] or f.endswith('/' + a[1]):
                print(f'== {f}: {d["lines"]} lines. {d["note"]}'); out([f'{it[1]}-{it[2]}  {it[0]}' for it in d['items']], 200)
    else:
        by = collections.Counter(os.path.basename(i) for d in files.values() for i in d['inc'])
        out([f'{f}  {d["lines"]} lines, included {by[os.path.basename(f)]}x  {d["note"]}' for f, d in files.items() if len(a) < 2 or a[1].lower() in f.lower()], 150)
    return 0


if __name__ == '__main__': sys.exit(main(sys.argv[1:]))
