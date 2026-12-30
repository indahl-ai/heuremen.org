# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

None
import json, importlib.util, ast, glob, hashlib, io, os, re, sys, tokenize

HERE = os.path.dirname(os.path.abspath(__file__))
WORD = re.compile(r'(?i)(readable|strength|faint|(?<![a-z])snr|signal_to_noise|signif|detected|nois[ey]|outlier|glitch|spurious|usable|unread|(?<![a-z])(?:jumped|clear|gain|good|safe|unsafe|sure|stands|beat_share)(?![a-z]))')
SKIP = re.compile(r'(^|/)(nodrop|nodrop_test|drill_gate|drill_gate_test|chance_gate|rel_fields)\.py$')
MODE = re.compile(r'^(mode|argv|part|which|only|case)$')
NOTOURS = re.compile(r'venv|^(node_modules|site-packages|__pycache__|\.git)$')
LABEL = re.compile(r'#\s*label:\s*\S+')
SIDECAR, PAGES = 'nodrop_scripts.tsv', 'nodrop_pages.txt'
NUMERIC, FLOOR, PROSE = True, True, True
NUMERIC_KINDS = ('column', 'skip')
PROSEBASE = 'nodrop_prose_baseline.txt'
NUMBASE = 'nodrop_numbers.tsv'
FLOORBASE = 'nodrop_floors.tsv'
NOISEMARK = re.compile(r'(?i)floor|thres|scatter|sigma|nois|(^|_)thr(_|\d|$)')
ORDER = (ast.Lt, ast.LtE, ast.Gt, ast.GtE)
TIME = re.compile(r'(?i)^(mjd|jd|date|utc|iso|stamp|epoch|time|day|days|when|gps|t|t0|t1|tt)$|(^|_)(mjd|date|time|day|gps)(_|$)')

QUBITS = True
QUBITBASE = 'nodrop_qubits.tsv'
QFIG = re.compile(r'(?i:readout_?err|(?<![a-z])ro_?err|assignment_?err|prob_?meas|contrast|coheren|visib|(?<![a-z])p(01|10)(?![0-9]))|^T[12]($|_)|(^|_)T[12]$|^(?i:t[12])(e)?_(us|s|med|min)$')
QSET = re.compile(r'(?i)(?<![a-z])(dead|deaf|broken|faulty|bad|exclude[ds]?|excl|omit(ted)?|blacklist(ed)?|skip_?q(ubit)?s?)(?![a-z])')

D = re.compile(r'\b(outliers? (were |are )?(removed|dropped|discarded|clipped|excluded)|(removed|dropped|discarded|clipped|excluded) (as )?(outliers?|spurious|glitch(es)?)|sigma[- ]clip|wrong object)', re.I)
KEEP = re.compile(r'RACK|\bkept\b|both readings|with and without|beside|NOT tossed|nothing (gets )?tossed', re.I)

DROPV = re.compile(r'(?i)\b(drop(s|ped|ping)?\b(?!\s+(back|to|by|off)\b)|left[- ]out|leav(es|ing)? out|exclud(e|es|ed|ing)|remov(e|es|ed|ing)|discard(s|ed|ing)?|toss(es|ed|ing)?|reject(s|ed|ing)?|skip(s|ped|ping)?|clip(s|ped|ping)?|trim(s|med|ming)?|filtered out|thrown (out|away)|not used|not counted|cut (as|away|out)|(is|are|was|were) cut\b(?!\s+to\b))\b')
QUALW = re.compile(r"(?i)\b(noise|noisy|faint(er|est)?|weak(er|est)?|unreadable|unread|unusable|insignificant|not significant|low (signal|significance)|spurious|outliers?|glitch(es)?|too (faint|weak|noisy)|(does ?n[o']t|do not|don't) stand)\b")
NOTBEAT = re.compile(r'(?i)\bnoise,? not (the |a )?(beat|signal|reading)\b')
NEG = re.compile(r'(?i)\b(never|nothing|no|not|none|without|nor)\b[\w\s,]{0,30}$')
COUNTSAID = re.compile(r'(?i)\b\d[\d,]*\s+(of\s+\d[\d,]*\s+)?([\w-]{1,20}\s+){0,2}(left out|dropped|excluded|removed|kept apart|skipped)\b|\bROWS\W*:|\bLEDGER |\bstill on file\b|\b(left out|leaves? out|leaving out|dropped|excluded|removed)\s+\d[\d,]*\b(?!\s*(sigma|%|percent|s\b|ms\b|us\b|sec|deg|x\b|times|days?\b|sd\b|standard))')
ROWS = re.compile(r'^\W*ROWS\W*:\W*(?:([\d,]+) on file = ([\d,]+) used \+ ([\d,]+) kept apart|none \(\S.*\))', re.M)

def ledger(name, on_file, used, apart, say=print, show=True):
    None
    on_file, used = list(on_file), list(used); kept = [i for rows in apart.values() for i in rows]
    twice = {i for i in on_file if on_file.count(i) > 1}
    if twice: raise ValueError('%s: the same row is on file twice: %s' % (name, sorted(map(str, twice))[:5]))
    lost = set(on_file) - set(used) - set(kept); extra = (set(used) | set(kept)) - set(on_file); both = set(used) & set(kept)
    if lost: raise ValueError('%s: %d rows dropped without a word, e.g. %s' % (name, len(lost), sorted(map(str, lost))[:5]))
    if extra or both or len(kept) != len(set(kept)): raise ValueError('%s: a row is counted twice or is not on file: %s' % (name, sorted(map(str, extra | both))[:5]))
    blank = [i for rows in apart.values() for i, v in rows.items() if v is None or str(v).strip() in ('', 'nan')]
    if blank: raise ValueError('%s: %d rows kept apart with no reading beside them, e.g. %s' % (name, len(blank), sorted(map(str, blank))[:5]))
    say('LEDGER %s: %d on file = %d used + %d kept apart%s' % (name, len(on_file), len(used), len(kept), ' (%s)' % ', '.join('%s %d' % (w, len(r)) for w, r in apart.items() if r) if kept else ''))
    if show:
        for why, rows in apart.items():
            for i, v in rows.items(): say('    kept apart, %s: %s reads %s' % (why, i, v))
    return len(on_file), len(used), len(kept)

def words(node):
    None
    out = set()
    for n in ast.walk(node):
        s = n.id if isinstance(n, ast.Name) else n.attr if isinstance(n, ast.Attribute) else n.value if isinstance(n, ast.Constant) and isinstance(n.value, str) and ' ' not in n.value.strip() else None
        if s and WORD.search(s): out.add(s)
    return out

def cuts(src):
    None
    try: tree = ast.parse(src)
    except SyntaxError as e: return [(e.lineno or 1, {'unparsed'}, 'this script does not parse, so nothing in it was checked')]
    L = src.split('\n'); quiet = set(); out = {}
    for n in ast.walk(tree):
        if isinstance(n, ast.Call) and isinstance(n.func, ast.Name) and n.func.id in ('print', 'say', 'ledger'): quiet |= {id(m) for m in ast.walk(n)}
        if isinstance(n, ast.Assert): quiet |= {id(m) for m in ast.walk(n)}
    tests = [n for n in ast.walk(tree) if isinstance(n, ast.Compare)]
    for n in ast.walk(tree):
        if isinstance(n, ast.comprehension): tests += [i for i in n.ifs if not isinstance(i, ast.Compare)]
    for n in tests:
        w = words(n); names = {m.id if isinstance(m, ast.Name) else m.attr for m in ast.walk(n) if isinstance(m, (ast.Name, ast.Attribute))}
        if any(MODE.match(m) for m in names): continue
        if all(re.search('(?i)nois', x) for x in w) and (any(isinstance(m, ast.Call) and getattr(m.func, 'id', '') == 'len' for m in ast.walk(n)) or (isinstance(n, ast.Compare) and isinstance(n.ops[0], (ast.In, ast.NotIn)))): continue
        if not w or id(n) in quiet or LABEL.search(L[n.lineno - 1]) or LABEL.search(L[(n.end_lineno or n.lineno) - 1]): continue
        out.setdefault(n.lineno, set()).update(w)
    return [(k, out[k], L[k - 1].strip()) for k in sorted(out)]

HANDSETS = {'EM', 'LIT', 'NEAR', 'UNTUNED', 'READERS'}

def handsets(tree):
    None
    out = set()
    for a in ast.walk(tree):
        if isinstance(a, ast.Assign) and len(a.targets) == 1 and isinstance(a.targets[0], ast.Name):
            v = a.value
            if isinstance(v, ast.Call) and getattr(v.func, 'id', '') in ('set', 'frozenset') and v.args: v = v.args[0]
            if isinstance(v, (ast.Set, ast.List, ast.Tuple)) and len(v.elts) >= 2 and all(isinstance(e, ast.Constant) and type(e.value) is int for e in v.elts): out.add(a.targets[0].id)
    return out

def qubits(src):
    None
    try: tree = ast.parse(src)
    except SyntaxError: return []
    L = src.split('\n'); quiet = set(); out = {}
    for n in ast.walk(tree):
        if isinstance(n, ast.Assert) or (isinstance(n, ast.Call) and getattr(n.func, 'id', '') in ('print', 'say', 'ledger')): quiet |= {id(m) for m in ast.walk(n)}
    def named(node, pat):
        skip = {id(m.func) for m in ast.walk(node) if isinstance(m, ast.Call)}
        out = set()
        for m in ast.walk(node):
            if id(m) in skip: continue
            s = m.id if isinstance(m, ast.Name) else m.attr if isinstance(m, ast.Attribute) else m.value if isinstance(m, ast.Constant) and isinstance(m.value, str) and ' ' not in m.value and len(m.value) < 30 else None
            if s and pat.search(s): out.add(s)
        return out
    found = []
    hand = handsets(tree)
    skips = {id(m) for n in ast.walk(tree) if isinstance(n, ast.If) and len(n.body) == 1 and isinstance(n.body[0], ast.Continue) for m in ast.walk(n.test)}
    for n in ast.walk(tree):
        if isinstance(n, ast.Compare) and id(n) not in quiet and len(n.ops) == 1 and isinstance(n.ops[0], (ast.In, ast.NotIn)):
            c = n.comparators[0]; name = c.id if isinstance(c, ast.Name) else c.attr if isinstance(c, ast.Attribute) else None
            if (name in HANDSETS or name in hand) and (isinstance(n.ops[0], ast.NotIn) or id(n) in skips): found.append((n, {name}))
        if isinstance(n, ast.Compare) and id(n) not in quiet:
            sides = [n.left] + n.comparators
            if any(constant(x) and x.value == 0 for x in sides): continue
            if isinstance(n.ops[0], (ast.In, ast.NotIn)) and isinstance(n.comparators[0], (ast.Tuple, ast.List, ast.Set)) and n.comparators[0].elts and all(isinstance(e, ast.Constant) for e in n.comparators[0].elts):
                if isinstance(n.ops[0], ast.NotIn) and len(n.comparators[0].elts) >= 2 and all(type(e.value) is int for e in n.comparators[0].elts): found.append((n, {'inline list'}))
                continue
            if isinstance(n.ops[0], (ast.In, ast.NotIn)): w = named(n.comparators[0], QSET) | (named(n.comparators[0], QFIG) if not isinstance(n.left, ast.Constant) else set())
            elif isinstance(n.ops[0], ORDER):
                w = named(n, QFIG); s = named(n, QSET)
                if len({x for x in s}) > 1: w |= s
            else: continue
            found.append((n, w))
        elif isinstance(n, ast.comprehension):
            for i in n.ifs:
                if id(i) in quiet: continue
                for t_ in (i.values if isinstance(i, ast.BoolOp) else [i]):
                    t_ = t_.operand if isinstance(t_, ast.UnaryOp) else t_
                    if isinstance(t_, (ast.Name, ast.Subscript)): found.append((i, named(t_, QSET)))
    for n, w in found:
        if w and not LABEL.search(L[n.lineno - 1]) and not LABEL.search(L[(n.end_lineno or n.lineno) - 1]): out.setdefault(n.lineno, set()).update(w)
    return [(k, out[k], L[k - 1].strip()) for k in sorted(out)]

def kept_for(src, line):
    None
    try: tree = ast.parse(src)
    except SyntaxError: return False
    defs = [n for n in ast.walk(tree) if isinstance(n, (ast.FunctionDef, ast.AsyncFunctionDef))]
    def home(at):
        inside = [d for d in defs if d.lineno <= at <= d.end_lineno]
        return max(inside, key=lambda d: d.lineno).lineno if inside else 0
    return any(isinstance(n, ast.Call) and (getattr(n.func, 'id', '') == 'ledger' or getattr(n.func, 'attr', '') == 'ledger' or (isinstance(n.func, ast.Subscript) and 'ledger' in ast.dump(n.func.slice))) and home(n.lineno) == home(line) for n in ast.walk(tree))

def keeps(src):
    try: return any(isinstance(n, ast.Call) and (getattr(n.func, 'id', '') == 'ledger' or getattr(n.func, 'attr', '') == 'ledger' or (isinstance(n.func, ast.Subscript) and 'ledger' in ast.dump(n.func.slice))) for n in ast.walk(ast.parse(src)))
    except SyntaxError: return False

def scripts(H=HERE):
    None
    found = [(os.path.relpath(f, H), f) for f in sorted(glob.glob(H + '/*.py') + glob.glob(H + '/h2/*.py'))]
    root = os.path.normpath(os.path.join(H, '..', '..', 'experts'))
    for d, ds, fs in os.walk(root):
        ds[:] = sorted(x for x in ds if not NOTOURS.search(x))
        found += [(os.path.relpath(os.path.join(d, f), os.path.dirname(root)), os.path.join(d, f)) for f in sorted(fs) if f.endswith('.py') and os.path.isfile(os.path.join(d, f))]
    return [(n, f) for n, f in found if not SKIP.search(n)]

def literal(x):
    None
    return not any(isinstance(m, ast.Subscript) or (isinstance(m, ast.Name) and not m.id.isupper() and m.id not in ('np', 'math', 'float', 'int', 'abs', 'log10', 'log', 'sqrt')) for m in ast.walk(x))

def names_in(x):
    None
    called = {id(m.func) for m in ast.walk(x) if isinstance(m, ast.Call)}
    return [m.id if isinstance(m, ast.Name) else m.attr for m in ast.walk(x) if isinstance(m, (ast.Name, ast.Attribute)) and id(m) not in called]

def constant(x): return isinstance(x, ast.Constant) and type(x.value) in (int, float)

def called(x): return getattr(x.func, 'attr', getattr(x.func, 'id', '')) if isinstance(x, ast.Call) else ''

def noise_scale(m):
    None
    if any(NOISEMARK.search(n) for n in names_in(m)): return True
    by_k = any(isinstance(x, ast.BinOp) and isinstance(x.op, (ast.Mult, ast.Div)) and (constant(x.left) or constant(x.right)) for x in ast.walk(m))
    return by_k and any(called(x) == 'sqrt' for x in ast.walk(m))

def sigma_cut(measured, mark):
    None
    if called(measured) not in ('abs', 'fabs', 'absolute') or not measured.args: return False
    if isinstance(measured.args[0], ast.BinOp) and isinstance(measured.args[0].op, ast.Sub): return False
    return isinstance(mark, ast.BinOp) and isinstance(mark.op, ast.Mult) and any(constant(x) and 1.5 <= x.value <= 10 for x in (mark.left, mark.right)) and not literal(mark)

def reads(x):
    None
    return any(isinstance(m, ast.Subscript) or (isinstance(m, ast.Name) and m.id not in ('np', 'math', 'float', 'int', 'abs', 'log10', 'log', 'sqrt')) for m in ast.walk(x))

def noise_floor(c):
    None
    if not any(isinstance(o, ORDER) for o in c.ops): return False
    sides = [c.left] + c.comparators
    for mark in sides:
        read = [x for x in sides if x is not mark and reads(x)]
        if not read or any(NOISEMARK.search(n) for x in read for n in names_in(x)): continue
        if noise_scale(mark) or any(sigma_cut(x, mark) for x in read): return True
    return False

def marks(src):
    None
    try: tree = ast.parse(src)
    except SyntaxError: return []
    L = src.split('\n'); quiet, counted, assigned, sliced, tests, loops = set(), set(), {}, set(), [], set()
    names = lambda x: {m.id for m in ast.walk(x) if isinstance(m, ast.Name)}
    compares = lambda x: [m for m in ast.walk(x) if isinstance(m, ast.Compare) and any(isinstance(o, ORDER) for o in m.ops)]
    for n in ast.walk(tree):
        if isinstance(n, ast.Assert): quiet |= {id(m) for m in ast.walk(n)}
        if isinstance(n, ast.Call):
            f = getattr(n.func, 'id', getattr(n.func, 'attr', ''))
            if f in ('print', 'say', 'ledger'): quiet |= {id(m) for m in ast.walk(n)}
            a = n.args[0] if n.args else None
            if isinstance(a, (ast.GeneratorExp, ast.ListComp, ast.SetComp)) and (f in ('len', 'any', 'all') or (f == 'sum' and isinstance(a.elt, ast.Constant))): counted.add(id(a))
            if f == 'filter' and isinstance(a, ast.Lambda): tests += [(c, {x.arg for x in a.args.args}, set()) for c in compares(a.body)]
            if a is not None and (f in ('flatnonzero', 'nonzero', 'argwhere', 'extract', 'compress') or (f == 'where' and len(n.args) == 1)): tests += [(c, set(), set()) for c in compares(a)]
        if isinstance(n, ast.Assign) and len(n.targets) == 1 and isinstance(n.targets[0], ast.Name) and not isinstance(n.value, (ast.ListComp, ast.SetComp, ast.DictComp, ast.GeneratorExp)): assigned.setdefault(n.targets[0].id, []).extend(compares(n.value))
        if isinstance(n, ast.Subscript): sliced |= names(n.slice); tests += [(c, set(), set()) for c in compares(n.slice)]
    for n in ast.walk(tree):
        if isinstance(n, (ast.ListComp, ast.SetComp, ast.DictComp, ast.GeneratorExp)) and id(n) not in counted:
            rows, pos = set(), set()
            for g in n.generators:
                rows |= names(g.target); f = getattr(g.iter, 'func', None); f = getattr(f, 'id', '')
                if f == 'range': pos |= names(g.target)
                if f == 'enumerate' and isinstance(g.target, ast.Tuple): pos |= names(g.target.elts[0])
            tests += [(c, rows, pos) for g in n.generators for cond in g.ifs for c in compares(cond)]
        if isinstance(n, (ast.For, ast.While)):
            rows = names(n.target) if isinstance(n, ast.For) else set()
            for st in ast.walk(n):
                if not isinstance(st, ast.If): continue
                skip = any(isinstance(b, ast.Continue) for b in st.body)
                keep = not st.orelse and any(isinstance(b, ast.Expr) and isinstance(b.value, ast.Call) and getattr(b.value.func, 'attr', '') in ('append', 'extend', 'add') for b in st.body)
                if skip or keep: cs = compares(st.test); loops |= {id(c) for c in cs}; tests += [(c, rows, set()) for c in cs]
    tests += [(c, set(), set()) for k, cs in assigned.items() if k in sliced for c in cs]
    anded, had = set(), {id(t[0]) for t in tests}
    for into in masks(tree):
        for c in compares(into):
            if id(c) not in had: had.add(id(c)); anded.add(id(c)); tests.append((c, set(), set()))
    lens, seen, out, floors, masked = lengths(tree), set(), {}, set(), set()
    for c, rows, pos in tests:
        if id(c) in seen or id(c) in quiet: continue
        seen.add(id(c)); every = {m.id if isinstance(m, ast.Name) else m.attr for m in ast.walk(c) if isinstance(m, (ast.Name, ast.Attribute))}
        if any(MODE.match(m) for m in every) or LABEL.search(L[c.lineno - 1]) or LABEL.search(L[(c.end_lineno or c.lineno) - 1]): continue
        if noise_floor(c) or size_floor(c, lens.get(id(c), ())): floors.add(c.lineno)
        sides = [c.left] + c.comparators; lit = [literal(x) for x in sides]
        if all(lit): continue
        if not any(lit):
            reads = [any(isinstance(m, ast.Subscript) or (isinstance(m, ast.Name) and m.id in rows) for m in ast.walk(x)) for x in sides]
            if all(reads) or not any(reads): continue
            lit = [not r for r in reads]
        read = [x for x, l in zip(sides, lit) if not l]
        if any(isinstance(m, ast.Call) and getattr(m.func, 'id', getattr(m.func, 'attr', '')) == 'abs' and m.args and isinstance(m.args[0], ast.BinOp) and isinstance(m.args[0].op, ast.Sub) and not literal(m.args[0].left) and not literal(m.args[0].right) for x in read for m in ast.walk(x)): continue
        if pos and all(names(x) <= pos for x in read): continue
        if any(isinstance(m, ast.Call) and (getattr(m.func, 'id', getattr(m.func, 'attr', '')) in ('len', 'count') or (getattr(m.func, 'attr', '') == 'sum' and any(isinstance(k, (ast.Compare, ast.BitAnd, ast.BitOr)) for k in ast.walk(m)))) or isinstance(m, ast.Attribute) and m.attr in ('size', 'shape') for x in read for m in ast.walk(x)): kind = 'count'
        else:
            keys = [m.slice.value for x in read for m in ast.walk(x) if isinstance(m, ast.Subscript) and isinstance(m.slice, ast.Constant) and isinstance(m.slice.value, str)]
            named = bool(keys); keys = keys or [m.attr if isinstance(m, ast.Attribute) else m.id for x in read for m in ast.walk(x) if isinstance(m, ast.Attribute) or (isinstance(m, ast.Name) and m.id not in ('np', 'math', 'float', 'int', 'abs'))]
            kind = 'time' if keys and all(TIME.search(k) for k in keys) else 'skip' if id(c) in loops else 'column' if named else 'value'
        if id(c) in anded and kind in ('column', 'value'): masked.add(c.lineno)
        out.setdefault(c.lineno, 'mask' if id(c) in anded and kind in ('column', 'value') else kind)
    for k in masked:
        if out[k] in ('value', 'count', 'time'): out[k] = 'mask'
    for k in floors:
        if out.get(k) not in NUMERIC_KINDS: out[k] = 'floor'
    return [(k, out[k], L[k - 1].strip()) for k in sorted(out)]

def size_floor(c, named=()):
    None
    sides = [c.left] + c.comparators
    for a, o, b in zip(sides, c.ops, sides[1:]):
        size, mark = (a, b) if isinstance(o, (ast.Gt, ast.GtE)) else (b, a) if isinstance(o, (ast.Lt, ast.LtE)) else (None, None)
        if size is None or not literal(mark): continue
        if (isinstance(size, ast.Name) and size.id in named) or size_of(size): return True
    return False

def size_of(v):
    None
    return called(v) in ('abs', 'fabs', 'absolute', 'hypot', 'norm') and bool(v.args) and not (isinstance(v.args[0], ast.BinOp) and isinstance(v.args[0].op, ast.Sub)) and reads(v)

def lengths(tree):
    None
    scopes, out = (ast.FunctionDef, ast.AsyncFunctionDef, ast.Lambda), {}
    def walk(node, around):
        bound = {a.arg: False for a in ast.walk(node.args) if isinstance(a, ast.arg)} if isinstance(node, scopes) else {}
        todo, inner, found = list(ast.iter_child_nodes(node)), [], []
        while todo:
            n = todo.pop()
            if isinstance(n, scopes): inner.append(n); continue
            if isinstance(n, ast.Assign):
                for t in n.targets:
                    for a, b in zip(t.elts, n.value.elts) if isinstance(t, ast.Tuple) and isinstance(n.value, ast.Tuple) else [(t, n.value)]:
                        if isinstance(a, ast.Name): bound[a.id] = bound.get(a.id, False) or size_of(b)
            if isinstance(n, ast.Name) and isinstance(n.ctx, ast.Store): bound.setdefault(n.id, False)
            if isinstance(n, ast.Compare): found.append(n)
            todo.extend(ast.iter_child_nodes(n))
        here = {**around, **bound}
        for c in found: out[id(c)] = {k for k, v in here.items() if v}
        for n in inner: walk(n, here)
    walk(tree, {})
    return out

def masks(tree):
    None
    up = {id(c): p for p in ast.walk(tree) for c in ast.iter_child_nodes(p)}
    joins = lambda x: isinstance(x, ast.BinOp) and isinstance(x.op, (ast.BitAnd, ast.BitOr))
    over = lambda x: called(x) in ('all', 'any') and (any(k.arg == 'axis' for k in x.keywords) or len(x.args) > (0 if isinstance(x.func, ast.Attribute) and getattr(x.func.value, 'id', '') not in ('np', 'numpy') else 1))
    for n in ast.walk(tree):
        if isinstance(n, ast.AugAssign) and isinstance(n.op, ast.BitAnd): yield n.value; continue
        if not (joins(n) or over(n)): continue
        x, p, inner = n, up.get(id(n)), False
        while p is not None and not isinstance(p, ast.stmt):
            if joins(p) or over(p): inner = True; break
            if isinstance(p, ast.Call) and called(p) in ('all', 'any'): inner = True; break
            if isinstance(p, ast.IfExp) and p.test is x: inner = True; break
            if isinstance(p, ast.Call) and x in p.args and called(p) in ('sum', 'mean', 'count_nonzero', 'len', 'nansum', 'nanmean'): inner = True; break
            if isinstance(p, ast.Attribute) and p.attr in ('sum', 'mean'): inner = True; break
            if isinstance(p, ast.BinOp) and isinstance(p.op, ast.MatMult): inner = True; break
            x, p = p, up.get(id(p))
            if not isinstance(x, (ast.UnaryOp, ast.BoolOp, ast.Attribute, ast.Call)): break
        if inner or (isinstance(p, (ast.If, ast.While)) and p.test is x): continue
        yield n

def numbers(H=HERE, kinds=None):
    None
    out = {}
    for name, f in scripts(H):
        raw = open(f, 'rb').read(); src = raw.decode(errors='replace')
        m = [x for x in marks(src) if x[1] in (kinds or NUMERIC_KINDS)]
        if m and not keeps(src): out[name] = (hashlib.sha256(raw).hexdigest(), m)
    return out

def said(src):
    None
    out, run, last = [], [], None
    try:
        for n in ast.walk(ast.parse(src)):
            if isinstance(n, (ast.Module, ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)) and ast.get_docstring(n): out += ast.get_docstring(n).split('\n\n')
    except SyntaxError: pass
    try:
        for t in tokenize.generate_tokens(io.StringIO(src).readline):
            if t.type != tokenize.COMMENT: continue
            if run and t.start[0] != last + 1: out.append('\n'.join(run)); run = []
            run.append(t.string.lstrip('# ')); last = t.start[0]
    except (tokenize.TokenError, SyntaxError): pass
    return out + (['\n'.join(run)] if run else [])

def prose(text):
    None
    out = []
    for block in text.split('\n\n'):
        if KEEP.search(block) or COUNTSAID.search(block): continue
        for line in block.split('\n'):
            if NOTBEAT.search(line) or (QUALW.search(line) and any(not NEG.search(line[:m.start()]) for m in DROPV.finditer(line))): out.append(line.strip())
    return out

def key(name, line): return hashlib.sha256((name + '\t' + line.strip()).encode()).hexdigest()

def prosed(H=HERE):
    None
    out = []
    for f in sorted(glob.glob(H + '/*.md')):
        if not f.endswith('CHECKS.md'): out += [(os.path.basename(f), l) for l in prose(open(f, errors='replace').read()) if not D.search(l)]
    for name, f in scripts(H):
        src = open(f, errors='replace').read()
        if not keeps(src): out += [(name, l) for l in prose('\n\n'.join(said(src)))]
    return out

def paper(H=HERE):
    None
    bad = []
    for f in sorted(glob.glob(H + '/*.md')):
        if f.endswith('CHECKS.md'): continue
        for block in open(f).read().split('\n\n'):
            for line in block.split('\n'):
                if D.search(line) and not KEEP.search(block): bad.append(f'{os.path.basename(f)}: dropped without the kept set beside it: {line.strip()[:120]}')
    if PROSE:
        try: base = set(open(H + '/' + PROSEBASE).read().split())
        except OSError: return bad + [PROSEBASE + ' is missing: the list of lines older than the prose check']
        bad += ['%s: dropped without the kept set beside it: %s' % (n, l[:120]) for n, l in prosed(H) if key(n, l) not in base]
    return bad

def scan(H=HERE):
    out = {}
    for name, f in scripts(H):
        raw = open(f, 'rb').read(); src = raw.decode(errors='replace')
        if not WORD.search(src): continue
        c = cuts(src)
        if c and not keeps(src): out[name] = (hashlib.sha256(raw).hexdigest(), c)
    return out

def pages(H=HERE): return sorted(os.path.basename(f) for f in glob.glob(H + '/*RESULT*.md'))

def rows(H=HERE):
    None
    try: old = set(open(H + '/' + PAGES).read().split('\n'))
    except OSError: return [PAGES + ' is missing: the list of result pages older than the no-drop rule']
    bad = []; n = lambda v: int(v.replace(',', ''))
    for p in pages(H):
        if p in old: continue
        m = list(ROWS.finditer(open(H + '/' + p, errors='replace').read()))
        if not m: bad.append(p + ': a new result page with no ROWS line; say "ROWS: N on file = U used + K kept apart (where they are read)"')
        bad += ['%s: its ROWS line does not add up: %s' % (p, q.group(0)[:90]) for q in m if q.group(1) and n(q.group(1)) != n(q.group(2)) + n(q.group(3))]
    return bad

def listed(H, name):
    None
    return {l.split('\t')[0]: l.split('\t')[1] for l in open(H + '/' + name).read().split('\n')[1:] if l}

def ship(H=HERE):
    None
    f, g, b = (H + '/' + x for x in (SIDECAR, PAGES, PROSEBASE))
    have = open(f).read() if os.path.exists(f) else 'script\tsha256\tcuts\tfirst_line\twords\n'; known = {l.split('\t')[0] for l in have.split('\n')}
    found = {n: (h, len(k), k[0][0], ','.join(sorted(set().union(*(w for _, w, _ in k))))) for n, (h, k) in scan(H).items()}
    new = {n: v for n, v in found.items() if n not in known}
    open(f, 'w').write(have + ''.join('%s\t%s\t%d\t%d\t%s\n' % ((n,) + v) for n, v in new.items()))
    if not os.path.exists(g): open(g, 'w').write('\n'.join(pages(H)) + '\n')
    if PROSE and not os.path.exists(b): open(b, 'w').write(''.join(key(n, l) + '\n' for n, l in prosed(H)))
    flagged = set()
    for on, kinds, base in ((NUMERIC, NUMERIC_KINDS, NUMBASE), (FLOOR, ('floor',), FLOORBASE)):
        if not on or os.path.exists(H + '/' + base): continue
        cut = numbers(H, kinds); flagged |= set(cut)
        open(H + '/' + base, 'w').write('script\tsha256\tcuts\tfirst_line\n' + ''.join('%s\t%s\t%d\t%d\n' % (n, hashlib.sha256(open(p, 'rb').read()).hexdigest(), len(cut[n][1]) if n in cut else 0, cut[n][1][0][0] if n in cut else 0) for n, p in scripts(H)))
    if QUBITS and not os.path.exists(H + '/' + QUBITBASE):
        every = [(n, p, qubits(open(p, errors='replace').read())) for n, p in scripts(H)]; flagged |= {n for n, p, q in every if q and not keeps(open(p, errors='replace').read())}
        open(H + '/' + QUBITBASE, 'w').write('script\tsha256\tcuts\tfirst_line\n' + ''.join('%s\t%s\t%d\t%d\n' % (n, hashlib.sha256(open(p, 'rb').read()).hexdigest(), len(q), q[0][0] if q else 0) for n, p, q in every))
    return sorted(set(new) | flagged)

PARKED_OLDER = {'h2/ah22_chip.py': '174e286c48474d39', 'h2/ah22_chip_v2.py': 'b158fe7ea68c22f5', 'ah71_dip.py': 'e0028efa2e70c134', 'ah71_late.py': '2a01197c36923272'}
def parked(H=HERE):
    None
    out = []
    for name, p in scripts(H):
        s = open(p, errors='replace').read()
        if 'qubit_fifth_run' not in s or PARKED_OLDER.get(name) == hashlib.sha256(open(p, 'rb').read()).hexdigest()[:16]: continue
        if re.search(r'\|X\b', s) and not re.search(r'fixed_state|\bheld\b', s):
            out.append('%s reads fifth-run X arms with no roles: parked qubits read as clocks; use fixed_state.clocks(z) and print the parked reading beside as the null (parked_null.py)' % name)
        elif re.search(r'fixed_state\.clocks', s) and 'parked' not in s:
            out.append('%s takes the clocks and prints nothing of the parked set: the parked qubits are the null, read them in a column beside (parked_null.py)' % name)
    return out

def listed_parked(H=HERE, catalog=None, fire=None):
    None
    catalog = catalog or os.path.join(H, '../../checks/layout_catalog.json'); fire = fire or os.path.join(H, '../../parallax/out/qubit_fifth_run/data/fire/')
    if not (os.path.exists(catalog) and os.path.isdir(fire)): return []
    import numpy as np
    sp = importlib.util.spec_from_file_location('fixed_state', os.path.join(H, 'fixed_state.py')); fs = importlib.util.module_from_spec(sp); sp.loader.exec_module(fs)
    sp = importlib.util.spec_from_file_location('shut_runs', os.path.join(H, 'shut_runs.py')); shut = importlib.util.module_from_spec(sp); sp.loader.exec_module(shut)
    out, left = [], set()
    for e in json.load(open(catalog)):
        on = None; n = 0
        for chip in e['chips']:
            for run in e['runs']:
                p = os.path.join(fire, chip, 'run%d_results.npz' % run)
                if shut.why(p): left.add('%s %d' % (chip, run)); continue
                m = fs.clocks(np.load(p))[0] if os.path.exists(p) else None
                if m is None: continue
                bad = {q for q in e.get('clocks') or [] if not m[q]}; on = bad if on is None else on & bad; n += 1
        if on: out.append('layout_catalog entry %s lists as clocks qubits that read the same mark on both hands on every one of its %d fires: %s ; move them to its "parked" list' % (e['name'], n, ' '.join(map(str, sorted(on)))))
    if left: print('parked check, a note and not a refusal: these runs are shut and were not opened: ' + ', '.join(sorted(left)))
    return out

def hands(H=HERE):
    None
    p = os.path.join(H, 'fixed_state.py')
    if not os.path.exists(p): return []
    import numpy as np
    sp = importlib.util.spec_from_file_location('fixed_state', p); fs = importlib.util.module_from_spec(sp); sp.loader.exec_module(fs)
    class Z(dict): files = property(lambda s: list(s))
    g = np.random.default_rng(1); shot = lambda p1: np.where(g.random((40000, 1)) < p1, 1.0, -1.0) + 0j
    z = Z({'F0__L1': shot(.20), 'F1__L1': shot(.75), 'T0|X__L1': shot(.90), 'T0|Y__L1': shot(.50)})
    return [] if fs.clocks(z)[0][0] else ['fixed_state calls a badly read clock parked (one mark on X, another on Y): parked needs the same mark on both hands']

def older(listfile):
    with open(os.path.join(HERE, listfile)) as f: return dict(l.split('\t') for l in f.read().split('\n') if l and not l.startswith('#'))

def new_scripts(H, listfile):
    old = older(listfile)
    for name, p in scripts(H):
        if name in ('nodrop.py', 'nodrop_test.py', 'per_unit.py', 'per_unit_test.py'): continue
        b = open(p, 'rb').read()
        if old.get(name) != hashlib.sha256(b).hexdigest()[:16]: yield name, b.decode('utf-8', 'replace')

def sends(s):
    return bool(re.search(r'create_quantum_task|AwsDevice', s) and re.search(r'create_quantum_task|(?<!subprocess)\.run\(', s))

def unsaved_frames(H=HERE):
    None
    return ['%s sends tasks and saves no drive frames: call frames.save(device, folder, tag) from ~/repo/lib just before the send' % n
            for n, s in new_scripts(H, 'nodrop_senders_old.tsv') if sends(s) and 'frames.save(' not in s]

def lone_lines(src):
    None
    if 'per_unit.beside(' in src or not re.search(r'fixed_state|np\.angle\(|(?i:coheren|kept signal|squared (kept|signal))', src): return []
    hits = []
    for i, line in enumerate(src.split('\n'), 1):
        code = line.split('#')[0]
        for m in re.finditer(r'(?:\b(?:np|numpy|statistics)\.(?:nan)?(?:mean|median|average)|(?<![\w.])(?:nan)?(?:mean|median))\((?!\))|\.mean\((?!\s*(?:axis\s*=\s*)?0\s*\))', code):
            if not code[m.end():].lstrip().startswith(('axis=0)', '0)')): hits.append(i); break
    return hits

def lone_means(H=HERE):
    None
    out = []
    for n, s in new_scripts(H, 'nodrop_averagers_old.tsv'):
        L = lone_lines(s)
        if L: out.append('%s averages across qubits with nothing beside it (line %s): call per_unit.beside(values, contrast, name) for the count each way and the read-weighted value' % (n, ', '.join(map(str, L[:4]))))
    return out

def gate(H=HERE):
    try: old = listed(H, SIDECAR)
    except OSError: return [SIDECAR + ' is missing: the list of scripts older than the no-drop rule']
    ASK = 'and no ledger; call nodrop.ledger() so every row on file is used or kept with its reading, or end the line with "# label: <where it is counted>"'
    bad, told = parked(H) + listed_parked(H) + hands(H) + unsaved_frames(H) + lone_means(H), set()
    for n, (h, c) in scan(H).items():
        if old.get(n) == h: continue
        for k, w, t in c[:3]:
            told.add((n, k)); bad.append('%s:%d: does not parse, so nothing in it was checked' % (n, k) if w == {'unparsed'} else '%s:%d: rows tested on %s %s: %s' % (n, k, ', '.join(sorted(w)), ASK, t[:90]))
    on = [(kinds, base, what) for flag, kinds, base, what in ((NUMERIC, NUMERIC_KINDS, NUMBASE, 'number'), (FLOOR, ('floor',), FLOORBASE, 'noise floor')) if flag]
    found = numbers(H, tuple(k for kinds, _, _ in on for k in kinds)) if on else {}
    for kinds, base, what in on:
        try: older = listed(H, base)
        except OSError: bad.append(base + ' is missing: the list of scripts older than the %s check' % what); continue
        bad += ['%s:%d: rows filtered on a %s %s: %s' % (n, k, what, ASK, t[:90]) for n, (h, m) in found.items() if older.get(n) != h for k, _, t in [x for x in m if x[1] in kinds and (n, x[0]) not in told][:3]]
    if QUBITS:
        try: older = listed(H, QUBITBASE)
        except OSError: older = None; bad.append(QUBITBASE + ' is missing: the list of scripts older than the qubit check')
        for n, f in (scripts(H) if older is not None else []):
            raw = open(f, 'rb').read(); src = raw.decode(errors='replace')
            if older.get(n) == hashlib.sha256(raw).hexdigest(): continue
            bad += ['%s:%d: qubits set aside on %s %s: %s' % (n, k, ', '.join(sorted(w)), ASK, t[:90]) for k, w, t in [x for x in qubits(src) if (n, x[0]) not in told and not kept_for(src, x[0])][:3]]
    return bad + rows(H) + paper(H)

if __name__ == '__main__':
    if '--count' in sys.argv:
        num = listed(HERE, NUMBASE) if os.path.exists(HERE + '/' + NUMBASE) else {}
        paths = dict(scripts()); every = [(n, x) for n, f in paths.items() for x in marks(open(f, errors='replace').read())]; N = numbers()
        for kind in ('skip', 'column', 'floor', 'value', 'mask', 'count', 'time'):
            all_ = [(n, x) for n, x in every if x[1] == kind]; bare = [(n, x) for n, x in all_ if not keeps(open(paths[n], errors='replace').read())]
            print('NUMERIC %-6s %4d filter lines in %3d scripts; with no ledger %4d lines in %3d scripts' % (kind, len(all_), len({n for n, _ in all_}), len(bare), len({n for n, _ in bare})))
        print('NUMERIC %d scripts filter on a number with no ledger: %d unchanged since the switch, %d new or edited since' % (len(N), sum(num.get(n) == h for n, (h, m) in N.items()), sum(num.get(n) != h for n, (h, m) in N.items())))
        F = numbers(HERE, ('floor',)); flo = listed(HERE, FLOORBASE) if os.path.exists(HERE + '/' + FLOORBASE) else {}
        print('FLOOR   %d scripts set a size against the noise with no ledger: %d unchanged since the switch, %d new or edited since' % (len(F), sum(flo.get(n) == h for n, (h, m) in F.items()), sum(flo.get(n) != h for n, (h, m) in F.items())))
        P = prosed(); print('PROSE %d lines in %d pages; %d lines in %d scripts (docstrings and comments)' % (sum(n.endswith('.md') for n, _ in P), len({n for n, _ in P if n.endswith('.md')}), sum(n.endswith('.py') for n, _ in P), len({n for n, _ in P if n.endswith('.py')})))
        for n, x in every:
            if x[1] == 'mask' and not keeps(open(paths[n], errors='replace').read()): print('  MASK %s:%d %s' % (n, x[0], x[2][:130]))
        if '-v' in sys.argv:
            for n, x in every:
                if x[1] in NUMERIC_KINDS: print('  N %s %s:%d %s' % (x[1], n, x[0], x[2][:130]))
            for n, l in P: print('  P %s: %s' % (n, l[:150]))
        sys.exit(0)
    if '--ship' in sys.argv: print('added to the list of older scripts:', ' '.join(ship()) or 'nothing')
    S = scan()
    for n, (h, c) in S.items(): print('%s: %d lines, first %d: %s' % (n, len(c), c[0][0], c[0][2][:110]))
    print('%d scripts test rows on a quality word and keep no ledger' % len(S))
