# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

None
import contextlib, csv, datetime, hashlib, math, os, sys
try: import fcntl
except ImportError: fcntl = None; import msvcrt
H = os.path.dirname(os.path.abspath(__file__)); REG = os.environ.get('COVERAGE_TSV') or H + '/COVERAGE.tsv'
COLS = ['reader', 'sha', 'claimed', 'range', 'n', 'coverage', 'wilson_lo', 'wilson_hi', 'cell', 'verdict', 'seed', 'output', 'when', 'rule', 'data']
RULE = 'tol01'; TOL = {'tol01': 0.01}
def sha(files):
    h = hashlib.sha256()
    for f in files: h.update(hashlib.sha256(open(f if os.path.isabs(f) else H + '/' + f, 'rb').read()).digest())
    return h.hexdigest()[:16]
def wilson(k, n):
    z = 1.96; p = k / n; c = (p + z * z / 2 / n) / (1 + z * z / n); w = z * (p * (1 - p) / n + z * z / 4 / n / n) ** 0.5 / (1 + z * z / n); return max(0.0, c - w), min(1.0, c + w)
def verdict(k, n, claimed, cell='whole', rule=''):
    None
    lo, hi = wilson(k, n); need = claimed - TOL.get(rule, 0.0) if cell == 'whole' else claimed - 0.05
    return 'FAIL' if hi < need else 'PASS' if lo >= claimed - 0.05 - 1e-12 else 'CANNOT_TELL'
def unformable(lo, hi):
    None
    if math.isnan(lo) or math.isnan(hi): return 'not a number'
    if math.isinf(lo) or math.isinf(hi): return 'infinite'
    return '' if hi > lo else 'zero width' if hi == lo else 'ends reversed'
def bad_widths(widths):
    None
    flat = widths.ravel().tolist() if hasattr(widths, 'ravel') else list(widths) if hasattr(widths, '__iter__') else [widths]
    w = [float(x) for x in flat]
    if not w: return 'no width handed over'
    for name, test in (('not a number', math.isnan), ('infinite', math.isinf), ('zero width', lambda x: x == 0), ('negative width', lambda x: x < 0)):
        n = sum(1 for x in w if test(x))
        if n: return '%s in %d of %d' % (name, n, len(w))
    return ''
def judged(r):
    None
    if r.get('verdict') == 'NOT_FORMABLE': return 'FAIL'
    n = int(float(r['n'])); return verdict(round(float(r['coverage']) * n), n, float(r['claimed']), r['cell'], r.get('rule') or '')
def thin(mine):
    None
    at = lambda r: (r['range'], r['seed'], r['claimed'], r['cell']); top = {}
    for r in mine: top[at(r)] = max(top.get(at(r), 0), int(float(r['n'])))
    return {at(r) for r in mine if int(float(r['n'])) == top[at(r)] and judged(r) == 'CANNOT_TELL'}
def rows():
    return list(csv.DictReader(open(REG), delimiter='\t')) if os.path.exists(REG) else []
def same(r):
    None
    cols = ('reader', 'sha', 'range', 'n', 'cell', 'seed') if r['cell'].startswith('plan') else ('reader', 'sha', 'claimed', 'range', 'n', 'coverage', 'cell', 'seed')
    return tuple(str(r[c]) for c in cols) + (dataset(r),)
def dataset(r): return r.get('data') or ''
@contextlib.contextmanager
def locked():
    None
    with open(REG + '.lock', 'a+') as f:
        if fcntl: fcntl.flock(f, fcntl.LOCK_EX)
        else:
            f.seek(0); held = False
            while not held:
                try: msvcrt.locking(f.fileno(), msvcrt.LK_LOCK, 1); held = True
                except OSError: pass
        try: yield
        finally:
            if not fcntl: f.seek(0); msvcrt.locking(f.fileno(), msvcrt.LK_UNLCK, 1)
def mixes(have, r):
    None
    kinds = {bool(dataset(o)) for o in have if (o['reader'], o['sha']) == (r['reader'], r['sha'])}
    if not kinds or bool(dataset(r)) in kinds: return ''
    return 'refused: %s at code %s already holds %s rows; record this variant under its own reader name' % (r['reader'], r['sha'], 'named (data=)' if True in kinds else 'unnamed')
def append(*new_rows, mixing_ok=False):
    None
    with locked():
        header()
        was = rows(); have = {same(o) for o in was}; add = []
        for r in new_rows:
            if same(r) not in have:
                why = '' if mixing_ok else mixes(was + add, r)
                if why: raise ValueError(why)
                have.add(same(r)); add.append(r)
        if add:
            new = not os.path.exists(REG)
            with open(REG, 'a', newline='') as f:
                w = csv.DictWriter(f, COLS, delimiter='\t')
                if new: w.writeheader()
                w.writerows(add)
            with open(REG + '.count', 'w') as c: c.write(str(len(was) + len(add)))
    return add
def header():
    None
    if not os.path.exists(REG): return
    with open(REG, newline='') as f: text = f.read()
    head, nl, rest = text.partition('\n'); names = head.rstrip('\r').split('\t')
    new = [c for c in ('rule', 'data') if c not in names]
    if head and new:
        with open(REG + '.tmp', 'w', newline='') as f: f.write(head.rstrip('\r') + ''.join('\t' + c for c in new) + head[len(head.rstrip('\r')):] + nl + rest)
        os.replace(REG + '.tmp', REG)
def merge(path, machine='gpuhost'):
    None
    come = list(csv.DictReader(open(path, newline=''), delimiter='\t'))
    for r in come:
        if not r['output'].startswith(machine + ':'): r['output'] = machine + ': ' + r['output']
    at = lambda r: (r['reader'], r['sha'], r['range'], str(r['seed']), r['cell'], dataset(r))
    old = {at(r): r['coverage'] for r in rows()}; add = append(*come, mixing_ok=True)
    now_has = rows(); came = {(r['reader'], r['sha']) for r in add}
    for name, s in sorted(k for k in came if len({bool(dataset(o)) for o in now_has if (o['reader'], o['sha']) == k}) == 2):
        print('MIXED %s at code %s: named and unnamed rows under one code, so a read with no data= is judged on both' % (name, s))
    differ = [r for r in add if at(r) in old and old[at(r)] != r['coverage']]
    print('merged %s: %d rows read, %d added, %d already in%s' % (path, len(come), len(add), len(come) - len(add),
          '' if not differ else ', %d DIFFER from a row already in: %s' % (len(differ), '; '.join('%s %s seed %s' % (r['reader'], r['range'], r['seed']) for r in differ[:5]))))
    return add, differ
def now(): return datetime.datetime.now().strftime('%d %b %H:%M')
def plan(reader, files, cells, output='', domain=None, data=''):
    None
    s = sha(files); base = dict(reader=reader, sha=s, claimed='', coverage='', wilson_lo='', wilson_hi='', verdict='PLAN', output=output, when=now(), data=data)
    for k, (lo, hi) in (domain or {}).items(): append(dict(base, range='%s %g %g' % (k, lo, hi), n='', cell='plan-domain', seed=''))
    if isinstance(cells, int):
        append(dict(base, range='planned cells', n=cells, cell='plan-count', seed=''))
    else:
        append(*[dict(base, range=rng, n='', cell='plan', seed=seed) for rng, seed in cells])
def void(r, why):
    None
    append(dict({c: '' if r.get(c) is None else r[c] for c in COLS}, cell='plan-void', verdict='NOT_FORMABLE', output=why, when=now(), rule=''))
def record(reader, files, claimed, rng, k, n, seed, output, cell='whole', widths=None, data=''):
    None
    why = '' if widths is None else bad_widths(widths)
    lo, hi = wilson(k, n)
    r = dict(reader=reader, sha=sha(files), claimed='%.2f' % claimed, range=rng, n=n, coverage='%.3f' % (k / n), wilson_lo='%.3f' % lo, wilson_hi='%.3f' % hi,
             cell=cell, verdict='NOT_FORMABLE' if why else verdict(k, n, claimed, cell, RULE), seed=seed, output=output, when=now(), rule=RULE, data=data)

    append(r)
    if why: void(r, why)
    return 'FAIL' if why else r['verdict']
def whole():
    None
    try: n = int(open(REG + '.count').read())
    except (OSError, ValueError): return True
    have = len(rows())
    if have < n: print('COVERAGE.tsv holds %d rows, %d were written: rows were lost, nothing is proven until they are back' % (have, n), file=sys.stderr)
    return have >= n
def inside(every, have):
    None
    dom = {}
    for r in every:
        if r['cell'] == 'plan-domain':
            k, lo, hi = r['range'].split(); a, b = dom.get(k, (float('inf'), float('-inf'))); dom[k] = (min(a, float(lo)), max(b, float(hi)))
    for k, v in have.items():
        if k not in dom: return False, 'no planted range declared for %s' % k
        lo, hi = dom[k]; vals = list(v) if hasattr(v, '__iter__') else [v]
        if not all(lo <= x <= hi for x in vals): return False, '%s outside the planted range %g to %g' % (k, lo, hi)
    return True, ''
def mine_at(reader, files):
    None
    now_sha = sha(files); return [r for r in rows() if r['reader'] == reader and r['sha'] == now_sha]
def one_heap(every, have):
    None
    ok, why = judge_heap(every)
    if ok and have:
        fits, not_why = inside(every, have)
        if not fits: return False, not_why
    return ok, why
def standing(reader, files, interval=None, data=None, **have):
    None
    if interval is not None and unformable(*interval): return False, 'interval not formable: ' + unformable(*interval)
    if not whole(): return False, 'registry rows were lost'
    every = mine_at(reader, files); sets = [data] if data is not None else sorted({dataset(r) for r in every}) or ['']
    for d in sets:
        ok, why = one_heap([r for r in every if dataset(r) == d], have)
        if not ok: return False, why if len(sets) == 1 else 'data set %s: %s' % (d or '(none named)', why)
    return True, why if len(sets) == 1 else 'all %d data sets pass' % len(sets)
def pooled(reader, files, **have):
    None
    if not whole(): return False, 'registry rows were lost'
    return one_heap(mine_at(reader, files), have)
def judge(every):
    None
    sets = sorted({dataset(r) for r in every})
    if len(sets) < 2: return judge_heap(every)
    for d in sets:
        ok, why = judge_heap([r for r in every if dataset(r) == d])
        if not ok: return False, 'data set %s: %s' % (d or '(none named)', why)
    return True, 'all %d data sets pass' % len(sets)
def judge_heap(every):
    None
    mine = [r for r in every if not r['cell'].startswith('plan')]; have = {(r['range'], r['seed']) for r in mine}
    marks = {(r['range'], r['seed']): r['output'] for r in every if r['cell'] == 'plan-void'}
    if marks: return False, '%d cells interval not formable: %s' % (len(marks), sorted(set(marks.values()))[0])
    keys = {(r['range'], r['seed']) for r in every if r['cell'] == 'plan'}; counts = [int(r['n']) for r in every if r['cell'] == 'plan-count']
    if not keys and not counts: return False, 'no plan declared'
    need = max([len(keys)] + counts)
    if keys - have or len(have) < need: return False, 'run incomplete: %d of %d planned cells in' % (min(len(have & keys) if keys else len(have), need), need)
    bad = sum(judged(r) == 'FAIL' for r in mine)
    if bad: return False, '%d cells FAIL' % bad
    short = thin(mine)
    if short: return False, '%d cells CANNOT_TELL, too few plants' % len(short)
    if len({r['seed'] for r in mine if r['cell'] == 'whole'}) < 2: return False, 'fewer than two plant seeds'
    return True, 'all %d cells pass' % len(have)
def proven(reader, files, **have): return standing(reader, files, **have)[0]
def age_hours(when, at=None):
    None
    at = at or datetime.datetime.now()
    try: t = datetime.datetime.strptime('%d %s' % (at.year, when), '%Y %d %b %H:%M')
    except (ValueError, TypeError): return None
    if t > at + datetime.timedelta(days=1): t = t.replace(year=at.year - 1)
    return (at - t).total_seconds() / 3600
STALE_HOURS = float(os.environ.get('COVERAGE_STALE_H', 2))
def stopped(every, at=None, hours=None):
    None
    hours = STALE_HOURS if hours is None else hours
    data = {(r['range'], r['seed']) for r in every if not r['cell'].startswith('plan')}
    keys = {(r['range'], r['seed']) for r in every if r['cell'] == 'plan'}; counts = [int(r['n']) for r in every if r['cell'] == 'plan-count']
    need = max([len(keys)] + counts + [0]); left = len(keys - data) if keys else max(0, need - len(data))
    ran = [r for r in every if r['cell'] != 'plan-void']
    ages = [a for a in (age_hours(r['when'], at) for r in ran) if a is not None]
    if not left or not ages or min(ages) < hours: return ''
    return 'stopped run: %d of %d planned cells never scored, last row %s' % (left, need, max(ran, key=lambda r: -(age_hours(r['when'], at) or 1e9))['when'])
def bracket(reader, files, lo, hi, fmt='[%.3g, %.3g]', **have):
    None
    no = unformable(lo, hi)
    if no: return fmt % (lo, hi) + ' interval not formable: ' + no
    ok, why = standing(reader, files, **have)
    return fmt % (lo, hi) if ok else fmt % (lo, hi) + ' not proven' + (': ' + why if why.startswith('run incomplete') or 'planted range' in why or 'not formable' in why else '')
if __name__ == '__main__':
    if sys.argv[1:2] == ['merge']: merge(*sys.argv[2:4]); sys.exit()
    seen = {}
    for r in rows(): seen.setdefault((r['reader'], r['sha']), []).append(r)
    heaps = [(name, s, d, [r for r in v if dataset(r) == d], v) for (name, s), v in seen.items() for d in sorted({dataset(r) for r in v})]
    for name, s, d, v, every in heaps:
        data = [r for r in v if not r['cell'].startswith('plan')]; bad = [r for r in data if judged(r) == 'FAIL']
        if d and d == min(dataset(r) for r in every if dataset(r)):
            print('%-28s %s | old reading, every data set in one heap: %s' % (name, s, judge_heap(every)[1]))
        if d: name = '%s [data %s]' % (name, d[:16])
        halt = stopped(v); marks = len({(r['range'], r['seed']) for r in v if r['cell'] == 'plan-void'})
        over = [r['coverage'] for r in data if r['cell'] == 'whole']; full = over and not marks and all(float(c) == 1.0 for c in over)
        print('%-28s %s | %d cells, %d seeds, %d FAIL, %d CANNOT_TELL%s | lowest coverage %s | %s%s%s%s' % (name, s, len(data), len({r['seed'] for r in data}), len(bad), len(thin(data)),
              ', NOT FORMABLE: %d' % marks if marks else '', min((r['coverage'] for r in data), default='-'), judge(v)[1], ' | first fail: ' + bad[0]['range'] if bad else '',
              ' | ' + halt if halt else '', ' | every whole cell at 1.000: check the interval is finite' if full else ''))
