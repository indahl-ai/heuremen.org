# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

None
import functools, os, sys, warnings; warnings.filterwarnings('ignore')
os.environ.setdefault('OMP_NUM_THREADS', '1')
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from scipy.stats import rankdata
H = os.path.dirname(os.path.abspath(__file__)); mode = sys.argv[1] if __name__ == '__main__' and len(sys.argv) > 1 else ''; CORES = int(sys.argv[2]) if __name__ == '__main__' and len(sys.argv) > 2 else 4
def lib(f): a = sys.argv; sys.argv = ['x', 'none', '']; N = {'__file__': H + '/' + f, '__name__': 'x'}; exec(compile(open(H + '/' + f).read(), f, 'exec'), N); sys.argv = a; return N
@functools.lru_cache(None)
def BA(): return lib('grs1915_balance.py')
@functools.lru_cache(None)
def EV(): return lib('grs1915_every.py')
ledger = lib('nodrop.py')['ledger']; aloud = print if __name__ == '__main__' else (lambda *a: None)
def votes(x, day): x, day = np.asarray(x, float), np.asarray(day); return np.array([np.nanmedian(x[day == d]) for d in sorted(set(day))])
def ranked(x):
    None
    return rankdata(np.asarray(x, float))
rk = lambda a, b: float(np.corrcoef(ranked(a), ranked(b))[0, 1])
def price(a, b, g, n=20000):
    z = lambda x: (lambda r: r - r.mean())(ranked(x)); ra, rb = z(a), z(b); s = np.sqrt((ra @ ra) * (rb @ rb)); r = ra @ rb / s; return r, sum(int((abs(ra[np.argsort(g.random((2000, len(ra))), 1)] @ rb) / s >= abs(r) - 1e-9).sum()) for _ in range(n // 2000)) / n, len(ra)
sl = lambda y, x: np.polyfit(x, np.log(y), 1)[0]
@functools.lru_cache(None)
def swings():
    O = []
    for s in BA()['dips']():
        v, b, n = s['v'], s['b'], s['n']; x = np.cumsum(v[b:]) / 1000.; m = n - b; q = slice(30, m - 60) if m >= 150 else slice(0, m - 10); O.append(dict(day=s['day'], obs=s['obs'], new=s['new'], n=n, low=s['low'], start=np.median(v[8:30]), rel=np.median(v[-25:-10]), pace=sl(v[b:][q], x[q]), jump=s['jump'], light=np.median(s['L'][0])))
    return O
LEAST = 60
@functools.lru_cache(None)
def stretches():
    None
    O, used, apart, N = [], [], {}, EV()['named'](EV()['every']())
    for i, q, s in N:
        if not s['bright'] and s['beat'] and s['end'] and s['start'] and s['length'] >= LEAST and s['pitch'] > 1.55: used.append(i); O.append((q['day'], float(s['length']), float(s['pitch']), bool(s['deep'] and s['length'] >= 100), bool(s['deep']), q['fold'] == 'all/'))
        else: apart.setdefault("on the tracker's lowest rung" if s['pitch'] <= 1.55 and EV()['why'](s) == 'standing' else EV()['why'](s), {})[i] = EV()['reads'](s)
    ledger('GRS 1915+105 refill, the first door', [i for i, _, _ in N], used, apart, say=aloud, show=False)
    return np.array(O, float)
def parts(y, day):
    None
    U = [y[day == d] for d in sorted(set(day))]; two = [u for u in U if len(u) > 1]; k = sum(len(u) - 1 for u in two); inn = sum(((u - u.mean()) ** 2).sum() for u in two) / k; m = np.array([u.mean() for u in U]); nb = np.mean([1 / len(u) for u in U]); return np.sqrt(inn), np.sqrt(max(m.var(ddof=1) - inn * nb, 0)), len(two)
if mode == 'days':
    g = np.random.default_rng(1); S = swings(); d = np.array([s['day'] for s in S]); U = sorted(set(d)); from_ = {}
    with open(H + '/grs1915_release_days.tsv', 'w') as f:
        f.write('# GRS 1915+105, one row a day: the deep dips of 200 s or more that swung and fired, both ends seen, by grs1915_refill.py days. Beats a second (our second); times_lowest and over_start are the hole\'s own ratios; middle of the day\'s dips\nday\tdips\tstart\tlowest\trelease\ttimes_lowest\tover_start\tlength_s\tmiddle_light\n')
        for u in U: V = [s for s in S if s['day'] == u]; m = lambda k: np.median([k(s) for s in V]); f.write('%d\t%d\t%.2f\t%.2f\t%.2f\t%.2f\t%.2f\t%.0f\t%.0f\n' % (u, len(V), m(lambda s: s['start']), m(lambda s: s['low']), m(lambda s: s['rel']), m(lambda s: s['rel'] / s['low']), m(lambda s: s['rel'] / s['start']), m(lambda s: s['n']), m(lambda s: s['light'])))
    looked = 0; print('THE RELEASE DAY BY DAY: %d dips, %d days, in grs1915_release_days.tsv\n\nHOW MUCH MOVES INSIDE A DAY, and from day to day once that is out' % (len(S), len(U))); K = (('release beat', lambda s: s['rel']), ('start beat', lambda s: s['start']), ('lowest beat', lambda s: s['low']), ('release over lowest', lambda s: s['rel'] / s['low']), ('release over start', lambda s: s['rel'] / s['start']))
    for nm, f in K: a, b, n = parts(np.log([f(s) for s in S]), d); looked += 1; print('   %-22s middle %.2f | inside a day x%.2f (%d days with two or more) | from day to day x%.2f' % (nm, np.median(votes([f(s) for s in S], d)), np.exp(a), n, np.exp(b)))
    print('\nHOW LONG THE HOLE KEEPS IT: two days so far apart differ, on the middle pair, by (times)'); B = [(0, 2), (2, 7), (7, 30), (30, 100), (100, 400), (400, 6000)]; day = np.array(U, float); D = abs(day[:, None] - day[None]); iu = np.triu_indices(len(U), 1)
    for nm, f in K:
        y = np.log(votes([f(s) for s in S], d)); E = abs(y[:, None] - y[None])[iu]; T = D[iu]; far = np.median(E[T >= 400]); near = E[(T < 7)]; N = np.array([np.median(abs(z[:, None] - z[None])[iu][T < 7]) for z in (g.permutation(y) for _ in range(2000))]); looked += len(B); print('   %-22s %s | as close within a week by chance %.4f' % (nm, ', '.join('%d to %d days x%.2f (%d)' % (lo, hi, np.exp(np.median(E[(T >= lo) & (T < hi)])), ((T >= lo) & (T < hi)).sum()) for lo, hi in B), np.mean(N <= np.median(near))))
    print('\nthings looked at: %d' % looked)
def inside(y, X, day):
    None
    y, X, day = np.asarray(y, float), np.asarray(X, float), np.asarray(day); k = np.array([(day == d).sum() for d in day]); o = k > 1; y, X, day, k = y[o].copy(), X[o].copy(), day[o], k[o]
    for d in set(day): m = day == d; y[m] -= y[m].mean(); X[m] -= X[m].mean(0)
    w = np.sqrt(1 / (k - 1.)); return np.linalg.lstsq(X * w[:, None], y * w, rcond=None)[0], len(set(day)), len(y), (y, X, day, w)
def shuffledin(y, X, j, day, g, n=4000):
    None
    b, nd, ny, (yy, XX, dd, w) = inside(y, X, day); c = 0; ix = [np.flatnonzero(dd == d) for d in set(dd)]
    for _ in range(n):
        Z = XX.copy()
        for i in ix: Z[i, j] = XX[g.permutation(i), j]
        c += abs(np.linalg.lstsq(Z * w[:, None], yy * w, rcond=None)[0][j]) >= abs(b[j]) - 1e-12
    return b, c / n, nd, ny
if mode == 'pace':
    g = np.random.default_rng(2); W = {'%s@%d' % (s['obs'], k): s for k, s in enumerate(swings())}; S = [s for s in W.values() if s['pace'] > 0]; looked = 0; ledger('swings with a climb', list(W), [i for i, s in W.items() if s['pace'] > 0], {'no climb in the part read': {i: 'pace %+.2f, lowest %.2f, release %.2f' % (s['pace'], s['low'], s['rel']) for i, s in W.items() if not s['pace'] > 0}}, say=aloud); print('HEIGHT AGAINST PACE inside a day. Pace = the factor every 1,000 own beats in the climb, its first 30 s and last 60 s off. Power of the release in each, every day its own level; chance = that column handed round inside the days')
    for tag, V in (('all', S), ('first 104 pointings', [s for s in S if not s['new']]), ('new ones', [s for s in S if s['new']]), ('bottoms under 4', [s for s in S if s['low'] < 4])):
        d = [s['day'] for s in V]; L = lambda k: np.log([s[k] for s in V]); o = []
        for nm, X, j in (('pace alone', [L('pace')], 0), ('pace with the bottom even', [L('pace'), L('low')], 0), ('bottom with the pace even', [L('pace'), L('low')], 1), ('bottom alone', [L('low')], 0), ('start alone', [L('start')], 0)): b, p, nd, ny = shuffledin(L('rel'), np.column_stack(X), j, d, g); looked += 1; o.append('%s %+.2f (%.4f)' % (nm, b[j], p))
        print('   %-22s %3d climbs on %2d days | %s' % (tag, ny, nd, ' | '.join(o)))
    print('\nthings looked at: %d' % looked)
def constant(A, p): return np.log(A[:, 1]) + p * np.log(A[:, 2])
def link(A, p, g, n=4000, deep_only=False):
    None
    R = []
    for u in sorted(set(A[:, 0])):
        a = A[A[:, 0] == u]; t, q = a[a[:, 3] == 1], a[a[:, 3] == 0]; q = q[q[:, 4] == 1] if deep_only else q
        if len(t) and len(q): i = np.argmin(t[:, 1]); R.append((np.median(constant(q, p)), constant(t[i:i + 1], p)[0], np.log(t[i, 1]), np.log(t[i, 2]), len(q)))
    return np.array(R)
def powers(A, least=4):
    P = []
    for u in sorted(set(A[:, 0])):
        a = A[A[:, 0] == u]; x = np.log(a[:, 2])
        if len(a) >= least and x.std() > .08: P.append(-np.polyfit(x, np.log(a[:, 1]), 1)[0])
    return np.array(P)
KIND = (('every stretch', lambda A: A), ('100 s or more', lambda A: A[A[:, 1] >= 100]), ('throwers, deep and 100 s or more', lambda A: A[A[:, 3] == 1]), ('not throwers', lambda A: A[A[:, 3] == 0]), ('sank under 4', lambda A: A[A[:, 2] < 4]), ('sank to 4 to 5.5', lambda A: A[(A[:, 2] >= 4) & (A[:, 2] < 5.5)]), ('stayed over 5.5', lambda A: A[A[:, 2] >= 5.5]))
def readrefill(A, g, say=True, draws=1000):
    o = {}
    for nm, f in KIND:
        a = f(A)
        if sum((a[:, 0] == u).sum() > 1 for u in set(a[:, 0])) < 2: o[nm] = (np.nan, np.nan, np.nan, 0, 0, []); continue
        b, nd, ny, (y, X, dd, w) = inside(np.log(a[:, 1]), np.log(a[:, 2])[:, None], a[:, 0]); U = sorted(set(dd)); I = {u: np.flatnonzero(dd == u) for u in U}; B = []
        for _ in range(draws): i = np.concatenate([I[u] for u in g.choice(U, len(U))]); B.append(-np.linalg.lstsq(X[i] * w[i][:, None], y[i] * w[i], rcond=None)[0][0])
        P = powers(a); o[nm] = (-b[0], *np.quantile(B, [.025, .975]), nd, ny, P)
    return o
if mode == 'refill':
    g = np.random.default_rng(3); A = stretches(); looked = 0; print('EACH DAY\'S REFILL: %d stretches with both ends seen, %d days; %d throw, %d do not. Length = K x lowest beat to the -p. The rival\'s claim, from the disk model\'s radius: 2.33' % (len(A), len(set(A[:, 0])), (A[:, 3] == 1).sum(), (A[:, 3] == 0).sum()))
    for tag, Z in (('all', A), ('first 104 pointings', A[A[:, 5] == 0]), ('new ones', A[A[:, 5] == 1])):
        for nm, (p, lo, hi, nd, ny, P) in readrefill(Z, g).items(): looked += 2; print('   %-20s %-34s power inside days %.2f (days redrawn %.2f to %.2f, interval not proven), %4d on %3d days | day by day, middle %s' % (tag, nm, p, lo, hi, ny, nd, '%.2f, half the days %.2f to %.2f, %d days' % (np.median(P), *np.quantile(P, [.25, .75]), len(P)) if len(P) > 3 else '-'))
    print('\nTHE DAY\'S CONSTANT FROM THE DIPS THAT DO NOT THROW, against that day\'s shortest dip that does'); free = readrefill(A, g, draws=20)['every stretch'][0]
    for lab, p in (('free power %.2f' % free, free), ('the rival\'s 2.33', 2.33), ('no refill, length alone', 0.)):
        for nm, deep in (('all that do not throw', False), ('only deep ones under 100 s', True)): R = link(A, p, g, deep_only=deep); r = price(R[:, 0], R[:, 1], g); e = R[:, 1] - R[:, 0]; r2 = price(R[:, 0], R[:, 2], g); looked += 3; print('   %-26s %-28s %3d days | constant against constant: rank %+.2f (%.4f); the thrower\'s is x%.2f of the others\', spread x%.2f | constant against its length alone %+.2f (%.4f)' % (lab, nm, len(R), r[0], r[1], np.exp(np.median(e)), np.exp(e.std(ddof=1)), r2[0], r2[1]))
    R = link(A, free, g); rr = price(R[:, 3], R[:, 2], g); looked += 1; print('   beside it, the shortest thrower\'s own length against its own lowest beat: %+.2f (%.4f)' % (rr[0], rr[1])); print('\nthings looked at: %d' % looked)
def seen(A):
    None
    A = A[(A[:, 1] >= LEAST) & (A[:, 2] > 1.55)].copy(); A[:, 4] = A[:, 2] < 5.5; A[:, 3] = (A[:, 4] == 1) & (A[:, 1] >= 100); assert (A[:, 1] == A[:, 1].min()).mean() < .01, 'planted lengths pile up at the cut: lifted, not dropped'; return A
def pref(a):
    law, seed = a; g = np.random.default_rng(seed); A = stretches().copy(); f = readrefill(A, g, draws=1)['every stretch'][0]; y = constant(A, f); U = sorted(set(A[:, 0])); K = {u: np.median(y[A[:, 0] == u]) for u in U}; e = g.permutation(y - np.array([K[u] for u in A[:, 0]])); sp = np.std(list(K.values()))
    K2 = {u: np.median(list(K.values())) + g.normal(0, sp) for u in U}; x = np.log(A[:, 2]); base = np.array([K2[u] for u in A[:, 0]]) - (0 if law == 'nothing' else law) * (x if law != 'nothing' else 0) + e
    if law == 'nothing': base = base - base.mean() + np.log(A[:, 1]).mean()
    A[:, 1] = np.exp(base); A = seen(A); o = readrefill(A, g, draws=200); R = link(A, o['every stretch'][0], g); return law, {k: v[:3] for k, v in o.items()}, rk(R[:, 0], R[:, 1])
PW = (1., 2., 2.33, 2.6, 3., 4., 'nothing')
if mode == 'plant':
    with ProcessPoolExecutor(CORES) as p: R = list(p.map(pref, [(l, 10 * i + s) for i, l in enumerate(PW) for s in range(24)]))
    print('PLANTED REFILLS on the real stretches, days and lowest beats, with the real leftovers, 24 sets a law; the reader keeps its own cuts (throwers 100 s or more), and a planted stretch under %d s is dropped, as a real one is' % LEAST)
    for l in PW:
        r = [x for x in R if x[0] == l]; print('   planted %-8s | day constants, not throwers against the shortest thrower: rank %+.2f' % (l if l == 'nothing' else 'p = %g' % l, np.median([x[2] for x in r])))
        for nm, _ in KIND: v = np.array([x[1][nm] for x in r]); t = 0 if l == 'nothing' else l; print('        read on %-34s %.2f (%.2f to %.2f) | 95 in 100 ranges that hold it: %d of 24' % (nm, np.nanmedian(v[:, 0]), *np.nanquantile(v[:, 0], [.05, .95]), ((v[:, 1] <= t) & (v[:, 2] >= t)).sum()))

def redrawn(y, X, j, day, g, n=2000):
    None
    b, nd, ny, (yy, XX, dd, w) = inside(y, X, day); I = [np.flatnonzero(dd == d) for d in sorted(set(dd))]; B = []
    for _ in range(n): i = np.concatenate([I[k] for k in g.integers(0, len(I), len(I))]); B.append(np.linalg.lstsq(XX[i] * w[i][:, None], yy[i] * w[i], rcond=None)[0][j])
    return b[j], *np.quantile(B, [.025, .975])
@functools.lru_cache(None)
def climbs():
    None
    O = []
    for s in BA()['dips']():
        v, b, n = s['v'], s['b'], s['n']; x = np.cumsum(v[b:n - 10]) / 1000.; y = np.log(v[b:n - 10] / s['low'])
        if len(y) >= 120: O.append(dict(day=s['day'], new=s['new'], low=s['low'], x=x, y=y, rel=np.median(v[-25:-10])))
    return O
def speedup(C):
    None
    G = np.arange(0, 6.01, .25); E = []
    for m in G:
        e = []
        for c in C:
            if m == 0: z, w = c['y'], np.ones(len(c['y']))
            else: z = np.exp(-m * c['y']); w = 1 / (m * z)
            q = np.polyfit(c['x'], z, 1, w=w); f = np.polyval(q, c['x']); r = c['y'] - (f if m == 0 else -np.log(np.maximum(f, 1e-3)) / m); e.append(np.log(np.median(r ** 2)))
        E.append(np.median(votes(e, [c['day'] for c in C])))
    return float(G[int(np.argmin(E))]), E
def own_a(c, m): q = np.polyfit(c['x'], np.exp(-m * c['y']) if m else c['y'], 1, w=1 / (m * np.exp(-m * c['y'])) if m else None); return max(-q[0] / m if m else q[0], 1e-3)
def called(a):
    None
    law, m, seed = a; g = np.random.default_rng(seed); C = [c for c in climbs()]; d = np.array([c['day'] for c in C]); A = np.array([own_a(c, m) for c in C]); low = np.array([c['low'] for c in C]); top = np.log(np.array([c['rel'] for c in C])); lev = lambda x: np.array([np.median(x[d == u]) for u in d]); s = np.std(top - lev(top)) * 1.2
    if law == 'height': aim = lev(top) + g.normal(0, s, len(C)) - np.log(low)
    else: P = lev(np.log(A) + m * (top - np.log(low))); aim = (P - np.log(A)) / m + g.normal(0, s, len(C))
    aim = np.maximum(aim, .25); n = len(C); y = np.zeros(n); x = np.zeros(n); T = np.full(n, 0); Y, X = [y.copy()], [x.copy()]
    for t in range(1, 3000):
        go = y < aim
        if not go.any(): break
        nu = low * np.exp(y); step = np.where(go, nu / 1000, 0); y = y + np.minimum(A * np.exp(m * y) * step, .2) * go; x = x + step; T[go] = t; Y.append(y.copy()); X.append(x.copy())
    Y, X = np.array(Y), np.array(X); R, Pc, L, D = [], [], [], []
    for i in range(n):
        k = T[i]
        if k < 120: continue
        v = Y[:k, i] + np.convolve(g.normal(0, .06, k + 3), np.ones(4) / 4, 'valid'); q = slice(30, k - 60) if k >= 150 else slice(0, k - 10); p = np.polyfit(X[:k, i][q], v[q], 1)[0]
        if p > 0: R.append(np.median(v[-25:-10]) + np.log(low[i])); Pc.append(np.log(p)); L.append(np.log(low[i])); D.append(d[i])
    b1 = inside(R, np.array(Pc)[:, None], D)[0][0]; b2 = inside(R, np.column_stack([Pc, L]), D)[0][0]; return law, b1, b2
if mode == 'called':
    g = np.random.default_rng(5); C = climbs(); m, E = speedup(C); print('HOW A CLIMB SPEEDS UP: pace in own beats goes as the height over the lowest beat to the %.2f (%d climbs, %d days; first set %.2f, new %.2f)' % (m, len(C), len(set(c['day'] for c in C)), speedup([c for c in C if not c['new']])[0], speedup([c for c in C if c['new']])[0]))
    with ProcessPoolExecutor(CORES) as p: R = list(p.map(called, [(l, max(m, .25), 50 * i + s) for i, l in enumerate(('height', 'pace')) for s in range(40)]))
    for l in ('height', 'pace'): v = np.array([r[1:] for r in R if r[0] == l]); print('   made to let go at the day\'s own %-6s | power of the release in the climb\'s pace: alone %+.2f (%+.2f to %+.2f), with the bottom even %+.2f (%+.2f to %+.2f), 40 sets' % (l, *np.quantile(v[:, 0], [.5, .025, .975]), *np.quantile(v[:, 1], [.5, .025, .975])))
    S = [s for s in swings() if s['pace'] > 0]; print('   the hole itself, days redrawn, interval not proven')
    for tag, V in (('all', S), ('first 104 pointings', [s for s in S if not s['new']]), ('new ones', [s for s in S if s['new']])): d = [s['day'] for s in V]; f = lambda k: np.log([s[k] for s in V]); print('      %-20s alone %+.2f (%+.2f to %+.2f) | with the bottom even %+.2f (%+.2f to %+.2f)' % (tag, *redrawn(f('rel'), f('pace')[:, None], 0, d, g), *redrawn(f('rel'), np.column_stack([f('pace'), f('low')]), 0, d, g)))
    print('\nthings looked at: %d' % 7)
def curve(A):
    None
    x = np.log(A[:, 2] / 5.); return inside(np.log(A[:, 1]), np.column_stack([x, x * x]), A[:, 0])[0]
def left(A, b): x = np.log(A[:, 2] / 5.); return np.log(A[:, 1]) - b[0] * x - b[1] * x * x
def linked(A, b):
    R = []
    for u in sorted(set(A[:, 0])):
        a = A[A[:, 0] == u]; t, q = a[a[:, 3] == 1], a[a[:, 3] == 0]
        if len(t) and len(q): i = np.argmin(t[:, 1]); R.append((np.median(left(q, b)), left(t[i:i + 1], b)[0], np.median(np.log(q[:, 2])), np.log(t[i, 2]), u))
    return np.array(R)
def even(R): Z = np.column_stack([np.ones(len(R)), R[:, 2], R[:, 3]]); f = lambda y: y - Z @ np.linalg.lstsq(Z, y, rcond=None)[0]; return f(R[:, 0]), f(R[:, 1])
def powboth(A):
    None
    o = {}
    for nm, lo, hi in (('sank under 4', 0, 4), ('sank to 4 to 5.5', 4, 5.5), ('stayed over 5.5', 5.5, 99)): a = A[(A[:, 2] >= lo) & (A[:, 2] < hi)]; o[nm] = -inside(np.log(a[:, 1]), np.log(a[:, 2])[:, None], a[:, 0])[0][0]
    for nm, lo, hi in (('60 to 100 s', LEAST, 100), ('100 to 400 s', 100, 400), ('400 s or more', 400, 1e9)): a = A[(A[:, 1] >= lo) & (A[:, 1] < hi)]; o[nm] = -inside(np.log(a[:, 2]), np.log(a[:, 1])[:, None], a[:, 0])[0][0]
    return o
def pbend(a):
    None
    law, seed = a; g = np.random.default_rng(seed); A = stretches().copy(); p = 2.33; x = np.log(A[:, 2]); y = np.log(A[:, 1]) + p * x; U = sorted(set(A[:, 0])); K = {u: np.median(y[A[:, 0] == u]) for u in U}; e = g.permutation(y - np.array([K[u] for u in A[:, 0]])); sp = np.std(list(K.values())); mid = np.median(list(K.values())); T = np.array([mid + g.normal(0, sp) for _ in U]); k = T[np.searchsorted(U, A[:, 0])]
    if law == 'no day constant': k = mid + g.normal(0, sp, len(A)); e2, e1 = e * 0, e
    elif law == 'scatter in the length': e1, e2 = e, e * 0
    elif law == 'scatter in the lowest beat': e1, e2 = e * 0, e / p
    else: e1, e2 = e / 2 ** .5, g.permutation(e) / p / 2 ** .5
    A[:, 1] = np.exp(k - p * x + e1); A[:, 2] = np.exp(x + e2); A = seen(A); R = linked(A, curve(A)); return law, powboth(A), rk(R[:, 0], R[:, 1]), rk(*even(R))
if mode == 'bend':
    g = np.random.default_rng(6); A = stretches(); L4 = ('scatter in the length', 'scatter in the lowest beat', 'scatter in both', 'no day constant')
    with ProcessPoolExecutor(CORES) as p: Q = list(p.map(pbend, [(l, 30 * i + s) for i, l in enumerate(L4) for s in range(24)]))
    r = powboth(A); f, n = powboth(A[A[:, 5] == 0]), powboth(A[A[:, 5] == 1]); looked = 18; I = {}; days = sorted(set(A[:, 0])); IX = {u: np.flatnonzero(A[:, 0] == u) for u in days}; B = []
    for _ in range(400): i = [IX[u] for u in g.choice(days, len(days))]; Z = np.concatenate([np.column_stack([np.full(len(k), j), A[k, 1:]]) for j, k in enumerate(i)]); B.append(powboth(Z))
    print('ONE REFILL POWER OR A BEND? Read both ways, every day its own level. Top: length on lowest beat, the power p. Below: lowest beat on length, 1/p (the rival\'s 2.33 is 0.43). Days redrawn, interval not proven. Beside: one law of 2.33 planted, with its scatter put in the length, in the lowest beat, in both (middle, and 90 in 100 of 24 sets)')
    for k in r: print('   %-18s the hole %+.2f (%+.2f to %+.2f), first set %+.2f, new %+.2f | %s' % (k, r[k], *np.quantile([b[k] for b in B], [.025, .975]), f[k], n[k], ' | '.join('%s %+.2f (%+.2f to %+.2f)' % (l.replace('scatter in ', ''), *np.quantile([q[1][k] for q in Q if q[0] == l], [.5, .05, .95])) for l in L4[:3])))
    b = curve(A); R = linked(A, b); a1 = price(R[:, 0], R[:, 1], g); e0, e1 = even(R); a2 = price(e0, e1, g); d = R[:, 1] - R[:, 0]; looked += 2
    print('\nTHE DAY\'S OWN CONSTANT with the bend let in (length = K x a bent curve of the lowest beat): dips that do not throw against the day\'s shortest that does, %d days\n   rank %+.2f (%.5f); the thrower\'s is x%.2f of the others\', spread x%.2f | with both lowest beats evened out: %+.2f (%.5f)' % (len(R), a1[0], a1[1], np.exp(np.median(d)), np.exp(d.std(ddof=1)), a2[0], a2[1]))
    for l in L4: print('   planted, %-28s rank %+.2f (%+.2f to %+.2f) | evened out %+.2f (%+.2f to %+.2f)' % (l, *np.quantile([q[2] for q in Q if q[0] == l], [.5, .05, .95]), *np.quantile([q[3] for q in Q if q[0] == l], [.5, .05, .95])))
    K = {u: np.median(left(A[IX[u]], b)) for u in days if len(IX[u]) >= 3}; U = np.array(sorted(K)); y = np.array([K[u] for u in U]); D = abs(U[:, None] - U[None]); iu = np.triu_indices(len(U), 1); E = abs(y[:, None] - y[None])[iu]; T = D[iu]; near = np.median(E[T < 7]); N = np.array([np.median(abs(z[:, None] - z[None])[iu][T < 7]) for z in (g.permutation(y) for _ in range(2000))]); W = [(0, 2), (2, 7), (7, 30), (30, 100), (100, 400), (400, 6000)]; looked += 7
    print('\nHOW LONG THE HOLE KEEPS ITS CONSTANT: %d days with three stretches or more, spread x%.2f; two days so far apart differ by: %s | as close within a week by chance %.4f' % (len(U), np.exp(y.std(ddof=1)), ', '.join('%d to %d days x%.2f (%d)' % (lo, hi, np.exp(np.median(E[(T >= lo) & (T < hi)])), ((T >= lo) & (T < hi)).sum()) for lo, hi in W), np.mean(N <= near)))
    LT = {}
    for s in BA()['stretches']():
        if np.isfinite(s['L'][0]).all() and (s['L'][0] > 0).all(): LT.setdefault((s['day'], s['ep']), []).append(np.median(np.log(s['L'][0])))
    k = [(u, e) for (u, e) in LT if u in K]; lv = np.array([np.median(LT[q]) for q in k]); ep = np.array([q[1] for q in k]); yy = np.array([K[q[0]] for q in k]); o = np.zeros(len(k), bool)
    for e in set(ep):
        m = ep == e
        if m.sum() >= 10: lv[m] -= np.median(lv[m]); o |= m
    a3 = price(lv[o], yy[o], g); looked += 1; print('AGAINST THE DAY\'S LIGHT, each detector setting set to its own middle: rank %+.2f (%.4f) on %d days, constant as the light to the %+.2f' % (a3[0], a3[1], a3[2], np.polyfit(lv[o], yy[o], 1)[0])); print('\nthings looked at: %d' % looked)

@functools.lru_cache(None)
def swinglight():
    None
    O = []
    for s in BA()['stretches']():
        if np.isfinite(s['L']).all() and (s['L'] > 0).all(): O.append((s['day'], s['ep'], s['n'], s['v'].sum(), np.median(s['v'][8:30]), s['low'], *np.median(s['L'][:, 8:30], 1), *np.median(s['L'], 1), float(s['deep'] and s['fired'])))
    return np.array(O, float)
def bandlight(j):
    None
    X = swinglight(); out = {}
    for e in sorted(set(X[:, 1])):
        A = X[X[:, 1] == e]; U = sorted(set(A[:, 0]))
        if len(U) < 10: continue
        v = {u: np.median(np.log(A[A[:, 0] == u, 10 + j])) for u in U}; m = np.median(list(v.values())); [out.setdefault(u, v[u] - m) for u in U]
    return out
@functools.lru_cache(None)
def SH(): return lib('grs1915_shrink.py')
@functools.lru_cache(None)
def sky():
    None
    D, r, own = SH()['monitor'](); o = own & (r > 0); m = np.median(np.log(r[o])); return {int(a): float(np.log(b) - m) for a, b in zip(D[o], r[o])}
def seasons(day, gap=30): return np.r_[0, np.cumsum(np.diff(day) > gap)]
def bymood(a, b, day, g, n=4000):
    None
    i = np.argsort(day); a, b, s = a[i], b[i], seasons(day[i]); r = rk(a, b); P = [a[s == k] for k in range(s[-1] + 1)]; c = 0
    for _ in range(n): z = np.concatenate([P[k] for k in g.permutation(len(P))]); c += abs(rk(np.roll(z, g.integers(len(z))), b)) >= abs(r) - 1e-12
    return r, c / n, len(a), len(P)
def constants(A, b, least=2):
    o = {}
    for u in sorted(set(A[:, 0])):
        a = A[A[:, 0] == u]
        if len(a) >= least: o[u] = np.median(left(a, b))
    return o
def meet(K, L): u = np.array(sorted(set(K) & set(L))); return u, np.array([K[x] for x in u]), np.array([L[x] for x in u])
def pow_(x, y, day, g, n=1000):
    None
    s = seasons(day); I = [np.flatnonzero(s == k) for k in range(s[-1] + 1)]; B = []
    for _ in range(n): i = np.concatenate([I[k] for k in g.integers(0, len(I), len(I))]); B.append(np.polyfit(x[i], y[i], 1)[0] if np.ptp(x[i]) > 0 else np.nan)
    return np.polyfit(x, y, 1)[0], *np.nanquantile(B, [.025, .975])
def plight(a):
    None
    law, seed = a; mine = isinstance(law, tuple); law, ours = (law[1], True) if mine else (law, False); g = np.random.default_rng(seed); A = stretches().copy(); b = curve(A); y = left(A, b); U = np.array(sorted(set(A[:, 0]))); K = np.array([np.median(y[A[:, 0] == u]) for u in U]); at = np.searchsorted(U, A[:, 0]); e = g.permutation(y - K[at]); L = sky(); O = bandlight(0); l = np.array([(O if ours else L).get(u, 0.) for u in U]); s = seasons(U); P = [K[s == k] for k in range(s[-1] + 1)]; K2 = np.concatenate([P[k] for k in g.permutation(len(P))]); K2 = np.roll(K2, g.integers(len(K2))); K2 = K2 - np.median(K2) + np.median(K) + (0 if law == 'none' else law) * l
    x = np.log(A[:, 2] / 5.); A[:, 1] = np.exp(K2[at] + e + b[0] * x + b[1] * x * x); A = seen(A); b2 = curve(A); u, k, m = meet(constants(A, b2), L); return ('ours', law) if ours else law, rk(k, m), np.polyfit(m, k, 1)[0]
if mode == 'sky':
    from astropy.io import fits
    d = fits.open(H + '/raw/grs1915/asm/xa_grs1915+105_d1.lc')[1].data; t = np.floor(np.array(d['TIME'], float) + 49353).astype(int); r, e = np.array(d['RATE'], float), np.array(d['ERROR'], float); o = np.isfinite(r) & np.isfinite(e) & (e > 0); D, rate, own = SH()['monitor'](); S = sky(); n = np.array([(t[o] == u).sum() for u in D[own]]); bad = [u for u, v in zip(D[own], rate[own]) if v <= 0]
    m = {int(u): float((r[o][t[o] == u] / e[o][t[o] == u] ** 2).sum() / (1 / e[o][t[o] == u] ** 2).sum()) for u in D[own]}; assert all(abs(m[int(u)] - v) < 1e-6 * max(abs(v), 1) for u, v in zip(D[own], rate[own])), 'a day of the monitor is not the mean of all its readings'
    print('THE MONITOR: %d readings, %d with a rate and an error, on %d days, %.0f a day in the middle; every day is the mean of all its readings (checked). Days at or under zero, no log: %s' % (len(t), o.sum(), own.sum(), np.median(n), ', '.join('%d (%.2f)' % (u, m[int(u)]) for u in bad) or 'none'))
    last = {}; [last.__setitem__(int(a), b) for a, b, c in zip(t[o], r[o], e[o]) if b > 5 * c]; k = np.array(sorted(set(last) & set(S))); a = np.log([last[x] for x in k]) - np.array([S[x] for x in k]); a -= np.median(a); print('   the first way, the last reading of the day alone, against the day\'s mean: half within x%.2f, 9 in 10 within x%.2f, on %d days' % (*np.exp(np.quantile(abs(a), [.5, .9])), len(k)))
    O = bandlight(0); k = np.array(sorted(set(O) & set(S))); print('   our own pointings\' light on the same days: rank %+.2f with the day\'s mean, %+.2f the first way, %d days' % (rk([O[x] for x in k], [S[x] for x in k]), rk([O[x] for x in k if x in last], [last[x] for x in k if x in last]), len(k))); print('\nthings looked at: 3')
if mode == 'light':
    g = np.random.default_rng(7); A = stretches(); b = curve(A); looked = 0; LS = {'the all-sky monitor': sky(), 'our pointings, all light': bandlight(0), 'our pointings, soft': bandlight(1), 'our pointings, middle': bandlight(2), 'our pointings, hard': bandlight(3)}
    print('DOES THE DAY\'S LIGHT SET THE REFILL? Constant = seconds a stretch lasts for how far its beat sank, bend let in, middle of the day\'s stretches. Chance: the hole\'s moods kept whole (days within 30 of each other), handed round. Power: whole moods redrawn, interval not proven\n')
    KD = (('every stretch', lambda a: a), ('first 104 pointings', lambda a: a[a[:, 5] == 0]), ('new ones', lambda a: a[a[:, 5] == 1]), ('throwers', lambda a: a[a[:, 3] == 1]), ('not throwers', lambda a: a[a[:, 3] == 0]), ('100 s or more', lambda a: a[a[:, 1] >= 100]), ('200 s or more', lambda a: a[a[:, 1] >= 200]), ('sank under 4', lambda a: a[a[:, 2] < 4]), ('sank to 4 to 5.5', lambda a: a[(a[:, 2] >= 4) & (a[:, 2] < 5.5)]), ('stayed over 5.5', lambda a: a[a[:, 2] >= 5.5]))
    for nm, f in KD:
        o = []
        for ln in ('the all-sky monitor', 'our pointings, all light'): u, k, l = meet(constants(f(A), b, 1), LS[ln]); r = bymood(k, l, u, g); looked += 1; o.append('%s: rank %+.2f (%.4f), as the light to the %+.2f (%+.2f to %+.2f), %d days' % (ln, r[0], r[1], *pow_(l, k, u, g), r[2]))
        print('   %-20s | %s' % (nm, ' | '.join(o)))
    print('\nWHICH LIGHT'); u0 = constants(A, b, 1)
    for ln, L in LS.items(): u, k, l = meet(u0, L); r = bymood(k, l, u, g); looked += 1; print('   %-26s rank %+.2f (%.4f) on %d days, %d moods, to the %+.2f (%+.2f to %+.2f)' % (ln, r[0], r[1], r[2], r[3], *pow_(l, k, u, g)))
    print('\nWHAT MOVES, the length or the lowest beat? Each day\'s middle against the monitor\'s light')
    for nm, f in KD[:1] + KD[3:7]:
        a = f(A); q = {u: a[a[:, 0] == u] for u in sorted(set(a[:, 0]))}; o = []
        for lab, h in (('length', lambda z: np.median(np.log(z[:, 1]))), ('lowest beat', lambda z: np.median(np.log(z[:, 2])))): u, k, l = meet({d: h(z) for d, z in q.items()}, sky()); r = bymood(k, l, u, g); looked += 1; o.append('%s %+.2f (%.4f), to the %+.2f' % (lab, r[0], r[1], np.polyfit(l, k, 1)[0]))
        print('   %-20s %s' % (nm, ' | '.join(o)))
    print('\nTHE SAME DEPTH ON TWO DAYS: of pairs of stretches from two days whose lowest beats lie within 5 in 100, on how many is the brighter day\'s the longer?')
    for nm, f in (KD[0], KD[3], KD[4], KD[5]):
        a = f(A); S = sky(); a = a[[x in S for x in a[:, 0]]]; l = np.array([S[x] for x in a[:, 0]]); lx, ly, d = np.log(a[:, 2]), np.log(a[:, 1]), a[:, 0]
        def share(l):
            i = np.argsort(lx); W = {}
            for p in range(1, 400):
                j, k = i[:-p], i[p:]; o = (lx[k] - lx[j] < .05) & (d[j] != d[k]) & (abs(l[j] - l[k]) > .2)
                if not (lx[k] - lx[j] < .05).any(): break
                for x, y, z in zip(d[j][o], d[k][o], np.sign((ly[j] - ly[k])[o] * (l[j] - l[k])[o])): W.setdefault((min(x, y), max(x, y)), []).append(z)
            v = np.array([np.mean(q) for q in W.values()]); return (v > 0).mean() + .5 * (v == 0).mean(), len(v)
        s, n = share(l); U = np.array(sorted(set(d))); lu = np.array([S[x] for x in U]); se = seasons(U); P = [lu[se == k] for k in range(se[-1] + 1)]; c = []
        for _ in range(60): z = np.roll(np.concatenate([P[k] for k in g.permutation(len(P))]), g.integers(len(U))); c.append(share(z[np.searchsorted(U, d)])[0])
        looked += 1; print('   %-20s %.0f of 100 day pairs (%d pairs), with the light handed round %.0f to %.0f, as far from half in %d of 60' % (nm, 100 * s, n, *(100 * np.quantile(c, [.05, .95])), sum(abs(np.array(c) - .5) >= abs(s - .5))))
    print('\nthings looked at: %d' % looked)
PL = ('none', 1., -1., -2., ('ours', -1.), ('ours', -2.))
if mode == 'plight':
    with ProcessPoolExecutor(CORES) as p: R = list(p.map(plight, [(l, 40 * i + s) for i, l in enumerate(PL) for s in range(24)]))
    print('PLANTED: the day\'s refill constant against the monitor\'s light, on the real lowest beats, with the real cuts, moods and leftovers, 24 sets each')
    for l in PL: v = np.array([r[1:] for r in R if r[0] == l]); print('   %-28s rank %+.2f (%+.2f to %+.2f), power read %+.2f (%+.2f to %+.2f)' % ('follows nothing' if l == 'none' else 'as OUR light to the %+g' % l[1] if isinstance(l, tuple) else 'as the light to the %+g' % l, *np.quantile(v[:, 0], [.5, .05, .95]), *np.quantile(v[:, 1], [.5, .05, .95])))

def held_out(X, y, day, folds=10, seed=0):
    None
    g = np.random.default_rng(seed); U, at, k = np.unique(day, return_inverse=True, return_counts=True); s = seasons(U); fo = (g.permutation(s[-1] + 1) % folds)[s][at]; w = np.sqrt(1 / k[at]); Z = np.column_stack([np.ones(len(y)), X]); p = np.zeros(len(y))
    for f in range(folds): o = fo != f; p[~o] = Z[~o] @ np.linalg.lstsq(Z[o] * w[o][:, None], y[o] * w[o], rcond=None)[0]
    return np.bincount(at, (y - p) ** 2) / k, p
@functools.lru_cache(None)
def table_what(kind):
    None
    X = swinglight(); E = [e for e in sorted(set(X[:, 1])) if len(set(X[X[:, 1] == e, 0])) >= 10]; X = X[np.isin(X[:, 1], E)]; X = X[X[:, 14] == 1] if kind == 'throwers' else X[X[:, 5] < 5.5] if kind == 'deep' else X[X[:, 14] == 0] if kind == 'not throwers' else X
    d = X[:, 0]
    def c(v):
        v = v.copy()
        for e in E: m = X[:, 1] == e; v[m] -= np.median(votes(v[m], d[m])) if m.any() else 0
        return v
    L = lambda k: c(np.log(X[:, k])); low, st = np.log(X[:, 5] / 5), np.log(X[:, 4] / 7.5); return X, d, dict(low=low, start=st, sink=st - low, light0=L(6), soft0=L(7), mid0=L(8), hard0=L(9), light=L(10), parcel0=L(6) - st, seconds=np.log(X[:, 2]), beats=np.log(X[:, 3]))
sq = lambda x: np.column_stack([x, x * x])
MODELS = (('nothing', lambda q: np.zeros((len(q['low']), 0))), ('the lowest beat', lambda q: sq(q['low'])), ('its sink, start over lowest', lambda q: sq(q['sink'])), ('lowest and start beat', lambda q: np.column_stack([sq(q['low']), q['start']])), ('lowest beat and the start\'s light', lambda q: np.column_stack([sq(q['low']), q['light0']])), ('lowest beat and the light inside', lambda q: np.column_stack([sq(q['low']), q['light']])), ('lowest beat and the start\'s parcel', lambda q: np.column_stack([sq(q['low']), q['parcel0']])), ('lowest, start beat, start\'s light', lambda q: np.column_stack([sq(q['low']), q['start'], q['light0']])), ('lowest beat and the sky\'s light', None))
def movelight(a):
    None
    kind, seed = a; g = np.random.default_rng(seed); X, d, q = table_what(kind); U = np.array(sorted(set(d))); at = np.searchsorted(U, d); lev = np.array([np.median(q['light0'][d == u]) for u in U]); s = seasons(U); P = [lev[s == k] for k in range(s[-1] + 1)]; z = np.roll(np.concatenate([P[k] for k in g.permutation(len(P))]), g.integers(len(U))); l = q['light0'] - lev[at] + z[at]; b = held_out(sq(q['low']), q['seconds'], d)[0].mean(); return b - held_out(np.column_stack([sq(q['low']), l]), q['seconds'], d)[0].mean()
if mode == 'what':
    print('WHAT DOES THE LENGTH FOLLOW? Miss on moods not fitted, in times; one vote a day; every light set to its detector setting\'s own middle; a bend allowed in the first number'); looked = 0
    with ProcessPoolExecutor(CORES) as p: M = {k: np.array(list(p.map(movelight, [(k, s) for s in range(100)]))) for k in ('all', 'throwers', 'not throwers')}
    for kind in ('all', 'throwers', 'not throwers'):
        X, d, q = table_what(kind); S = sky(); print('\n   %s: %d stretches of 60 s or more, %d days' % (kind, len(X), len(set(d)))); base = {}
        for nm, f in MODELS:
            o = []
            for t in ('seconds', 'beats'):
                if f is None: k = np.array([x in S for x in d]); r = held_out(np.column_stack([sq(q['low'][k]), [S[x] for x in d[k]]]), q[t][k], d[k])[0].mean(); r0 = held_out(sq(q['low'][k]), q[t][k], d[k])[0].mean(); o.append('%s x%.2f (x%.2f without the sky, same %d days)' % (t, np.exp(r ** .5), np.exp(r0 ** .5), len(set(d[k]))))
                else: r = np.mean([held_out(f(q), q[t], d, seed=s)[0].mean() for s in range(5)]); base[nm, t] = r; o.append('%s x%.2f' % (t, np.exp(r ** .5)))
                looked += 1
            print('      %-36s %s' % (nm, ' | '.join(o)))
        w = np.sqrt(1 / np.array([(d == u).sum() for u in d]))
        for t in ('seconds', 'beats'): Z = np.column_stack([np.ones(len(d)), q['low'], q['start'], q['light0']]); b = np.linalg.lstsq(Z * w[:, None], q[t] * w, rcond=None)[0]; looked += 1; print('      %-8s as the lowest beat to the %+.2f, the start beat to the %+.2f, the start\'s light to the %+.2f' % (t, *b[1:]))
        real = held_out(sq(q['low']), q['seconds'], d)[0].mean() - held_out(np.column_stack([sq(q['low']), q['light0']]), q['seconds'], d)[0].mean(); print('      the start\'s light helps by %.3f; with its days handed round by moods as much in %d of 100 (middle %.3f)' % (real, (M[kind] >= real).sum(), np.median(M[kind]))); looked += 1
    X, d, q = table_what('throwers'); print('\nCAN THE START CALL WHAT IS COMING? Throwers, from the first 30 s alone (beat, light, soft, middle, hard)'); Z = np.column_stack([q['start'], q['light0'], q['soft0'], q['mid0'], q['hard0']])
    for t, lab in (('low', 'how low the beat will go'), ('sink', 'how far it will sink from its start'), ('seconds', 'how long it will last'), ('beats', 'how many beats')): a, b = held_out(Z * 0, q[t], d)[0].mean(), np.mean([held_out(Z, q[t], d, seed=s)[0].mean() for s in range(5)]); a1 = np.mean([held_out(q['start'][:, None], q[t], d, seed=s)[0].mean() for s in range(5)]); looked += 1; print('      %-36s knowing nothing x%.2f, the start beat x%.2f, all of the start x%.2f' % (lab, np.exp(a ** .5), np.exp(a1 ** .5), np.exp(b ** .5)))
    print('\nthings looked at: %d' % looked)

@functools.lru_cache(None)
def clock():
    None
    B = BA(); T = [(s['length'], q['tt'] + ((s['t0'] + s['t1']) / 2 - q['a']) / 86400) for q in B['LU']()['LINE']()['runs']() for s in q['stretch'] if s['beat'] and s['end'] and s['start'] and s['length'] >= 60]; S = B['stretches'](); assert [t[0] for t in T] == [s['n'] for s in S]; return {id(s): t[1] for s, t in zip(S, T)}
def others(S, f, near=None):
    None
    C = clock(); tm = np.array([C[id(s)] for s in S])
    d = np.array([s['day'] for s in S]); y = np.array([f(s) for s in S]); o = np.full(len(S), np.nan)
    for i in range(len(S)):
        if near is None: m = (d == d[i]) & (np.arange(len(S)) != i)
        else: q = [(abs(tm[d == u] - tm[i]).min(), u) for u in sorted(set(d)) if u != d[i]]; q = [x for x in q if near[0] <= x[0] <= near[1]]; m = d == min(q)[1] if q else np.zeros(len(S), bool)
        if m.any(): o[i] = np.median(y[m])
    return o
REL, LOW, STA = (lambda s: np.log(np.median(s['v'][-25:-10]))), (lambda s: np.log(s['low'])), (lambda s: np.log(np.median(s['v'][8:30])))
NEAR = (.75, 3.5)
def callers(a):
    None
    return [float(x.mean()) for x in worth(a)]
def worth(a): Z, ends, day, cols = a; R, y, I = BA()['steps'](Z, ends); G = BA()['RATE']()[1]; return [G(R, y, I, day, [0] * len(day), list(c), False) for c in cols]
if mode == 'line':
    g = np.random.default_rng(8); B = BA(); S0 = B['dips'](); NM = B['NAMES']; looked = 0
    def pace60(s): y, n = np.log(s['v']), s['n']; k = np.maximum(np.arange(n) - 60, 0); return np.log(np.maximum((y - y[k]) / np.maximum(np.arange(n) - k, 1), 1e-4))
    SU = lib('grs1915_surge.py'); KN = {(s['obs'], s['n'], s['b'], round(float(s['low']), 4)): s['knee'] for s in SU['knees']() if s['stands'] and s['knee'] > s['b'] + 45}
    def table(S, ends, tag, extra):
        global looked
        Z = [(np.vstack([B['columns'](s['v'], s['L'], s['b'])] + [np.log(s['v'])[None] - x[i] for x in extra.values()] + [pace60(s)[None]]), s['b']) for i, s in enumerate(S)]; d = [s['day'] for s in S]; N = NM + list(extra) + ['pace of the beat, 60 s']; n0 = len(NM); np_ = len(N) - 1; J = [(Z, ends, d, [[k]]) for k in range(len(N))] + [(Z, [int(g.integers(s['b'] + 45, max(e, s['b'] + 46))) for s, e in zip(S, ends)], d, [[k] for k in range(len(N))]) for _ in range(8)] + [(Z, ends, d, [[n0, k] for k in (1, 3, 4, 5, 6, 13, np_)] + [[np_, n0]])]
        with ProcessPoolExecutor(CORES) as p: R = list(p.map(callers, J))
        w = np.array([x[0] for x in R[:len(N)]]); fl = np.array(R[len(N):-1]); looked += len(N) + 8; print('\n%s: %d dips, %d days. Worth on days not fitted, log odds over a steady rate | best of 8 sets of random moments' % (tag, len(S), len(set(d))))
        for k in np.argsort(-w)[:8]: print('      %-46s %+.2f | %+.2f' % (N[k], w[k], fl[:, k].max()))
        print('      beside %s: %s' % (N[n0], ', '.join('%s adds %+.2f' % (N[k], v - w[n0]) for k, v in zip((1, 3, 4, 5, 6, 13, np_), R[-1])) + ' | it adds %+.2f to the pace' % (R[-1][-1] - w[np_])))
    a, b, c = others(S0, REL), others(S0, LOW), others(S0, STA); i = np.flatnonzero(np.isfinite(a)); S = [S0[k] for k in i]
    table(S, [s['n'] for s in S], 'THE RELEASE, days with two dips or more', {'beat over where the day\'s other dips let go': a[i], 'beat over the day\'s other bottoms': b[i], 'beat over the day\'s other starts': c[i]})
    q = np.array([KN.get((s['obs'], s['n'], s['b'], round(float(s['low']), 4)), 0) for s in S]); j = np.flatnonzero(q > 0); print('\n   (the surge: %d of these dips have a knee that stands)' % len(j)); table([S[k] for k in j], [int(q[k]) for k in j], 'THE START OF THE SURGE, days with two dips or more', {'beat over where the day\'s other dips let go': a[i][j], 'beat over the day\'s other bottoms': b[i][j], 'beat over the day\'s other starts': c[i][j]})
    for near, lab in ((NEAR, 'another day, 0.75 to 3.5 days off by the clock'), ((3.5, 10.5), 'another day, 3.5 to 10.5 days off'), ((20, 60), 'another day, 20 to 60 days off')):
        a2 = others(S0, REL, near); i2 = np.flatnonzero(np.isfinite(a2)); S2 = [S0[k] for k in i2]; table(S2, [s['n'] for s in S2], 'THE RELEASE, called from %s' % lab, {'beat over where that day\'s dips let go': a2[i2]}) if len(set(s['day'] for s in S2)) >= 10 else print('\n%s: only %d days' % (lab, len(set(s['day'] for s in S2))))
    a2 = others(S0, REL, NEAR); U2 = sorted({s['day'] for k, s in enumerate(S0) if np.isfinite(a2[k])}); print('\nTHE SAME, 0.75 to 3.5 days off, cut four ways')
    for tag, f in (('first 104 pointings', lambda s: not s['new']), ('new ones', lambda s: s['new']), ('first half of these days', lambda s: s['day'] <= U2[len(U2) // 2 - 1]), ('second half', lambda s: s['day'] > U2[len(U2) // 2 - 1])):
        i2 = [k for k in np.flatnonzero(np.isfinite(a2)) if f(S0[k])]; S2 = [S0[k] for k in i2]
        if len({s['day'] for s in S2}) < 6: print('   %-26s only %d days' % (tag, len({s['day'] for s in S2}))); continue
        Z = [(np.vstack([np.log(s['v']), np.log(s['v'] / s['low']), pace60(s), np.log(s['v']) - a2[k]]), s['b']) for k, s in zip(i2, S2)]; w = callers((Z, [s['n'] for s in S2], [s['day'] for s in S2], [[0], [1], [2], [3]])); looked += 4; print('   %-26s %3d dips, %2d days | that day\'s line %+.2f, its own pace %+.2f, its own lowest %+.2f, the beat alone (one line for all days) %+.2f' % (tag, len(S2), len({s['day'] for s in S2}), w[3], w[2], w[1], w[0]))
    print('\nthings looked at: %d' % looked)
if mode == 'dial':
    g = np.random.default_rng(9); S = [s for s in BA()['dips']() if np.median(s['v'][8:30]) >= 1.25 * s['low']]; d = np.array([s['day'] for s in S]); U = np.array(sorted(set(d))); Y = {'start': np.array([STA(s) for s in S]), 'lowest': np.array([LOW(s) for s in S]), 'release': np.array([REL(s) for s in S])}; looked = 0; M = {k: votes(v, d) for k, v in Y.items()}; se = seasons(U)
    print('ONE DIAL A DAY? Dips let in by their start alone (x1.25 above the lowest): %d on %d days, %d moods. Do the day\'s start, bottom and release move together?' % (len(S), len(U), se[-1] + 1))
    for a, b in (('start', 'release'), ('lowest', 'release'), ('start', 'lowest')): r = bymood(M[a], M[b], U, g); looked += 1; print('   the day\'s %-7s and %-7s: rank %+.2f (%.4f, moods handed round)' % (a, b, r[0], r[1]))
    C = np.corrcoef(np.array([M[k] for k in Y])); e, V = np.linalg.eigh(C); sp = {k: parts(v, d) for k, v in Y.items()}; print('   one number a day carries %.0f of 100 of how the three move from day to day (nothing shared would be 33)' % (100 * e[-1] / e.sum())); looked += 1
    m = np.mean([M[k] - np.median(M[k]) for k in Y], 0)
    for k in Y: a1, b1, n1 = parts(Y[k] - (np.mean([M[q] - np.median(M[q]) for q in Y if q != k], 0))[np.searchsorted(U, d)], d); looked += 1; print('   %-8s from day to day x%.2f; with the middle of the other two taken out x%.2f' % (k, np.exp(sp[k][1]), np.exp(b1)))
    Q = {}
    for s in BA()['stretches']():
        if not s['deep']: Q.setdefault(s['day'], []).append(np.median(s['v']))
    rest = {u: np.log(np.median(v)) for u, v in Q.items()}; K = constants(stretches(), curve(stretches()), 2); X = swinglight(); lt = bandlight(0); print('\nWHAT SETS THE DAY\'S RELEASE? One vote a day, chance with moods handed round')
    R = dict(zip(U, M['release'])); st = dict(zip(U, M['start'])); lo = dict(zip(U, M['lowest'])); l0, l1, pc = {}, {}, {}
    x, dd, q = table_what('throwers')
    for u in sorted(set(dd)): l0[u] = np.median(q['light0'][dd == u]); pc[u] = np.median(q['parcel0'][dd == u]); l1[u] = np.median(q['light'][dd == u])
    for nm, D in (('the day\'s start beat', st), ('the day\'s lowest beat', lo), ('the beat of its quiet stretches', rest), ('its light at the start', l0), ('its light inside the dips', l1), ('its light a beat at the start', pc), ('the all-sky monitor\'s light', sky()), ('its refill constant', K)):
        u, a, b = meet(R, D); r = bymood(a, b, u, g); looked += 1; res = a - np.array([st[x] for x in u]) * np.polyfit([st[x] for x in u], a, 1)[0]; r2 = bymood(res, b, u, g); looked += 1; print('   %-34s rank %+.2f (%.4f) on %3d days, to the %+.2f | with the start beat out %+.2f (%.4f)' % (nm, r[0], r[1], len(u), np.polyfit(b, a, 1)[0], r2[0], r2[1]))
    print('\nthings looked at: %d' % looked)
if mode == 'keep':
    Fl = {'__file__': H + '/flicker_fit3.py'}; exec(compile(open(H + '/flicker_fit3.py').read(), 'fit3', 'exec'), Fl); T2 = open(H + '/flicker_fit2.py').read(); Fl2 = {'__file__': H + '/flicker_fit2.py'}; exec(compile(T2, 'fit2', 'exec'), Fl2); ci = Fl.get('ci') or Fl2['ci']; g = np.random.default_rng(10)
    S = [s for s in BA()['dips']() if np.median(s['v'][8:30]) >= 1.25 * s['low']]; d = np.array([s['day'] for s in S]); U = np.array(sorted(set(d)), float); K = constants(stretches(), curve(stretches()), 3); looked = 0
    print('HOW LONG THE HOLE KEEPS ITS OWN SETTINGS: a walk that forgets in T days, fitted to the day series on the real dates. No coverage on this schedule: interval not proven. Beside: the same values handed round the days')
    for nm, u, y, e in [(k, U, votes([f(s) for s in S], d), np.array([max(np.std([f(s) for s, x in zip(S, d) if x == q], ddof=1), .05) / np.sqrt((d == q).sum()) if (d == q).sum() > 1 else .1 for q in U])) for k, f in (('release beat', REL), ('start beat', STA), ('lowest beat', LOW))] + [('refill constant', np.array(sorted(K), float), np.array([K[q] for q in sorted(K)]), np.full(len(K), .12))]:
        r = [10 ** x for x in ci(Fl['like'](u, y - y.mean(), e))]; z = [10 ** ci(Fl['like'](u, (lambda q: q - q.mean())(g.permutation(y)), e))[0] for _ in range(6)]; looked += 1; print('   %-16s %3d days: T = %.0f days (%.0f to %.0f) | handed round: %s' % (nm, len(u), *r, ', '.join('%.1f' % x for x in z)))
    print('\nthings looked at: %d' % looked)
def hardness(s, base): return np.log(s['L'][3] / s['L'][1]) - base[s['ep']]
def quietbase():
    None
    Q = [(s['ep'], s['day'], np.median(np.log(s['L'][3] / s['L'][1])), np.median(np.log(s['L'][0]))) for s in BA()['stretches']() if s['low'] >= 5.5 and np.isfinite(s['L']).all() and (s['L'] > 0).all()]; E = sorted({q[0] for q in Q})
    pick = lambda e, k: float(np.median(votes([q[k] for q in Q if q[0] == e], [q[1] for q in Q if q[0] == e]))); return {e: pick(e, 2) for e in E}, {e: pick(e, 3) for e in E}, {e: len({q[1] for q in Q if q[0] == e}) for e in E}
if mode == 'hard':
    g = np.random.default_rng(12); hb, lb, nq = quietbase(); S0 = [s for s in BA()['dips']() if s['ep'] in hb and np.isfinite(s['L']).all() and (s['L'] > 0).all()]; looked = 0; print('HARDNESS (hard light over soft) AS A CALLER OF THE RELEASE. Each setting\'s middle comes from its quiet stretches: ' + ', '.join('setting %d on %d days' % (e, nq[e]) for e in sorted(nq)))
    H_ = lambda s: hardness(s, hb); LI = lambda s: np.log(s['L'][0]) - lb[s['ep']]; endof = lambda f: (lambda s: float(np.median(f(s)[-25:-10]))); T = (('the beat', lambda s: np.log(s['v'])), ('hardness', H_), ('all light', LI))
    print('\nHOW ALIKE FROM DAY TO DAY AT THE RELEASE, against random moments of the same climbs (300 sets), and inside single days')
    for tag, S in (('first 104 pointings', [s for s in S0 if not s['new']]), ('new ones', [s for s in S0 if s['new']]), ('all', S0)):
        d = np.array([s['day'] for s in S]); far = [max(s['b'] + 20, 40) for s in S]
        for nm, f in T:
            v = np.array([endof(f)(s) for s in S]); X = [f(s) for s in S]; sd = lambda y: float(np.std(votes(y, d), ddof=1)); R = []; I = []
            for _ in range(300): r = np.array([np.median(x[k - 7:k + 8]) for x, k in zip(X, [int(g.integers(a, max(len(x) - 10, a + 1))) for a, x in zip(far, X)])]); R.append(sd(r)); I.append(np.exp(parts(r, d)[0]))
            a, b, n = parts(v, d); looked += 2; print('   %-20s %-10s %3d dips, %3d days | release x%.2f, random moments x%.2f, as tight %.3f | inside a day x%.2f, random moments x%.2f, as tight %.3f (%d days)' % (tag, nm, len(S), len(set(d)), np.exp(sd(v)), np.exp(np.median(R)), np.mean(np.array(R) <= sd(v)), np.exp(a), np.median(I), np.mean(np.array(I) <= np.exp(a)), n))
    def race(S, tag, C, both):
        global looked
        Z = [(np.vstack([c[i] for c in C.values()]), s['b']) for i, s in enumerate(S)]; d = [s['day'] for s in S]; e = [s['n'] for s in S]; K = list(C); W = worth((Z, e, d, [[k] for k in range(len(K))] + [[K.index(a), K.index(b)] for a, b in both])); w, md = [float(x.mean()) for x in W], [float(np.median(x)) for x in W]; fl = np.array([callers((Z, [int(g.integers(s['b'] + 45, max(s['n'], s['b'] + 46))) for s in S], d, [[k] for k in range(len(K))])) for _ in range(8)]); looked += len(w)
        print('\n%s: %d dips, %d days' % (tag, len(S), len(set(d)))); [print('      %-52s %+.2f, middle day %+.2f | best of 8 sets of random moments %+.2f' % (K[k], w[k], md[k], fl[:, k].max())) for k in np.argsort(-np.array(w[:len(K)]))]; print('      ' + ' | '.join('%s with %s %+.2f' % (a, b, w[len(K) + i]) for i, (a, b) in enumerate(both)))
    base = lambda S: {'the beat': [np.log(s['v']) for s in S], 'hardness': [H_(s) for s in S], 'all light': [LI(s) for s in S], 'beat over its lowest': [np.log(s['v'] / s['low']) for s in S], 'hardness over its value at the bottom': [H_(s) - np.median(H_(s)[max(s['b'] - 7, 0):s['b'] + 8]) for s in S]}
    print('\nWORTH AS A CALLER on days not fitted, log odds over a steady rate')
    for tag, S in (('ONE LINE FOR ALL DAYS, first 104 pointings', [s for s in S0 if not s['new']]), ('ONE LINE FOR ALL DAYS, new ones', [s for s in S0 if s['new']]), ('ONE LINE FOR ALL DAYS, whole record', S0)): race(S, tag, base(S), [('the beat', 'hardness'), ('the beat', 'all light')])
    for near, tag in ((None, 'THE DAY\'S OWN LINE, from its other dips'), (NEAR, 'ANOTHER DAY\'S LINE, 0.75 to 3.5 days off by the clock')):
        a, h, l = others(S0, REL, near), others(S0, endof(H_), near), others(S0, endof(LI), near); i = np.flatnonzero(np.isfinite(a)); S = [S0[k] for k in i]; C = base(S); C.update({'beat over that line': [np.log(s['v']) - a[k] for k, s in zip(i, S)], 'hardness over that line': [H_(s) - h[k] for k, s in zip(i, S)], 'all light over that line': [LI(s) - l[k] for k, s in zip(i, S)]}); race(S, tag, C, [('beat over that line', 'hardness over that line'), ('beat over that line', 'all light over that line')])
    print('\nthings looked at: %d' % looked)
