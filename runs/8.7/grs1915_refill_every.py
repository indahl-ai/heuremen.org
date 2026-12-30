# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

None
import functools, os, sys, warnings; warnings.filterwarnings('ignore')
os.environ.setdefault('OMP_NUM_THREADS', '1')
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from scipy.optimize import minimize
H = os.path.dirname(os.path.abspath(__file__)); mode = sys.argv[1] if __name__ == '__main__' and len(sys.argv) > 1 else ''; CORES = int(sys.argv[2]) if __name__ == '__main__' and len(sys.argv) > 2 else 4
def lib(f): a = sys.argv; sys.argv = ['x', 'none', '']; N = {'__file__': H + '/' + f, '__name__': 'x'}; exec(compile(open(H + '/' + f).read(), f, 'exec'), N); sys.argv = a; return N
@functools.lru_cache(None)
def EV(): return lib('grs1915_every.py')
FLOOR, RUNG, DEEP = 51, 1.55, 5.5
G = (('every depth', 0, 99), ('sank under 4', 0, 4), ('sank to 4 to 5.5', 4, 5.5), ('stayed over 5.5', 5.5, 99))
@functools.lru_cache(None)
def table():
    None
    P, A, _ = EV()['LI']()['whole'](); O = {k: [] for k in ('day', 'run', 'W', 'a', 'n', 'low', 'mid', 'mid44', 'low44', 'share', 'bright', 'start', 'end', 'off', 'new', 'rel', 'sta', 'ep', 'q10', 'third', 'rel5', 'ave')}; names = []; from_ = lib('grs1915_split.py')['GAIN']
    for r, q in enumerate(EV()['every']()):
        F = A['F'][q['at']:q['at'] + q['b'] - q['a']].astype(float); K = {a: j for a, j, _ in (EV()['quiet'](F) if len(F) >= 60 else [])}
        for s in q['stretch']:
            w = s['row']; a = s['t0'] - q['a']; nu = (A['nu'][slice(*s['track'])] if s['bright'] else A['s_nu'][w['nu_at']:w['nu_at'] + w['sec']]).astype(float); m = np.convolve(np.pad(nu, 7, mode='edge'), np.ones(15) / 15, 'valid'); j = next((K[k] for k in range(a - 3, a + 4) if k in K), None)
            for k, v in dict(day=q['day'], run=r, W=q['b'] - q['a'], a=a, n=s['length'], low=s['pitch'], mid=np.median(nu), mid44=np.median(nu[5:44]), low44=m[5:44].min(), share=w['sure'], bright=s['bright'], start=s['start'], end=s['end'], off=(j - a - s['length']) if j is not None and s['end'] else np.nan, new=q['fold'] == 'all/', rel=np.median(nu[-25:-10]) if s['end'] and len(nu) >= 40 else np.nan, sta=np.median(nu[8:30]) if s['start'] and len(nu) >= 40 else np.nan, ep=np.searchsorted(from_, q['tt']), ave=nu.mean(), rel5=np.median(nu[-15:-5]) if s['end'] and len(nu) >= 40 else np.nan, q10=np.quantile(nu, .1), third=np.median(np.sort(nu)[:max(len(nu) // 3, 1)])).items(): O[k].append(v)
            names.append('%s@%d%s' % (q['obs'], s['t0'], 'b' if s['bright'] else ''))
    T = {k: np.array(v, float) for k, v in O.items()}; T['off'] = np.where(np.isfinite(T['off']), T['off'], np.where(T['end'] == 1, np.nanmedian(T['off']), 0.)); T['stand'] = T['share'] >= EV()['STANDS']
    T['name'] = np.array(names); return T
def groups(d): i = np.argsort(d, kind='stable'); return np.split(i, np.unique(d[i], return_index=True)[1][1:])
def cutway(x, y, d):
    None
    u, i, c = np.unique(d, return_inverse=True, return_counts=True); o = c[i] > 1; x, y, i, c = x[o], y[o], i[o], c[i][o]; m = lambda v: v - (np.bincount(i, v) / np.maximum(np.bincount(i), 1))[i]; x, y = m(x), m(y); w = 1 / (c - 1.); return -(w * x * y).sum() / (w * x * x).sum() if len(x) > 3 else np.nan
GRID = np.arange(-2., 9.01, .125)
def curves(x, y, e, c, d, grid=GRID):
    None
    O = []
    for i in groups(d):
        if len(i) < 2 or not c[i].any(): continue
        X, Y, E, C = x[i], y[i], e[i], c[i]; r, z = Y + grid[:, None] * X, E + grid[:, None] * X; M = (r[:, None, :] >= r[:, C][:, :, None] - 1e-12) & (z[:, None, :] <= r[:, C][:, :, None] + 1e-12); O.append((X[C] - (M @ X) / M.sum(2)).sum(1) / len(i))
    return np.array(O) if O else np.zeros((1, len(grid)))
def zero(s, grid=GRID):
    None
    j = np.flatnonzero(s[:-1] * s[1:] < 0)
    if not len(j): return np.nan
    j = j[np.argmax(abs(s[j]) + abs(s[j + 1]))]; return float(grid[j] + (grid[j + 1] - grid[j]) * s[j] / (s[j] - s[j + 1]))
def unbent(x, y, e, c, d, grid=GRID): return zero(curves(x, y, e, c, d, grid).sum(0), grid)
def around(x, y, e, c, d, g, n=1000, grid=GRID):
    None
    S = curves(x, y, e, c, d, grid); return (zero(S.sum(0), grid), *np.nanquantile([zero(S[g.integers(0, len(S), len(S))].sum(0), grid) for _ in range(n)], [.025, .975]))
def pick(T, silent=False): return ((T['stand'] == 1) | silent) & (T['start'] == 1) & (T['low'] > RUNG)
def both(T, k, beat='low', by='low'):
    None
    y = np.log(T['n']); x = np.log(T[beat]); e = np.minimum(np.log(np.maximum(FLOOR - T['off'], 5)), y); o = []
    for nm, lo, hi in G: z = k & (T[by] >= lo) & (T[by] < hi) & np.isfinite(x); w = z & (T['end'] == 1) & (T['n'] >= 60) & (T['bright'] == 0); o.append((cutway(x[w], y[w], T['day'][w]), unbent(x[z], y[z], e[z], T['end'][z] == 1, T['day'][z]), int(z.sum()), int((z & (T['end'] == 0)).sum())))
    return o
def cell(T, z, beat='low'): y = np.log(T['n'][z]); b = T[beat][z]; return b, y, np.minimum(np.log(np.maximum(FLOOR - T['off'][z], 5)), y), T['end'][z] == 1, T['day'][z]
def spread(a):
    None
    lo, hi, half, seed = a; T = table(); g = np.random.default_rng(seed); z = pick(T) & (T['low'] >= lo) & (T['low'] < hi) & ((T['new'] == half) if half is not None else True); b, y, e, c, d = cell(T, z); return around(np.log(b), y, e, c, d, g), around(b, y, e, c, d, g, grid=GRID / 5)
def ledger(T):
    k = pick(T); ap = {}
    for i in np.flatnonzero(~k): why = 'silent, no beat to set it by' if not T['stand'][i] else 'start not seen' if not T['start'][i] else "on the tracker's lowest rung"; ap.setdefault(why, {})[T['name'][i]] = '%d s%s, tracked %.1f a second' % (T['n'][i], '' if T['start'][i] and T['end'][i] else ' or more', T['low'][i])
    EV()['ledger']('GRS 1915+105 refill, every stretch', list(T['name']), list(T['name'][k]), ap, show=False); return k
if mode == 'read':
    T = table(); k = ledger(T); looked = 0; print('THE REFILL, length = the day\'s own K x lowest beat to the -p. CUT is the first way (whole, 60 s or more, not bright); UNBENT has every standing stretch whose start was seen, %d of them, %d running off the pointing. The rival\'s claim, from its disk model\'s radius: 2.33' % (k.sum(), (k & (T['end'] == 0)).sum()))
    J = [(lo, hi, h, 10 * i + j) for i, (_, lo, hi) in enumerate(G) for j, h in enumerate((None, 0, 1))]
    with ProcessPoolExecutor(CORES) as p: B = dict(zip([a[:3] for a in J], p.map(spread, J)))
    R = {None: both(T, k), 0: both(T, k & (T['new'] == 0)), 1: both(T, k & (T['new'] == 1))}
    for i, (nm, lo, hi) in enumerate(G): f = lambda h: '%.2f [%.2f, %.2f]' % B[lo, hi, h][0]; looked += 4; print('   %-18s UNBENT %s on %d, %d cut off | first pointings %s, new %s | CUT %.2f' % (nm, f(None), R[None][i][2], R[None][i][3], f(0), f(1), R[None][i][0]))
    print('   ranges: whole days redrawn 1,000 times, not proven')
    print('\nWHAT SHAPE? A power law keeps one p at every depth; a law of equal steps keeps one factor for each beat a second it sinks')
    for i, (nm, lo, hi) in enumerate(G): f = lambda h: 'x%.2f [x%.2f, x%.2f]' % tuple(np.exp(B[lo, hi, h][1])); looked += 3; print('   %-18s longer for each beat a second lower: %s | first pointings %s, new %s' % (nm, f(None), f(0), f(1)))
    print('\nTHE SAME BY OTHER RULERS OF THE BEAT (a longer stretch has more seconds to find a low one in, so the lowest beat alone could build a law): cut way, unbent way')
    for nm, b in (('the lowest beat', 'low'), ('the middle beat of the whole stretch', 'mid'), ('the lowest of its first 44 s only', 'low44'), ('the middle of its first 44 s', 'mid44')): r = both(T, k, b); looked += 8; print('   %-40s %s' % (nm, ' | '.join('%s %.2f, %s' % (g[0], v[0], '%.2f' % v[1] if np.isfinite(v[1]) else 'past 9') for g, v in zip(G, r))))
    a = both(T, pick(T, True)); looked += 4; print('\nWITH THE SILENT STRETCHES IN, at the number the tracker makes of counting noise: ' + ' | '.join('%s %.2f, %.2f (%d)' % (g[0], *v[:3]) for g, v in zip(G, a))); print('\nthings looked at: %d' % looked)
LAWS = ('no law', 2.33, 3., 4., (1.2, 4.5), 'equal steps, .45', 'equal steps, .6', 'equal steps, .75', 'scatter in the beat, 2.33', 'scatter in the beat, 4')
@functools.lru_cache(None)
def leftovers():
    None
    T = table(); w = pick(T) & (T['end'] == 1); r = np.log(T['n']) + .62 * T['low']; z = np.full(len(r), np.nan)
    for i in groups(T['day'][w]):
        i = np.flatnonzero(w)[i]
        if len(i) > 2: z[i] = (r[i] - np.median(r[i])) * np.sqrt(len(i) / (len(i) - 1))
    return [z[np.isfinite(z) & (T['low'] >= lo) & (T['low'] < hi)] for lo, hi in ((4, DEEP), (DEEP, 99))]
def made(T, k, law, g, sd=.3, left=None, wander=.045):
    None
    i = np.flatnonzero(k); d = T['day'][i]; U, at = np.unique(d, return_inverse=True); x = np.log(T['low'][i]); mid = np.array([np.median(x[at == u]) for u in range(len(U))])[at]; hi = x >= np.log(DEEP); x = np.where(hi & (left is None), mid + .8 * (x - mid), x); K = np.log(110) + g.normal(0, sd, len(U))[at]; A, B = leftovers(); e = left(i) if left else np.where(hi, g.choice(B, len(i)), np.where(x >= np.log(4), g.choice(A, len(i)), g.normal(0, .5, len(i)))); c, q = np.log(6.), np.log(4.); true = x
    if law == 'no law': L = K + e
    elif callable(law): L = K - np.log(110) + e + law(np.exp(x), i)
    elif isinstance(law, tuple): L = K + e - np.where(x < q, law[0] * (x - q) + law[1] * (q - c), law[1] * (x - c))
    elif isinstance(law, str) and law[:5] == 'equal': L = K + e - float(law.split(', ')[1]) * (np.exp(x) - 6)
    elif isinstance(law, str): p = float(law.split(', ')[1]); true = x + e / p; L = K - p * (x - c)
    else: L = K + e - law * (x - c)
    L = np.exp(np.minimum(L, 12)); room = T['W'][i] - T['a'][i] - 30; end = L < room; n = np.where(end, L, np.maximum(T['W'][i] - T['a'][i], 1)); pool = T['off'][k & (T['end'] == 1) & (T['n'] < 200)]; off = np.where(end, g.choice(pool, len(i)), 0.); mark = n + off >= FLOOR - 1
    dip = true < np.log(DEEP); run = np.clip(n / (.3 * L), 0, 1); full = np.exp(true); first = full * np.where(dip, 1.6, 1.); seen = np.where(end | ~dip, full, first * (full / first) ** run); draws = np.maximum(n / 15 * np.where(dip, .2, 1.), 1).astype(int); low = seen * np.exp(wander * np.array([g.normal(size=m).min() + 1.16 for m in np.minimum(draws, 400)]))
    Z = dict(T); m = i[mark]; k2 = np.zeros(len(k), bool); k2[m] = True
    for nm, v in (('low', low), ('n', n), ('end', end.astype(float)), ('off', off)): y = T[nm].copy(); y[i] = v; Z[nm] = y
    k2 &= Z['low'] > RUNG; return Z, k2
def world(a):
    None
    law, seed = a; g = np.random.default_rng(seed); T = table(); Z, k2 = made(T, pick(T), law, g); r = both(Z, k2); st = [unbent(*cell(Z, k2 & (Z['low'] >= lo) & (Z['low'] < hi)), GRID / 5) for _, lo, hi in G]; w = k2 & (Z['end'] == 1) & (Z['low'] >= DEEP); sp = [np.std(np.log(Z['low'][w][j])) for j in groups(Z['day'][w]) if len(j) > 4]; return law, [(v[0], v[1], np.exp(w)) for v, w in zip(r, st)], int(k2.sum()), int((k2 & (Z['end'] == 0)).sum()), float(np.median(sp))
if mode == 'plant':
    T = table(); k = ledger(T); n = 24
    with ProcessPoolExecutor(CORES) as p: Q = list(p.map(world, [(l, 100 * i + s) for i, l in enumerate(LAWS) for s in range(n)], chunksize=4))
    w = k & (T['end'] == 1) & (T['low'] >= DEEP); print('PLANTED REFILLS, %d sets a law, with the hole\'s own leftover scatter: the middle set (90 in 100 of them between) | the hole read the same ways at the foot. Beats over 5.5 spread inside a day by %.3f in the plants, %.3f in the hole' % (n, np.median([q[4] for q in Q]), np.median([np.std(np.log(T['low'][w][j])) for j in groups(T['day'][w]) if len(j) > 4])))
    for l in LAWS:
        r = [q for q in Q if q[0] == l]; v = np.array([q[1] for q in r]); print('   %-28s stretches %4.0f, cut off %3.0f' % (l if isinstance(l, str) else 'p = %g' % l if not isinstance(l, tuple) else 'p = %g under 4, %g over' % l, np.median([q[2] for q in r]), np.median([q[3] for q in r])))
        for i, g in enumerate(G): print('        %-18s CUT %5.2f (%.2f to %.2f) | UNBENT %5.2f (%.2f to %.2f) | for each beat a second lower x%.2f (x%.2f to x%.2f)' % (g[0], *[f(v[:, i, q]) for q in range(3) for f in (np.nanmedian, lambda t: np.nanquantile(t, .05), lambda t: np.nanquantile(t, .95))]))
    r = both(T, k); print('   THE HOLE'); [print('        %-18s CUT %5.2f | UNBENT %5.2f | for each beat a second lower x%.2f' % (g[0], *v[:2], np.exp(unbent(*cell(T, k & (T['low'] >= g[1]) & (T['low'] < g[2])), GRID / 5)))) for g, v in zip(G, r)]; print('\nplanted sets read: %d' % len(Q))
if mode == 'apart':
    T = table(); k = pick(T); looked = 0; y, x = np.log(T['n']), np.log(T['low']); p = both(T, k)[0][1]; res = y + p * x; base = {u: np.median(res[k & (T['day'] == u) & (T['end'] == 1)]) for u in np.unique(T['day'][k & (T['end'] == 1)])}; lev = np.array([base.get(u, np.nan) for u in T['day']]); z = res - lev
    print('WHAT THE OLD DOOR LEFT OUT, each kind by itself: how many, days, middle length, middle lowest beat, and its length over what its own day\'s line (power %.2f, every whole standing one) says for its beat' % p); old = k & (T['end'] == 1) & (T['n'] >= 60) & (T['bright'] == 0)
    for nm, m in (('in the old door', old), ('short, under 60 s', k & (T['end'] == 1) & (T['n'] < 60)), ('bright, 60 s or more', k & (T['end'] == 1) & (T['n'] >= 60) & (T['bright'] == 1)), ('ran off the end, start seen', k & (T['end'] == 0)), ('start not seen, end seen', (T['stand'] == 1) & (T['start'] == 0) & (T['end'] == 1)), ('neither end seen', (T['stand'] == 1) & (T['start'] == 0) & (T['end'] == 0)), ('silent, whole', (T['stand'] == 0) & (T['start'] == 1) & (T['end'] == 1)), ('silent, an end not seen', (T['stand'] == 0) & ((T['start'] == 0) | (T['end'] == 0)))):
        looked += 1; q = z[m & np.isfinite(z)]; print('   %-28s %4d on %3d days | %4.0f s | %4.1f a second | x%.2f of its day\'s line, half between x%.2f and x%.2f (%d with a line)' % (nm, m.sum(), len(set(T['day'][m])), np.median(T['n'][m]), np.median(T['low'][m]), *np.exp(np.quantile(q, [.5, .25, .75])), len(q)))
    print('\nHOW MANY WERE SEEN WHOLE, by depth, standing ones');
    for nm, lo, hi in G: m = (T['stand'] == 1) & (T['low'] >= lo) & (T['low'] < hi); looked += 1; print('   %-18s %4d: whole %4d, ran off the end %3d, already running at the start %3d, both %3d' % (nm, m.sum(), *[(m & (T['start'] == a) & (T['end'] == b)).sum() for a, b in ((1, 1), (1, 0), (0, 1), (0, 0))]))
    print('\nthings looked at: %d' % looked)

SLOWDAY, STEPS = 3.5, np.arange(-6, 6.01, .5)
NINE = {'10408-01-01-01': 1, '10408-01-10-00': 2, '10408-01-38-00': 1, '10408-01-44-00': 2, '20402-01-01-00': 2, '20402-01-28-00': 2, '20402-01-33-00': 1, '20402-01-35-00': 1, '20402-01-59-00': 1}
def tied(X, y, lo, cut, d, shape, inside=False):
    None
    i = np.argsort(d, kind='stable'); X = np.asarray(X, float).reshape(len(y), -1)[i]; y, lo, cut, sh = y[i], lo[i], cut[i], shape[i]; U, st, k = np.unique(d[i], return_index=True, return_inverse=True); m = np.bincount(k); mean = lambda v: (np.bincount(k, v) / m)[k]
    if inside: B = np.column_stack([mean(c) for c in X.T]); X = np.column_stack([X - B, B])
    mid = X.mean(0); W = X - mid; q = X.shape[1]; whole = np.bincount(k, (~cut).astype(float)); C = np.column_stack([np.ones(len(y)), W]); b = np.linalg.lstsq(C[~cut], y[~cut], rcond=None)[0]; e = y - C @ b
    at = np.where(whole > 0, np.bincount(k, np.where(cut, 0., e)) / (whole + .5), .3); wide = .35 / np.sqrt(np.maximum(whole, .5)); p = np.r_[b, np.log(.5), np.log(.12), 0.]; F = None
    for _ in range(8):
        t = at + wide * STEPS[:, None]; tk = t[:, k]
        def cost(p):
            mu = p[0] + W @ p[1:1 + q] + tk; s = np.exp(p[-2] + p[-1] * sh); z = (y - mu) / s; z0 = (lo - mu) / s; e = np.exp(-abs(z)); e0 = np.exp(-abs(z0)); f1 = np.log1p(e); l = np.where(cut, -f1 - np.maximum(z, 0), -2 * f1 - abs(z) - np.log(s)) + np.log1p(e0) + np.maximum(z0, 0); u = t / np.exp(p[-3]); L = np.add.reduceat(l, st, 1) - .5 * u * u - p[-3] + np.log(wide * .5) - .9189385; top = L.max(0); E = np.exp(L - top); f = E.sum(0); w = E / f; wk = w[:, k]; a = np.where(z > 0, 1, e) / (1 + e); c = np.where(z0 > 0, 1, e0) / (1 + e0)
            one = np.where(cut, -a, 1 - 2 * a); dm = -(one + c) / s * wk; r = dm.sum(0); v = ((-(one * z + c * z0) - (~cut)) * wk).sum(0); cost.day, cost.w = 2 * (top + np.log(f)), w; return -float(cost.day.sum() / 2), -np.r_[r.sum(), W.T @ r, (w * (u * u - 1)).sum(), v.sum(), (v * sh).sum()]
        r = minimize(cost, p, jac=True, method='L-BFGS-B', bounds=[(-15, 25)] + [(-60, 60)] * q + [(-6, 2), (-5, 1), (-6, 6)], options=dict(maxiter=500, maxfun=800, ftol=1e-12, gtol=1e-5)); p = r.x; cost(p); a2 = (cost.w * t).sum(0); wide = np.clip(np.sqrt((cost.w * (t - a2) ** 2).sum(0)), .01, None); at = a2; done = F is not None and abs(F - r.fun) < 1e-3; F = r.fun
        if done: break
    return -2 * F, p[1:1 + q], dict(level=p[0] - p[1:1 + q] @ mid, days=np.exp(p[-3]), one=np.exp(p[-2]) * 1.814, lean=p[-1]), cost.day, at, U
@functools.lru_cache(None)
def own():
    None
    T = dict(table()); released(T); return T
def released(T):
    d = T['day']; o = (T['stand'] == 1) & np.isfinite(T['rel']); R = {u: np.median(T['rel'][o & (d == u)]) for u in np.unique(d[o])}; T['R'] = np.array([R.get(u, np.nan) for u in d]); T['sank'] = T['R'] - T['low']
def fits(T): return pick(T) & (T['R'] >= SLOWDAY)
def row(T, k, door=FLOOR): y = np.log(T['n'][k]); return y, np.minimum(np.log(np.maximum(door - (T['off'][k] if door == FLOOR else 0), 5)), y), T['end'][k] == 0, T['day'][k], np.clip(T['sank'][k] / 4, 0, 1.2)
def moods(U): s = np.r_[0, np.cumsum(np.diff(U) > 30)]; return [np.flatnonzero(s == j) for j in range(s[-1] + 1)]
def best(G, D, U, seed=0, n=2000):
    None
    I = moods(U); M = np.array([D[:, i].sum(1) for i in I]).T; g = np.random.default_rng(seed); W = np.array([np.bincount(g.integers(0, len(I), len(I)), minlength=len(I)) for _ in range(n)])
    def top(v): j = int(np.clip(v.argmax(), 1, len(G) - 2)); a, b, c = v[j - 1:j + 2]; return G[j] + (G[1] - G[0]) * float(np.clip(.5 * (a - c) / min(a - 2 * b + c, -1e-9), -1, 1))
    return top(D.sum(1)), *np.quantile([top(M @ w) for w in W], [.025, .975])
LAW = {'no law': lambda T, k: np.zeros((k.sum(), 0)), 'the rival\'s: beat to the -2.33': None, 'one power of the beat': lambda T, k: np.log(T['low'][k]), 'one power of its share of the day\'s beat': lambda T, k: np.log(T['low'][k] / T['R'][k]), 'one step for each beat a second': lambda T, k: T['low'][k], 'one step for each share of the day\'s beat': lambda T, k: T['low'][k] / T['R'][k], 'ONE STEP FOR EACH BEAT IT SANK': lambda T, k: -T['sank'][k]}
def law(T, k, nm, door=FLOOR, width=None):
    y, lo, c, d, sh = row(T, k, door); sh = WIDTHS[width](T, k) if width else sh
    if nm[:9] == 'the rival': x = 2.33 * np.log(T['low'][k]); return tied(np.zeros((len(y), 0)), y + x, lo + x, c, d, sh)
    return tied(LAW[nm](T, k), y, lo, c, d, sh)
WIDTHS = {'nothing, one width for all': lambda T, k: np.zeros(k.sum()), 'the lowest beat alone': lambda T, k: np.clip((8 - T['low'][k]) / 4, 0, 1.5), 'its share of the day\'s beat': lambda T, k: np.clip(1 - T['low'][k] / T['R'][k], 0, 1), 'the day\'s beat': lambda T, k: np.clip((T['R'][k] - 6) / 4, -1, 1.5)}
ZEROS = {'release beats, 25 to 10 s before the end': ('rel', None), 'release beats, 15 to 5 s before the end': ('rel5', None), 'start beats, seconds 8 to 30': ('sta', None), 'middle beats': ('mid', None), 'release beats, the shallow ones only': ('rel', False), 'release beats, the deep ones only': ('rel', True)}
TICKED = ('no law', 'one power of the beat', 'one step for each beat a second', 'one step for each share of the day\'s beat', 'ONE STEP FOR EACH BEAT IT SANK')
def daybeat(T, col, deep):
    None
    d = T['day']; o = (T['stand'] == 1) & np.isfinite(T[col]) & (True if deep is None else (T['sank'] >= 1.5) == deep); R = {u: np.median(T[col][o & (d == u)]) for u in np.unique(d[o])}; return np.array([R.get(u, np.nan) for u in d])
CURVE = np.array([-9, 0, .25, .5, .75, 1, 1.25, 1.5, 1.75, 2, 2.5, 3, 3.5, 4, 4.5, 5, 5.5, 6, 99]); CS, QS, SS = np.arange(.5, 1.51, .125), np.arange(.5, 1.51, .125), np.arange(0., .91, .1)
def cuts(T):
    None
    k = fits(T); R, s, d = T['R'], T['sank'], T['day']; return {'every stretch': k, 'first pointings': k & (T['new'] == 0), 'new pointings': k & (T['new'] == 1), 'up to 1997': k & (d < 50814), '1998 to 2001': k & (d >= 50814) & (d < 52275), '2002 on': k & (d >= 52275), 'days that let go under 6 a second': k & (R < 6), 'at 6 to 7.5': k & (R >= 6) & (R < 7.5), 'at 7.5 to 9': k & (R >= 7.5) & (R < 9), 'at 9 or over': k & (R >= 9), 'sank under 1': k & (s < 1), 'sank 1 to 2': k & (s >= 1) & (s < 2), 'sank 2 to 4': k & (s >= 2) & (s < 4), 'sank 4 or more': k & (s >= 4), 'sank 1.5 or more': k & (s >= 1.5), 'sank 2 or more': k & (s >= 2), 'seen whole': k & (T['end'] == 1), 'bright': k & (T['bright'] == 1), 'not bright': k & (T['bright'] == 0), 'days with up to 10': k & np.isin(d, [u for u in np.unique(d[k]) if (d[k] == u).sum() <= 10]), 'days with over 10': k & np.isin(d, [u for u in np.unique(d[k]) if (d[k] == u).sum() > 10]), '100 s or more': k & (T['n'] >= 100)}
DEPTHS = ('sank under 1', 'sank 1 to 2', 'sank 2 to 4', 'sank 4 or more', 'sank 2 or more'); RULERS = {'low': 'its lowest 15 seconds', 'q10': 'the beat a tenth of its seconds sit under', 'third': 'the middle of its lowest third', 'mid': 'its middle beat'}
def other(T, deep): return daybeat(T, 'rel', not deep)
def task(a):
    None
    what, nm = a; T = own(); k = fits(T)
    if what == 'law': return law(T, k, nm)
    if what == 'cut door': w = k & (T['end'] == 1) & (T['n'] >= 60) & (T['bright'] == 0); return law(T, w, nm, 60)
    if what == 'inside': y, lo, c, d, sh = row(T, k); u, i, m = np.unique(d, return_inverse=True, return_counts=True); mean = lambda v: (np.bincount(i, v) / m)[i]; L, R = T['low'][k], T['R'][k]; x = {'a power': np.log(L), 'a step for each share of the day\'s beat': L / R, 'a step for each beat': L, 'a step for each beat, and a bend': np.column_stack([L - 6.5, (L - 6.5) ** 2])}[nm].reshape(len(y), -1); x = np.column_stack([x[:, j] - mean(x[:, j]) for j in range(x.shape[1])]); return tied(np.column_stack([x, np.log(R), mean(L), mean(L) * np.log(R)]), y, lo, c, d, sh)
    if what == 'c': return tied(T['low'][k] - nm * T['R'][k], *row(T, k))
    if what == 'q': s = T['sank'][k]; return tied(np.sign(s) * np.abs(s) ** nm, *row(T, k))
    if what == 'both ways': return tied(-T['sank'][k], *row(T, k), inside=True)
    if what == 'curve': b = np.digitize(T['sank'][k], CURVE) - 1; z = int(np.digitize(.9, CURVE)) - 1; keep = [j for j in range(len(CURVE) - 1) if j != z and (b == j).sum() >= 5]; return (*tied(np.column_stack([(b == j).astype(float) for j in keep]), *row(T, k)), keep, z)
    if what == 'zero': m = cuts(T)['sank 1.5 or more'] if nm else k & (T['sank'] < 1.5); m = m & np.isfinite(R := other(T, nm)); return (*tied(np.column_stack([T['low'][m], R[m]]), *row(T, m)), tied(T['low'][m], *row(T, m))[0], tied(T['low'][m] - R[m], *row(T, m))[0], int(m.sum()))
    if what == 'ticks': y, lo, c, d, sh = row(T, k); b = np.log(T['ave'][k] if nm[0] else T['R'][k]); return tied(LAW[nm[1]](T, k), y + b, lo + b, c, d, sh)
    if what == 'width': return law(T, k, nm[1], width=nm[0])
    if what == 'from': m = k & np.isfinite(daybeat(T, 'rel', True)) & np.isfinite(daybeat(T, 'rel', False)) if nm[1] else k; r = daybeat(T, *ZEROS[nm[0]]); m = m & np.isfinite(r); y, lo, c, d, _ = row(T, m); sh = WIDTHS['the lowest beat alone'](T, m); L, R = T['low'][m], r[m]; return tied(L, y, lo, c, d, sh)[0], tied(L - R, y, lo, c, d, sh), tied(np.column_stack([L, R]), y, lo, c, d, sh), int(m.sum())
    if what == 'depths': m = cuts(T)[nm]; return tied(-T['sank'][m], *row(T, m), inside=True)
    if what == 'ruler': m = k & (T['sank'] < 1) if nm[1] else k; return tied(T[nm[0]][m] - T['R'][m], *row(T, m))
    m = cuts(T)[nm]; y, lo, c, d, sh = row(T, m); s = T['sank'][m]; D = [tied(np.zeros((len(y), 0)), y - v * s, lo - v * s, c, d, sh) for v in SS]; return best(SS, np.array([z[3] for z in D]), D[0][5], n=600), law(T, m, 'one power of the beat')[0], law(T, m, 'ONE STEP FOR EACH BEAT IT SANK'), int(m.sum()), len(np.unique(d)), int(c.sum())
def steps(a): return np.exp(a[2]['level']), -a[1][0]
if mode == 'drop':
    T = own(); k = fits(T); looked = 0; ap = {}
    for i in np.flatnonzero(~k): why = 'silent, no beat to set it by' if not T['stand'][i] else 'start not seen' if not T['start'][i] else "on the tracker's lowest rung" if T['low'][i] <= RUNG else 'a day with no release beat' if not np.isfinite(T['R'][i]) else 'a slow day, releasing under 3.5 a second'; ap.setdefault(why, {})[T['name'][i]] = '%d s%s, tracked %.1f a second' % (T['n'][i], '' if T['start'][i] and T['end'][i] else ' or more', T['low'][i])
    EV()['ledger']('GRS 1915+105, how far it sank', list(T['name']), list(T['name'][k]), ap, show=False)
    J = [('law', n) for n in LAW] + [('cut door', n) for n in LAW] + [('inside', n) for n in ('a power', 'a step for each share of the day\'s beat', 'a step for each beat', 'a step for each beat, and a bend')] + [('c', v) for v in CS] + [('q', v) for v in QS] + [('both ways', 0), ('curve', 0), ('zero', True), ('zero', False)] + [('cuts', n) for n in cuts(T)] + [('depths', n) for n in DEPTHS] + [('ruler', (n, f)) for n in RULERS for f in (0, 1)] + [('width', (w, n)) for w in WIDTHS for n in LAW] + [('from', (n, f)) for n in ZEROS for f in (0, 1) if f or 'only' not in n] + [('ticks', (o, n)) for o in (1, 0) for n in TICKED]
    with ProcessPoolExecutor(CORES) as p: Z = dict(zip(J, p.map(task, J, chunksize=1)))
    a = Z['law', 'ONE STEP FOR EACH BEAT IT SANK']; L0, st = steps(a); r = Z['cuts', 'every stretch'][0]; n0 = Z['law', 'no law'][0]
    print('ONE LAW FOR EVERY DAY. %d stretches on %d days, %d of them running off the pointing: a dip lasts %.0f s x %.2f for each beat a second it sank under the day\'s own release beat (step %.3f [%.3f, %.3f], whole moods redrawn, not proven): twice as long for every %.2f beats a second. Two in three sit within x%.2f of their day\'s line when shallow and x%.2f when they sank 4, and two days in three within x%.2f of the hole\'s' % (k.sum(), len(a[5]), (k & (T['end'] == 0)).sum(), L0, np.exp(st), *r, np.log(2) / st, np.exp(a[2]['one']), np.exp(a[2]['one'] * np.exp(a[2]['lean'])), np.exp(a[2]['days'])))
    print('\nWHICH LAW? One number a law, the same inside a day and from day to day; every day keeps a shift of its own. 2 x log likelihood over no law; in the last column the first way\'s door (whole, 60 s or more, not bright)')
    for n in LAW: z, w = Z['law', n], Z['cut door', n]; looked += 2; print('   %-46s %+7.0f | %-24s days apart x%.2f | cut door %+7.0f%s' % (n, z[0] - n0, 'number %.3f' % -z[1][0] if len(z[1]) else '', np.exp(z[2]['days']), w[0] - Z['cut door', 'no law'][0], ', number %.3f' % -w[1][0] if len(w[1]) else ''))
    z0 = Z['inside', 'a power'][0]; print('   INSIDE THE DAYS ONLY, each day\'s level free: over a power, ' + ' | '.join('%s %+.0f' % (n, Z['inside', n][0] - z0) for _, n in J if _ == 'inside' and n != 'a power')); looked += 4; b = Z['both ways', 0]; looked += 1; print('   the step inside a day %.3f, from day to day %.3f (two steps instead of one: %+.0f)' % (*-b[1], b[0] - a[0]))
    print('   THE SAME WINNER WHATEVER THE SCATTER LEANS ON? Above, its width leans on the drop. Leaning on other things, over no law: ' + '; '.join('%s: ' % w + ', '.join('%s %+.0f' % (n if n != 'the rival\'s: beat to the -2.33' else 'the rival\'s', Z['width', (w, n)][0] - Z['width', (w, 'no law')][0]) for n in LAW if n != 'no law') + ' (its step %.3f, wait %.0f s)' % steps(Z['width', (w, 'ONE STEP FOR EACH BEAT IT SANK')])[::-1] for w in WIDTHS)); looked += len(WIDTHS) * (len(LAW) - 1)
    for o, lab in ((1, 'ITS OWN TICKS'), (0, 'TICKS OF THE DAY\'S RELEASE BEAT')): z = Z['ticks', (o, TICKED[-1])]; looked += len(TICKED) - 1; print('   IN %s: %.0f ticks x %.2f for each beat a second it sank (step %.3f), days apart x%.2f; over no law in seconds, so all three can be set side by side: ' % (lab, np.exp(z[2]['level']), np.exp(-z[1][0]), -z[1][0], np.exp(z[2]['days'])) + ', '.join('%s %+.0f' % (n, Z['ticks', (o, n)][0] - n0) for n in TICKED[1:]) + '; in seconds the drop law reads %+.0f' % (a[0] - n0))
    U = a[5]; c = best(CS, np.array([Z['c', v][3] for v in CS]), U); q = best(QS, np.array([Z['q', v][3] for v in QS]), U); looked += len(CS) + len(QS); print('\nHOW THE DAY\'S BEAT ENTERS: sank = c x the day\'s release beat less the lowest beat. c = %.2f [%.2f, %.2f] (0 = the day does not matter, 1 = counted from its release). And the drop itself enters to the power %.2f [%.2f, %.2f] (1 = every beat a second is the same step). Whole moods redrawn, not proven' % (*c, *q))
    for f, lab in ((True, 'dips that sank 1.5 or more, the day\'s beat read on its shallow ones alone'), (False, 'those that sank under 1.5, the day\'s beat read on its deep ones alone')): z = Z['zero', f]; looked += 3; print('   %-76s %4d: c = %.2f, counted from there %+.0f over the bare beat' % (lab, z[8], -z[1][1] / z[1][0], z[7] - z[6]))
    for f, lab in ((0, 'every stretch'), (1, 'days with both deep and shallow releases')):
        print('   COUNTED FROM WHICH OF THE DAY\'S BEATS (%s, scatter leaning on the lowest beat alone so no zero is favored)? Over the bare beat, c left free, days apart: ' % lab + ' | '.join('%s %+.0f, c %.2f, x%.2f' % (n, z[1][0] - z[0], -z[2][1][1] / z[2][1][0], np.exp(z[1][2]['days'])) for (_, n), z in Z.items() if _ == 'from' and n[1] == f for n in (n[0],))); looked += sum(_ == 'from' and n[1] == f for _, n in Z)
    dd, X9 = T['day'], [(daybeat(T, c1, True), daybeat(T, c1, False)) for c1 in ('rel', 'rel5')]; one = np.unique(dd, return_index=True)[1]; cnt = lambda f: np.array([((T['stand'] == 1) & np.isfinite(T['rel']) & ((T['sank'] >= 1.5) == f) & (dd == dd[i])).sum() for i in one]); gap = [(x - y)[one] for x, y in X9]; o1 = np.isfinite(gap[0]) & (T['R'][one] >= SLOWDAY); o3 = o1 & (cnt(True) > 2) & (cnt(False) > 2); looked += 3
    print('   ON ONE DAY THE DEEP ONES LET GO LOWER: their release beat (sank 1.5 or more) less the shallow ones\', %+.2f a second on the middle day (half %+.2f to %+.2f), lower on %d of %d days; on the %d days with three or more of each %+.2f, and %+.2f read 15 to 5 s before the end' % (*np.quantile(gap[0][o1], [.5, .25, .75]), (gap[0][o1] < 0).sum(), o1.sum(), o3.sum(), np.median(gap[0][o3]), np.median(gap[1][o3])))
    z = Z['curve', 0]; keep, z9 = z[6], z[7]; C = dict(zip(keep, z[1])); C[z9] = 0.; s = T['sank'][k]; b = np.digitize(s, CURVE) - 1; pr = None; looked += 1; print('\nTHE CURVE WITH NO LAW ASSUMED, each of %d steps of depth free: length against the step just under 1 (the straight law, on one number, does better than the %d free ones by %.0f)' % (len(keep) + 1, len(keep), a[0] - z[0]))
    for j in sorted(C): m = np.median(s[b == j]); c1 = T['end'][k][b == j] == 0; print('   sank %5.2f: %4d, %3d cut off, %3d days | x%5.2f, the law says x%5.2f%s' % (m, (b == j).sum(), c1.sum(), len(np.unique(T['day'][k][b == j])), np.exp(C[j]), np.exp(st * (m - np.median(s[b == z9]))), '' if pr is None else ' | x%.2f a beat since the last' % np.exp((C[j] - pr[1]) / (m - pr[0])))); pr = (m, C[j])
    print('\nTHE SAME STEP EVERYWHERE? The law cut %d ways: longer for each beat a second (whole moods redrawn 600 times, not proven), and what it gains over one power of the beat' % len(cuts(T)))
    for n in cuts(T): r, pw, z, m, dd, cc = Z['cuts', n]; looked += 2; print('   %-34s %4d on %3d days, %3d cut off | x%.2f [x%.2f, x%.2f] | wait at no drop %3.0f s | over a power %+5.0f' % (n, m, dd, cc, *np.exp(r), np.exp(z[2]['level']), z[0] - pw))
    print('   by depth, the step inside a day and from day to day: ' + ' | '.join('%s x%.2f, x%.2f' % (n[5:], *np.exp(-Z['depths', n][1])) for n in DEPTHS)); looked += 2 * len(DEPTHS)
    print('   IS IT ONLY THE LOWEST OF MANY (a longer one has more seconds to find a low one)? The depth read four ways, the step on every stretch and on those that sank under 1: ' + ' | '.join('%s x%.2f, x%.2f' % (RULERS[n], *(np.exp(-Z['ruler', (n, f)][1][0]) for f in (0, 1))) for n in RULERS)); looked += 2 * len(RULERS)
    w = k & (T['end'] == 1); x, y, d, B = np.log(T['low']), np.log(T['n']), T['day'], T['low']; O = []
    for u in np.unique(d[w]):
        i = np.flatnonzero(w & (d == u))
        if len(i) >= 6 and np.std(x[i]) >= .06: O.append((-np.polyfit(x[i], y[i], 1)[0], -np.polyfit(B[i], y[i], 1)[0], np.exp(x[i].mean())))
    O = np.array(O); g = np.random.default_rng(3); RE = lib('grs1915_refill.py'); rk = RE['rk']; ch = lambda a, b: np.mean([abs(rk(a, g.permutation(b))) >= abs(rk(a, b)) for _ in range(4000)]); looked += 2 + 5
    print('\nEACH DAY\'S OWN POWER, whole ones only, %d days with room for one. The rival says 2.33 on every day; one step a beat says a power that grows with the beat the day sits at. Power against the day\'s middle beat: rank %+.2f (%.4f); step against it: %+.2f (%.2f)' % (len(O), rk(O[:, 0], O[:, 2]), ch(O[:, 0], O[:, 2]), rk(O[:, 1], O[:, 2]), ch(O[:, 1], O[:, 2]))); e = np.quantile(O[:, 2], np.linspace(0, 1, 6))
    for i in range(5): m = (O[:, 2] >= e[i]) & (O[:, 2] <= e[i + 1]); print('   days sitting at %.1f to %.1f: power %.2f (half %.2f to %.2f), step x%.2f a beat (half x%.2f to x%.2f)' % (e[i], e[i + 1], *np.quantile(O[m, 0], [.5, .25, .75]), *np.exp(np.quantile(O[m, 1], [.5, .25, .75]))))
    print('\nTHE NINE POINTINGS OF 1999 (astro-ph/9910039: five go as the beat to about -2.33, four are steeper and "break" it; here: whole standing ones, lowest beat of a 15 s mean)'); ob = np.array([n.split('@')[0] for n in T['name']]); N = []
    for o, gp in NINE.items():
        i = np.flatnonzero(np.char.startswith(ob, o) & w); looked += 1; big = len(i) > 3
        if big: N.append((gp, np.exp(x[i].mean()), -np.polyfit(x[i], y[i], 1)[0]))
        print('   %s, theirs %s: %s' % (o, 'about 2.33' if gp == 1 else '3.0 or more', 'power %.2f at a middle beat of %.2f, %d dips' % (N[-1][2], N[-1][1], len(i)) if big else '%d whole here, no power to read (%d stretches in all)' % (len(i), np.char.startswith(ob, o).sum())))
    N = np.array(N); f = lambda gp, j: np.median(N[N[:, 0] == gp, j]); print('   the steep ones sit at %.1f a second, the others at %.1f (middle of each); our powers %.2f and %.2f' % (f(2, 1), f(1, 1), f(2, 2), f(1, 2)))
    lev = dict(zip(a[5], a[4])); L = np.array([lev.get(u, np.nan) for u in T['day']]); e = y - a[2]['level'] - st * T['sank'] - np.nan_to_num(L); print('\nEVERY KIND AGAINST THE LAW, its own day\'s line where it has one: how many with a line, days, middle seconds, middle drop, length over the law\'s')
    for nm, m in (('in the first way\'s door', k & (T['end'] == 1) & (T['n'] >= 60) & (T['bright'] == 0)), ('short, under 60 s', k & (T['end'] == 1) & (T['n'] < 60)), ('bright, 60 s or more', k & (T['end'] == 1) & (T['n'] >= 60) & (T['bright'] == 1)), ('ran off the end', k & (T['end'] == 0)), ('start not seen, end seen', (T['stand'] == 1) & (T['start'] == 0) & (T['end'] == 1) & (T['R'] >= SLOWDAY)), ('neither end seen', (T['stand'] == 1) & (T['start'] == 0) & (T['end'] == 0) & (T['R'] >= SLOWDAY)), ('silent, whole, at the tracker\'s noise', (T['stand'] == 0) & (T['start'] == 1) & (T['end'] == 1) & (T['R'] >= SLOWDAY)), ('SLOW DAYS, whole', (T['stand'] == 1) & (T['start'] == 1) & (T['end'] == 1) & (T['R'] < SLOWDAY)), ('SLOW DAYS, an end not seen', (T['stand'] == 1) & ((T['start'] == 0) | (T['end'] == 0)) & (T['R'] < SLOWDAY))):
        m = m & np.isfinite(e); looked += 1; print('   %-40s %4d on %3d days | %5.0f s | sank %5.2f | x%.2f (half x%.2f to x%.2f)' % (nm, m.sum(), len(np.unique(T['day'][m])), np.median(T['n'][m]), np.median(T['sank'][m]), *np.exp(np.quantile(e[m], [.5, .25, .75]))))
    w9 = k & (T['end'] == 1); print('   whole ones by depth, middle leftover against the law: ' + ' | '.join('%g to %g x%.2f (%d)' % (lo, lo + .5 if lo < 6 else 9, np.exp(np.median(e[m])), m.sum()) for lo in np.arange(0, 6.1, .5) for m in (w9 & (T['sank'] >= lo) & (T['sank'] < (lo + .5 if lo < 6 else 9)),))); looked += 13
    print('   no release beat that day: %d standing ones on %d days, no drop to read' % (((T['stand'] == 1) & ~np.isfinite(T['R'])).sum(), len(np.unique(T['day'][(T['stand'] == 1) & ~np.isfinite(T['R'])])))); print('\nthings looked at: %d' % looked)

RIVALS = [n for n in LAW if n != 'one power of its share of the day\'s beat']; DROP = 'ONE STEP FOR EACH BEAT IT SANK'
WOBBLE, READ = .40, .0045
WORLDS = {**{n: (n, {}) for n in RIVALS}, 'no law, and a beat that wanders by 4.5 in 100: a longer one finds a lower beat': ('no law', dict(wander=.045)), 'the drop law, the lowest beat off by .3 a second from the depth that set the length, once it sank 2': (DROP, dict(off=.3)), 'the drop law, a third as steep past a drop of 4': (DROP, dict(bend=.35))}
def numbers(v): return v[2]['level'], v[1][0] if len(v[1]) else 0., v[2]['days'], v[2]['one'], v[2]['lean']
def sown(nm, num, g, k, T, tilt=None, wander=READ, off=0., bend=1.):
    None
    lev, b, sd, one, lean = num; R, t = T['R'], T['sank'].copy()
    for lo, hi in ((2, 4), (4, 99)) if off else (): m = np.flatnonzero(k & (t >= lo) & (t < hi)); _, i, c = np.unique(T['day'][m], return_inverse=True, return_counts=True); mean = (np.bincount(i, t[m]) / c)[i]; keep = max(1 - off ** 2 / (((t[m] - mean) ** 2).sum() / (len(m) - len(c))), 0); t[m] = np.where(c[i] > 1, mean + keep * (t[m] - mean), t[m]) + g.normal(0, np.sqrt(keep) * off, len(m))
    f = {'no law': lambda v, i: 0 * v, 'the rival\'s: beat to the -2.33': lambda v, i: -2.33 * np.log(v), 'one power of the beat': lambda v, i: b * np.log(v), 'one step for each beat a second': lambda v, i: b * v, 'one step for each share of the day\'s beat': lambda v, i: b * v / R[i], DROP: lambda v, i: -b * (np.minimum(t[i], 4) + bend * np.maximum(t[i] - 4, 0))}[nm]
    Z, k2 = made(T, k, lambda v, i: lev + f(v, i) + (0 if tilt is None else tilt[i]), g, sd, lambda i: g.logistic(0, one / 1.814 * np.exp(lean * np.clip(T['sank'][i] / 4, 0, 1.2))), wander)
    Z['rel'] = np.where(np.isfinite(T['rel']) | k2, R + g.normal(0, WOBBLE, len(k2)), np.nan); Z['rel'][k2 & (Z['end'] == 0)] = np.nan; released(Z); return Z, k2 & (Z['R'] >= SLOWDAY) & (Z['low'] > RUNG)
READS = ('step', 'wait at no drop, s', 'c', 'c from the other kind, deep', 'shallow', 'step of all that sank 2 or more', 'inside a day among those that sank 2 to 4', '4 or more', 'step on days under 7.5 a second', 'over')
def read_(T, k, short=False):
    None
    s, R = T['sank'], T['R']; two = lambda m, r: (lambda v: -v[1][1] / v[1][0])(tied(np.column_stack([T['low'][m], r[m]]), *row(T, m))); st = lambda m: -law(T, m, DROP)[1][0]; L = {n: law(T, k, n) for n in RIVALS}; o = []; inn = lambda m: -tied(-s[m], *row(T, m), inside=True)[1][0]; first = (-L[DROP][1][0], np.exp(L[DROP][2]['level']))
    if short: return {n: v[0] for n, v in L.items()}, first
    for f in (True, False): r = other(T, f); o.append(two(k & ((s >= 1.5) if f else (s < 1.5)) & np.isfinite(r), r))
    return {n: v[0] for n, v in L.items()}, (*first, two(k, R), *o, st(k & (s >= 2)), inn(k & (s >= 2) & (s < 4)), inn(k & (s >= 4)), st(k & (R < 7.5)), st(k & (R >= 7.5)))
def sowing(a):
    nm, num, seed = a; g = np.random.default_rng([41, seed]); T = own(); return (nm, *read_(*(sown(WORLDS[nm][0], num, g, fits(T), T, **WORLDS[nm][1]) if num else (T, fits(T))), WORLDS[nm][0] == 'no law'))
if mode == 'dropplant':
    T = own(); k = fits(T)
    with ProcessPoolExecutor(CORES) as p: F = dict(zip(RIVALS, map(numbers, p.map(law, [T] * len(RIVALS), [k] * len(RIVALS), RIVALS)))); Q = list(p.map(sowing, [(DROP, None, 0)] + [(m, F[WORLDS[m][0]], 100 * i + s) for i, m in enumerate(WORLDS) for s in range(12 if WORLDS[m][0] == DROP else 6)], chunksize=1)); hole, Q = Q[0], Q[1:]
    print('KNOWN LAWS on the hole\'s own days, starts and windows, each at the numbers and with the scatter the hole gives it. Which law do the readers name (the most likely), how far ahead is the true one, and what do the numbers come back as? Middle of the sets (lowest to highest). c: 0 = the day does not matter, 1 = counted from its release beat. The steps and the wait are the drop law\'s, whatever is true')
    show = lambda v, f='%.2f': (f + ' (' + f + ' to ' + f + ')') % (np.median(v), min(v), max(v)); fm = ['%.0f' if 'wait' in n else '%.2f' for n in READS]
    for m in WORLDS:
        q = [z for z in Q if z[0] == m]; true = WORLDS[m][0]; named = [max(z[1], key=z[1].get) for z in q]; w = sorted(sorted(set(named)), key=named.count, reverse=True); V = np.array([z[2] for z in q]); print('   TRUE: %s\n      named: %s | the true one ahead of the best other by %s' % (m, ', '.join('%s %d of %d' % (x, named.count(x), len(q)) for x in w), show([z[1][true] - max(v for u, v in z[1].items() if u != true) for z in q], '%+.0f'))); print('      ' + ' | '.join('%s %s' % (n, show(V[:, j], fm[j])) for j, n in enumerate(READS[:V.shape[1]])))
    b = sorted(hole[1], key=hole[1].get, reverse=True); print('   THE HOLE\n      named: %s, ahead of %s by %+.0f\n      %s' % (b[0], b[1], hole[1][b[0]] - hole[1][b[1]], ' | '.join('%s %s' % (n, fm[j] % hole[2][j]) for j, n in enumerate(READS)))); print('\nplanted sets read: %d' % len(Q))

@functools.lru_cache(None)
def lights():
    None
    S = lib('grs1915_split.py'); M = S['maps'](); A = EV()['LI']()['whole']()[1]; D, I = {}, []
    for q in EV()['every']():
        n = q['b'] - q['a']; k = slice(q['at'], q['at'] + n); m = M[int(np.searchsorted(S['GAIN'], q['tt']))]; b = np.array([np.asarray(A[c][k], float) for c in ('b0', 'b1', 'b2')]); on = np.isfinite(b).all(0) & (b.sum(0) > 0); out = on.copy(); e = m[:, :1] + m[:, 1:] @ np.nan_to_num(b)
        for s in q['stretch']: i, j = max(int(s['t0'] - q['a']), 0), int(s['t1'] - q['a']); out[max(i - 5, 0):j + 5] = False; z = on[i:j]; I.append(np.median(e[:, i:j][:, z], 1) if z.any() else np.full(3, np.nan))
        if out.any(): D.setdefault(q['day'], []).append(e[:, out])
    return {u: (sum(x.shape[1] for x in v), np.concatenate(v, 1).mean(1)) for u, v in D.items()}, np.array(I)
def handed(a, b, U, seed, n=4000):
    None
    from scipy.stats import rankdata
    z = lambda v: (v := rankdata(v) - (len(v) + 1) / 2) / np.sqrt(v @ v); a, b = z(a), z(b); I = moods(U); g = np.random.default_rng(seed); r = float(a @ b); P = np.array([np.roll(np.concatenate([I[j] for j in g.permutation(len(I))]), g.integers(len(a))) for _ in range(n)]); return r, float(np.mean(abs(a[P] @ b) >= abs(r) - 1e-9))
def power(x, y, U, seed, n=2000):
    None
    I = moods(U); g = np.random.default_rng(seed); f = lambda i: np.polyfit(x[i], y[i], 1)[0]; return f(np.arange(len(x))), *np.nanquantile([f(np.concatenate([I[j] for j in g.integers(0, len(I), len(I))])) for _ in range(n)], [.025, .975])
def callers(T, k, U):
    None
    D, I = lights(); d = T['day']; out = np.array([D[u][1] if u in D and D[u][0] >= 100 else np.full(3, np.nan) for u in U]); inn = np.array([np.nanmedian(np.where(np.isfinite(I[k & (d == u)]), I[k & (d == u)], np.nan), 0) for u in U]); lg = lambda v: np.log(np.maximum(v, 1e-3)); sky = lib('grs1915_refill.py')['sky'](); C = {}
    for w, v in (('outside the dips', out), ('in the dips', inn)): C.update({'all light ' + w: lg(v.sum(1)), 'soft light ' + w: lg(v[:, 0]), 'middle light ' + w: lg(v[:, 1]), 'hard light ' + w: lg(v[:, 2]), 'hard share ' + w: lg(v[:, 2]) - lg(v.sum(1))})
    C['the all-sky monitor, another instrument'] = np.array([sky.get(int(u), np.nan) for u in U]); return C
def one(a):
    x, y, U, s = a; i = np.isfinite(x) & np.isfinite(y); return (*handed(x[i], y[i], U[i], s), *power(x[i], y[i], U[i], s), int(i.sum()), len(moods(U[i])))
def dayworld(a):
    None
    p, num, seed = a; g = np.random.default_rng([43, seed]); T = own(); k = fits(T); D = lights()[0]; l = {u: np.log(max(D[u][1].sum(), 1e-3)) if u in D and D[u][0] >= 100 else np.nan for u in np.unique(T['day'])}; m = np.nanmedian(list(l.values())); x = np.array([l[u] - m if np.isfinite(l[u]) else 0. for u in T['day']]); Z, k2 = sown(DROP, num, g, k, T, p * x); f = law(Z, k2, DROP); v = np.array([l.get(u, np.nan) for u in f[5]]); i = np.isfinite(v); return p, handed(v[i], f[4][i], f[5][i], 1, 2)[0], np.polyfit(v[i], f[4][i], 1)[0]
if mode == 'day':
    T = own(); k = fits(T); f = law(T, k, 'ONE STEP FOR EACH BEAT IT SANK'); old = law(T, k, 'one power of the beat'); U = f[5]; wait = f[2]['level'] + f[4]; R = np.array([T['R'][T['day'] == u][0] for u in U]); C = callers(T, k, U); C['the date'] = U.astype(float); looked = 0; num = numbers(f)
    print('WHAT A DAY CARRIES, %d days: its release beat, %.1f a second on the middle day (nine in ten between %.1f and %.1f), and its wait at no drop, %.0f s (half %.0f to %.0f, nine in ten %.0f to %.0f). The two with each other: rank %+.2f (%.3f)' % (len(U), *np.quantile(R, [.5, .05, .95]), *np.exp(np.quantile(wait, [.5, .25, .75, .05, .95])), *handed(np.log(R), wait, U, 2))); looked += 3
    print('   (a dip that sank 2 lasts %.0f s on the middle day, half the days %.0f to %.0f: there the 51 s door is far off)' % tuple(np.exp(np.quantile(wait, [.5, .25, .75]) + 2 * -f[1][0])))
    Y = {'the wait at no drop': wait, 'the release beat': np.log(R), 'the wait as first read (one power of the bare beat, no release beat)': old[4]}; J = [(C[c], Y[y], U, 7) for y in Y for c in C]
    W = (0., .34, 1., -2.); n = 10
    with ProcessPoolExecutor(CORES) as p: Z = p.map(one, J, chunksize=2); Q = p.map(dayworld, [(w, num, 100 * i + s) for i, w in enumerate(W) for s in range(n)], chunksize=2); Z, Q = list(Z), list(Q)
    for i, y in enumerate(Y):
        print('\nWHAT %s GOES WITH, one vote a day: rank (chance: moods handed round), and as that caller to the power [moods redrawn, not proven]' % y.upper())
        for c, z in zip(C, Z[i * len(C):]): looked += 1; print('   %-42s %+.2f (%.4f) | %s | %d days, %d moods' % (c, z[0], z[1], '%+.2f [%+.2f, %+.2f]' % z[2:5] if c != 'the date' else 'x%.2f in ten years [x%.2f, x%.2f]' % tuple(np.exp(3652.5 * np.array(z[2:5]))), *z[5:]))
    print('\nPLANTED DAYS, %d sets each: the wait made to follow all light outside the dips to a power, read the same way (the rival says -2: more supply, faster refill)' % n)
    for w in W: q = np.array([z[1:] for z in Q if z[0] == w]); print('   to the %+.2f: rank %+.2f (%+.2f to %+.2f), power read %+.2f (%+.2f to %+.2f)' % (w, *(h(q[:, j]) for j in (0, 1) for h in (np.median, min, max))))
    print('\nthings looked at: %d' % looked)
