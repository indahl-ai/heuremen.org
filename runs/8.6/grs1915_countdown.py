# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

None
import functools, glob, json, os, sys, warnings; warnings.filterwarnings('ignore')
os.environ.setdefault('OMP_NUM_THREADS', '1')
from concurrent.futures import ProcessPoolExecutor
import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); mode = sys.argv[1] if __name__ == '__main__' and len(sys.argv) > 1 else ''; CORES = int(sys.argv[2]) if __name__ == '__main__' and len(sys.argv) > 2 else 4
def lib(f): a = sys.argv; sys.argv = ['x', 'none', '']; N = {'__file__': H + '/' + f, '__name__': 'x'}; exec(compile(open(H + '/' + f).read(), f, 'exec'), N); sys.argv = a; return N
@functools.lru_cache(None)
def RE(): return lib('grs1915_refill_every.py')
def many(f, J, n=1):
    None
    if CORES == 1: return [f(j) for j in J]
    with ProcessPoolExecutor(CORES) as p: return list(p.map(f, J, chunksize=n))
SLOW, PIVOT, STEP = 3.5, 17., 1.05
HALF = np.log(2); P37 = -3 / 7; FOLDS = 8; ED = np.exp(np.arange(np.log(3), np.log(2600), .25)); MID = np.sqrt(ED[:-1] * ED[1:]); LG = np.exp(np.arange(0, 8.6, .1)); BAND = ('soft 2.5 to 5 keV', 'middle 5 to 13 keV', 'hard 13 to 60 keV'); WAVE = ('5.0 to 2.5 angstrom', '2.5 to 0.95 angstrom', '0.95 to 0.21 angstrom')
WHAT = ('the beat', 'soft', 'middle', 'hard', 'all light')
@functools.lru_cache(None)
def rows():
    None
    T = dict(RE()['table']()); RE()['released'](T); EV = RE()['EV'](); A = EV['LI']()['whole']()[1]; N = []
    for q in EV['every']():
        for s in q['stretch']: w = s['row']; N.append((A['nu'][slice(*s['track'])] if s['bright'] else A['s_nu'][w['nu_at']:w['nu_at'] + w['sec']]).astype(float))
    return T, N
@functools.lru_cache(None)
def lit():
    None
    T, _ = rows(); EV = RE()['EV'](); A = EV['LI']()['whole']()[1]; S = lib('grs1915_split.py'); M, Q = S['maps'](), S['maps'](15); O = []; j = -1
    for q in EV['every']():
        k = slice(q['at'], q['at'] + q['b'] - q['a']); X = np.array([np.asarray(A[c][k], float) for c in ('b0', 'b1', 'b2')])
        for s in q['stretch']:
            j += 1; n = int(T['n'][j]); e = int(s['t0'] - q['a']) + n; g = X[:, max(e - n, 0):max(e, 0)]; m, p = M[int(T['ep'][j])], Q[int(T['ep'][j])]; y = np.concatenate([(m[:, :1] + m[:, 1:] @ g) * S['KEV'], (p[:, :1] + p[:, 1:] @ g) * 1e4]); O.append(np.concatenate([np.full((6, n - g.shape[1]), np.nan), y], 1))
    return O
sm = lambda v, k=15: np.convolve(np.pad(v, k // 2, mode='edge'), np.ones(k) / k, 'valid')
def daily(x, d): x, d = np.asarray(x, float), np.asarray(d); g = np.isfinite(x); x, d = x[g], d[g]; return np.array([np.median(x[d == u]) for u in np.unique(d)])
def mid(x, d): v = daily(x, d); return float(np.median(v)) if len(v) else np.nan
def low_at(nu): m = sm(nu); return int(np.argmin(m[5:max(len(m) - 10, 6)])) + 5
def part(nu, n, off=.15): b = low_at(nu); return b + int(off * (n - b)), min(len(nu) - 1, n - 3)
def ticks(nu, n): f = np.r_[nu, np.full(max(n - len(nu), 0), nu[-10:].mean())][:n]; return np.cumsum(f[::-1])[::-1]
def seen(T): return (T['stand'] == 1) & (T['end'] == 1) & (T['R'] >= SLOW)
def climbs(T, N, lo=2., hi=99., also=None):
    k = seen(T) & (T['n'] >= 60) & (T['sank'] >= lo) & (T['sank'] < hi)
    if also is not None: k &= also
    return [(int(i), N[i], int(T['n'][i])) for i in np.flatnonzero(k)]
def books(T, k, name, show=False):
    None
    ap = {}
    for i in np.flatnonzero(~k):
        why = 'silent, no beat to count by' if not T['stand'][i] else 'the jump not seen, nothing to count back from' if T['end'][i] != 1 else 'a day with no release beat' if not np.isfinite(T['R'][i]) else 'a slow day' if T['R'][i] < SLOW else 'sank under 1' if T['sank'][i] < 1 else 'under 60 s'
        ap.setdefault(why, {})[T['name'][i]] = '%d s, lowest %.1f, sank %.1f' % (T['n'][i], T['low'][i], T['sank'][i])
    lib('nodrop.py')['ledger'](name, list(T['name']), list(T['name'][k]), ap, show=show)

def binned(E, x, v): j = np.searchsorted(E, x, side='right') - 1; g = (j >= 0) & (j < len(E) - 1); c = np.bincount(j[g], minlength=len(E) - 1).astype(float); s = np.bincount(j[g], v[g], minlength=len(E) - 1); return np.where(c >= 2, s / np.maximum(c, 1), np.nan)
def common(Y, it=60, floor=.05):
    None
    w = np.isfinite(Y).astype(float); Z = np.nan_to_num(Y); A = np.zeros(len(Y)); sg = np.ones(Y.shape[1]); dof = np.maximum(1 - w / np.maximum(w.sum(1, keepdims=True), 1), 0)
    for _ in range(it): f = ((Z - A[:, None]) * w).sum(0) / np.maximum(w.sum(0), 1); iv = w / sg ** 2; A = ((Z - f) * iv).sum(1) / iv.sum(1); r = (Z - A[:, None] - f) * w; sg = np.maximum(np.sqrt((r ** 2).sum(0) / np.maximum(dof.sum(0), 1)), floor)
    return f, A, sg, w.sum(0)
def printed(v, L, w, c=None):
    None
    g = (L[:, None] + LG) ** P37; k = (v[:, None] * g * w[:, None]).sum(0) / (g * g * w[:, None]).sum(0) if c is None else np.full(len(LG), c); b = int(np.argmin((((v[:, None] - k * g) ** 2) * w[:, None]).sum(0))); return k[b], LG[b]
NAMES = ('ONE CURVE IN SECONDS, own height', 'one curve in seconds, own scale', 'one curve in own ticks, own height', 'one curve in own ticks, own scale', 'their 3/7 as printed, two own numbers', 'their 3/7, one constant, own zero', 'their 3/7, one zero, own constant', 'log of the seconds, own height and step', 'LOG OF THE SECONDS, ONE STEP, own height', 'straight in time, own height and slope', 'stays where it was')
WAYS = (('far says near: read 250 to 60 s before the jump, asked 50 to 8 s before', (60, 250), (8, 50)), ('near says far: read 50 to 8 s before, asked 250 to 60 s before', (8, 50), (60, 250)))
@functools.lru_cache(None)
def fold_of():
    None
    U = np.unique(rows()[0]['day']); return dict(zip(U, np.r_[0, np.cumsum(np.diff(U) > 30)] % FOLDS))
class Laws:
    None
    def __init__(s, C):
        D = rows()[0]['day']; s.C = C; s.fold = np.array([fold_of()[D[i]] for i, _, _ in C]); Y = [[], [], [], []]; P = []
        for i, nu, n in C:
            a, e = part(nu, n); L = (n - np.arange(a, e)).astype(float); v = nu[a:e]; K = ticks(nu, n)[a:e]
            for y, (E, x, z) in zip(Y, ((ED, L, v), (ED, L, np.log(v)), (ED * 7.3, K, v), (ED * 7.3, K, np.log(v)))): y.append(binned(E, x, z))
            P.append(printed(v, L, 1 / L))
        P = np.array(P); s.F, s.c, s.z, s.step = [], [], [], []
        for f in range(FOLDS):
            m = s.fold != f; o = []
            for y, M in zip(Y, (MID, MID, MID * 7.3, MID * 7.3)): y = np.array(y)[m]; g = np.isfinite(y).sum(0) >= 8; h = np.isfinite(y[:, g]).sum(1) >= 3; o.append((np.log(M[g]), common(y[h][:, g])[0]))
            s.F.append(o); s.c.append(np.nanmedian(P[m, 0])); s.z.append(np.exp(np.nanmedian(np.log(P[m, 1])))); x, y = o[0]; g = (x > np.log(8)) & (x < np.log(250)); s.step.append(-np.polyfit(x[g], y[g], 1)[0])
    def say(s, j, fit, ask):
        None
        i, nu, n = s.C[j]; a, e = part(nu, n); L = (n - np.arange(a, e)).astype(float); v = nu[a:e]; K = ticks(nu, n)[a:e]; A = (L >= fit[0]) & (L <= fit[1]); B = (L >= ask[0]) & (L <= ask[1])
        if A.sum() < 40 or B.sum() < 15: return None
        f = s.fold[j]; w = 1 / L[A]; av = lambda y: (y * w).sum() / w.sum(); miss = lambda p: float(np.sqrt(np.mean((v[B] - p) ** 2))); r = []
        for q, x in ((0, L), (1, L), (2, K), (3, K)): G = np.interp(np.log(x), *s.F[f][q]); r.append(miss(G[B] + av(v[A] - G[A])) if q % 2 == 0 else miss(np.exp(G[B] + av(np.log(v[A]) - G[A]))))
        c, z = printed(v[A], L[A], w); r.append(miss(c * (L[B] + z) ** P37)); c, z = printed(v[A], L[A], w, s.c[f]); r.append(miss(c * (L[B] + z) ** P37)); g = (L + s.z[f]) ** P37; r.append(miss((v[A] * g[A] * w).sum() / (g[A] ** 2 * w).sum() * g[B]))
        X = np.log(L); m = av(X[A]); b = av((X[A] - m) * (v[A] - av(v[A]))) / av((X[A] - m) ** 2); r += [miss(av(v[A]) + b * (X[B] - m)), miss(av(v[A]) - s.step[f] * (X[B] - m))]
        m = av(L[A]); b = av((L[A] - m) * (v[A] - av(v[A]))) / av((L[A] - m) ** 2); r += [miss(av(v[A]) + b * (L[B] - m)), miss(np.full(B.sum(), av(v[A])))]; return [i] + r
def race(C):
    Q = Laws(C); return Q, [np.array([r for r in (Q.say(j, fit, ask) for j in range(len(C))) if r]) for _, fit, ask in WAYS]
def shown(C, T, nm):
    Q, R = race(C); D = T['day']; print('\n%s: %d climbs on %d days' % (nm, len(C), len({D[i] for i, _, _ in C}))); M = []
    for (w, _, _), r in zip(WAYS, R): d = D[r[:, 0].astype(int)]; M.append([daily(r[:, 1 + q], d) for q in range(len(NAMES))]); print('   %s: %d climbs long enough, %d days' % (w, len(r), len(set(d))))
    print('   %-42s %s' % ('miss, beats a second, one vote a day', 'far says near | near says far | days the first law is closer'))
    for q, x in enumerate(NAMES): print('   %-42s %13.2f | %13.2f | %s' % (x, np.median(M[0][q]), np.median(M[1][q]), '' if not q else '%.0f and %.0f in 100' % tuple(100 * np.mean(m[0] < m[q]) for m in M)))
    return Q, 2 * len(NAMES) * 2

def own_step(L, v, lo=8, hi=250, need=40, span=1.2):
    None
    g = (L >= lo) & (L <= hi) & np.isfinite(v)
    if g.sum() < need or np.ptp(np.log(L[g])) < span: return np.nan, np.nan, np.nan
    w = 1 / L[g]; X = np.log(L[g] / PIVOT); mx = (X * w).sum() / w.sum(); mv = (v[g] * w).sum() / w.sum(); b = -((X - mx) * (v[g] - mv) * w).sum() / ((X - mx) ** 2 * w).sum(); return mv + b * mx, b, mv + STEP * mx
def steps(C, **k): return np.array([own_step((n - np.arange(*part(nu, n))).astype(float), nu[slice(*part(nu, n))], **k) for _, nu, n in C]).reshape(-1, 3)
def ups(x, y, d):
    None
    u, i, c = np.unique(d, return_inverse=True, return_counts=True); m = lambda v: np.bincount(i, v) / c; X, Y = m(x), m(y); X, Y = X - X.mean(), Y - Y.mean(); o = c[i] > 1; f = lambda v: (v - m(v)[i])[o]; w = 1 / (c[i][o] - 1.); return (w * f(x) * f(y)).sum() / (w * f(x) ** 2).sum(), (X * Y).sum() / (X * X).sum()
def redrawn(f, d, n=600, seed=1):
    None
    U = np.unique(d); I = RE()['moods'](U); g = np.random.default_rng(seed); at = {u: np.flatnonzero(d == u) for u in U}; o = []
    for _ in range(n): days = np.concatenate([I[j] for j in g.integers(0, len(I), len(I))]); ix = [at[U[j]] for j in days]; o.append(f(np.concatenate(ix), np.repeat(np.arange(len(ix)), [len(i) for i in ix])))
    return np.nanquantile(np.array(o), [.025, .975], axis=0)
def forms(Y, MID):
    None
    f, A, sg, _ = common(Y); w = np.isfinite(Y) / sg ** 2; Z = np.nan_to_num(Y); free = ((Z - A[:, None] - f) ** 2 * w).sum(); O = []
    m = lambda v: (v * w).sum(1, keepdims=True) / np.maximum(w.sum(1, keepdims=True), 1e-12)
    for nm, fn, grid in (('log of the seconds, one step', lambda z: -np.log(MID), [(0,)]), ('log of the seconds with a zero off the jump', lambda z: -np.log(MID + z), [(z,) for z in (0, 1, 2, 3, 5, 8, 12, 17)]), ('a power with a zero and a floor', lambda q, z: (MID + z) ** -q, [(q, z) for q in np.arange(.04, 1.2, .04) for z in (0, 1, 2, 3, 5, 7, 9, 12, 16, 21, 28, 40, 60)]), ('their 3/7 with a zero and an added floor', lambda z: (MID + z) ** P37, [(z,) for z in (0, 1, 2, 3, 5, 7, 9, 12, 16, 21, 28, 40, 60, 90)]), ('a fading rise', lambda z: np.exp(-MID / z), [(z,) for z in np.exp(np.arange(1.5, 8, .15))]), ('straight in time', lambda z: -MID, [(0,)])):
        best = min(((((Z - m(Z) - b * (g - m(g))) ** 2 * w).sum(), p, b) for p in grid for g in [fn(*p) * np.ones_like(Z)] for b in [((Z - m(Z)) * (g - m(g)) * w).sum() / ((g - m(g)) ** 2 * w).sum()]), key=lambda r: r[0]); O.append((nm, best[0] - free, best[1], best[2]))
    return O
def cutset(T, N):
    None
    c = np.array([n - low_at(nu) for nu, n in zip(N, T['n'])]); return (T['start'] == 1) & (T['bright'] == 0) & (T['n'] >= 200) & (T['low'] < 5.5) & (c >= 51) & (np.fmax(T['rel'], T['sta']) >= 1.25 * T['low'])
if mode == 'read':
    T, N = rows(); D = T['day']; looked = 0; books(T, seen(T) & (T['n'] >= 60) & (T['sank'] >= 1), 'GRS 1915+105, the countdown'); print('Beats a second; one vote a day; a law\'s common part always comes from other moods (runs of days within 30 of each other). Defined after the data.')
    old = cutset(T, N)
    for nm, lo, hi, also in (('EVERY ROW IN, SANK 2 OR MORE', 2, 99, None), ('SANK 2 TO 4', 2, 4, None), ('SANK 4 OR MORE', 4, 99, None), ('SANK 1 TO 2', 1, 2, None), ('THE OLD CUT SET (F528\'s door)', -9, 99, old)):
        Q, n = shown(climbs(T, N, lo, hi, also), T, nm); looked += n
    C = climbs(T, N); i = np.array([c[0] for c in C]); d = D[i]; s = T['sank'][i]; X = steps(C); q = X[:, 1]; ok = np.isfinite(q); Y = np.array([binned(ED, (n - np.arange(*part(nu, n))).astype(float), nu[slice(*part(nu, n))]) for _, nu, n in C]); g = np.isfinite(Y).sum(1) >= 3
    print('\nTHE CURVE, own height off, beat over its own beat at 20 s left'); r = int(np.argmin(abs(MID - 20))); J = range(3, 20); print('   seconds left     ' + ' '.join('%6.0f' % MID[j] for j in J)); f, _, sg, c = common(Y[g]); print('   every climb      ' + ' '.join('%6.2f' % (f[j] - f[r]) for j in J)); print('   spread of a climb' + ' '.join('%6.2f' % sg[j] for j in J))
    for lo, hi in ((2, 3), (3, 4), (4, 5), (5, 99)): m = g & (s >= lo) & (s < hi); f, _, _, c = common(Y[m]); print('   sank %d%s     ' % (lo, ' or more' if hi == 99 else ' to %d   ' % hi) + ' '.join('%6.2f' % (f[j] - f[r]) if c[j] >= 8 else '     -' for j in J)); looked += 17
    print('   one step, %.2f   ' % STEP + ' '.join('%6.2f' % (-STEP * np.log(MID[j] / MID[r])) for j in J))
    near = (MID > 8) & (MID < 250); print('\nTHE FORM: 2 x log likelihood short of a free curve, all the climb (3 to 2,600 s left) | 250 to 8 s left')
    for (nm, x, p, b), (_, x2, p2, b2) in zip(forms(Y[g], MID), forms(Y[g][:, near][np.isfinite(Y[g][:, near]).sum(1) >= 3], MID[near])): print('   %-44s %7.0f (%s; height of the form %.2f) | %6.0f (%s; %.2f)' % (nm, x, ', '.join('%.2f' % z for z in p), b, x2, ', '.join('%.2f' % z for z in p2), b2)); looked += 2
    lo, hi = redrawn(lambda j, e: mid(q[j], e), d); print('\nTHE STEP: each halving of the seconds left adds %.2f beats a second (%.2f an e-fold, %.2f to %.2f with whole moods redrawn, not proven); %d climbs with a step of their own, %d days; two in three climbs %.2f to %.2f; by eighths of the record %s' % (HALF * mid(q, d), mid(q, d), lo, hi, ok.sum(), len(set(d[ok])), *np.quantile(q[ok], [.16, .84]), ' '.join('%.2f' % x for x in Laws(C).step))); looked += 1
    yr = 1858.88 + d / 365.25; F = RE(); L0 = F['lights']()[0]; out = np.array([np.log(max(L0[u][1].sum(), 1e-3)) if u in L0 and L0[u][0] >= 100 else np.nan for u in d]); W = {'how far it sank': (s, (2, 2.5, 3, 3.5, 4, 4.5, 5, 5.5, 9)), 'the day\'s release beat': (T['R'][i], (3.5, 6, 6.5, 7, 7.5, 8, 8.5, 9, 12)), 'its length, s': (T['n'][i], (60, 150, 250, 400, 600, 900, 1300, 9000)), 'the year': (yr, (1996, 1998, 2000, 2002, 2004, 2006, 2008, 2012)), 'light outside the dips, ln': (out, tuple(np.round(np.nanquantile(out, [0, .25, .5, .75]), 1)) + (99,)), 'bright (0, 1)': (T['bright'][i], (0, 1, 2)), 'start seen (0, 1)': (T['start'][i], (0, 1, 2)), 'first pointings, new ones (0, 1)': (T['new'][i], (0, 1, 2))}
    print('   split by ... step an e-fold in each part (days); rank day by day (chance, moods handed round)')
    for a, (nm, (x, e)) in enumerate(W.items()):
        U = np.unique(d[ok & np.isfinite(x)]); u = np.array([np.median(x[ok & (d == z)]) for z in U]); v = np.array([np.median(q[ok & (d == z)]) for z in U]); p = [((x >= y) & (x < z) & ok, y, z) for y, z in zip(e[:-1], e[1:])]; print('   %-34s' % nm + ' | '.join('%g to %g: %.2f (%d)' % (y, z, mid(q[m], d[m]), len(set(d[m]))) for m, y, z in p if m.sum() >= 5) + ('  || rank %+.2f (%.3f)' % F['handed'](u, v, U, 60 + a) if len(set(u)) > 2 else '')); looked += len(p) + 1
    n8, f8 = steps(C, lo=8, hi=45, need=20, span=1.)[:, 1], steps(C, lo=45, hi=250, need=20, span=1.)[:, 1]; rk = lambda a, b: (lambda m: np.corrcoef(*(np.argsort(np.argsort(z[m])).astype(float) for z in (a, b)))[0, 1])(np.isfinite(a) & np.isfinite(b)); same = d[1:] == d[:-1]
    print('IS THE STEP A DIP\'S OWN? near half (45 to 8 s) %.2f, far half (250 to 45 s) %.2f; the two halves of one climb go together %+.2f on %d; one climb with the next of its day %+.2f on %d pairs' % (mid(n8, d), mid(f8, d), rk(n8, f8), (np.isfinite(n8) & np.isfinite(f8)).sum(), rk(np.where(same, q[:-1], np.nan), q[1:]), (same & ok[1:] & ok[:-1]).sum())); looked += 4
    m = ok & (q > .1); h, l = np.log(X[m, 2]), np.log(q[m]); e = d[m]; a, b = ups(h, l, e); lo, hi = redrawn(lambda j, z: ups(h[j], l[j], z), e); print('DO BEATS ADD OR MULTIPLY? the step goes as the climb\'s height to the %+.2f [%.2f, %.2f] from day to day (0 = they add, 1 = they multiply), and to the %+.2f [%.2f, %.2f] inside a day' % (b, lo[1], hi[1], a, lo[0], hi[0])); looked += 2
    b = np.array([low_at(nu) for _, nu, n in C]); up = np.array([n for _, _, n in C]) - b; rel = np.array([np.median(nu[-25:-10]) for _, nu, _ in C]); own = rel - T['low'][i]; m = own > .5; x, y = ups(own[m], np.log(up[m]), d[m]); print('HOW DEEP AGAINST HOW LONG BACK UP: ln seconds from the bottom to the jump go up by %.2f a beat a second climbed inside a day, %.2f across days (the one step alone would say %.2f)' % (x, y, 1 / STEP)); looked += 2
    print('things looked at: %d' % looked)

if mode == 'light':
    T, N = rows(); D = T['day']; E = lit(); C = climbs(T, N); i = np.array([c[0] for c in C]); d = D[i]; s = T['sank'][i]; J = range(2, 20); looked = 0; Y = []; S = []
    for j, nu, n in C:
        a, e = part(nu, n); L = (n - np.arange(a, e)).astype(float); v = nu[a:e]; x = E[j][:, a:e]; g = np.isfinite(x).all(0); W = np.vstack([x[:3], x[:3].sum(0), x[3:].sum(0)]); Y.append([binned(ED, L[g], y[g] / v[g]) for y in W]); S.append([own_step(L[g], np.log(np.maximum(y[g], 1e-30)))[1] if g.sum() > 40 else np.nan for y in dict(zip(WHAT, (v, *W[:4]))).values()])
    Y, S = np.array(Y), np.array(S); print('WHAT ONE BEAT IS WORTH ON THE WAY UP: %d climbs that sank 2 or more, %d days, middle day; 1e-12 joules a square meter at Earth a beat, detector background off, no distance' % (len(C), len(set(d)))); print('   %-52s' % 'seconds left to the jump' + ' '.join('%5.0f' % MID[j] for j in J))
    for q, nm in enumerate((*('%s (%s)' % z for z in zip(BAND, WAVE)), 'all light 2.5 to 60 keV')): print('   %-52s' % nm + ' '.join('%5.2f' % (1e12 * mid(Y[:, q, j], d)) for j in J)); looked += len(J)
    print('   %-52s' % 'photons a square meter a beat' + ' '.join('%5.0f' % mid(Y[:, 4, j], d) for j in J)); looked += len(J); print('   %-52s' % 'the mean photon, keV' + ' '.join('%5.2f' % mid(Y[:, 3, j] / Y[:, 4, j] / 1.602e-16, d) for j in J)); looked += len(J)
    print('   %-52s' % 'its wave, angstrom' + ' '.join('%5.2f' % (12.398 * 1.602e-16 / mid(Y[:, 3, j] / Y[:, 4, j], d)) for j in J)); looked += len(J)
    print('\nON BOTH SIDES OF 12 MAY 2000, when detector 0 lost its outer gas layer (since then it can count electrons as light): one beat\'s worth at %s s left, then what each halving multiplies' % ', '.join('%.0f' % MID[j] for j in (19, 16, 13, 9, 5, 2)))
    for nm, m in (('before', d < 51676), ('after', d >= 51676)): print('   %-6s %3d climbs, %3d days: ' % (nm, m.sum(), len(set(d[m]))) + ' | '.join('%s %s, x%.2f' % (b, ' '.join('%.2f' % (1e12 * mid(Y[m][:, q, j], d[m])) for j in (19, 16, 13, 9, 5, 2)), np.exp(HALF * mid(S[m][:, q + 1], d[m]))) for q, b in enumerate(('soft', 'middle', 'hard', 'all light')))); looked += 28
    print('\nTHE SAME CLIMBS ALL THE WAY (each climb\'s own level off): one beat\'s worth over its worth at 20 s left'); r = int(np.argmin(abs(MID - 20)))
    for q, nm in enumerate((*BAND, 'all light', 'photons')): f, _, sg, c = common(np.log(Y[:, q])); print('   %-20s' % nm + ' '.join('x%4.2f' % np.exp(f[j] - f[r]) for j in J) + '   | spread of a climb ' + ' '.join('%.2f' % sg[j] for j in (5, 9, 13, 16))); looked += len(J)
    print('   (spread of a climb, in e-folds, at %s s left)' % ', '.join('%.0f' % MID[j] for j in (5, 9, 13, 16)))
    print('\nONE BEAT\'S WORTH, KIND BY KIND, middle of the stretch: 1e-12 J a square meter, soft + middle + hard = all; the beat; the light, 1e-11 watts a square meter; two in three days')
    for nm, k in (('slow days', (T['stand'] == 1) & (T['R'] < SLOW)), ('sank under 0.5', seen(T) & (T['sank'] < .5)), ('sank 0.5 to 1', seen(T) & (T['sank'] >= .5) & (T['sank'] < 1)), ('sank 1 to 2', seen(T) & (T['sank'] >= 1) & (T['sank'] < 2)), ('sank 2 to 4', seen(T) & (T['sank'] >= 2) & (T['sank'] < 4)), ('sank 4 or more', seen(T) & (T['sank'] >= 4))):
        I = np.flatnonzero(k); m = [slice(int(.25 * len(N[z])), max(int(.75 * len(N[z])), int(.25 * len(N[z])) + 5)) for z in I]; b = np.array([N[z][y].mean() for z, y in zip(I, m)]); e = np.array([np.nanmean(E[z][:3, y], 1) for z, y in zip(I, m)]); w = 1e12 * e / b[:, None]; z = daily(w.sum(1), D[I]); print('   %-15s %4d on %3d days: %.2f + %.2f + %.2f = %.2f (%.2f to %.2f) | beat %.2f | light %.2f' % (nm, len(I), len(z), *(mid(w[:, q], D[I]) for q in range(3)), np.median(z), *np.quantile(z, [.16, .84]), mid(b, D[I]), 1e11 * mid(e.sum(1), D[I]))); looked += 6
    print('\nEACH HALVING OF THE SECONDS LEFT (250 to 8 s) multiplies: ' + ', '.join(WHAT) + '; and one beat\'s worth of all light')
    for nm, lo, hi in (('sank 2 or more', 2, 99), ('sank 2 to 3', 2, 3), ('sank 3 to 4', 3, 4), ('sank 4 to 5', 4, 5), ('sank 5 or more', 5, 99)):
        m = (s >= lo) & (s < hi); f = lambda j, e: [mid(S[m][j, q], e) for q in range(5)] + [mid(S[m][j, WHAT.index('all light')] - S[m][j, WHAT.index('the beat')], e)]; r = f(np.arange(m.sum()), d[m]); a, b = redrawn(f, d[m], 300); print('   %-16s %3d climbs, %3d days: ' % (nm, m.sum(), len(set(d[m]))) + ' | '.join('x%.2f [%.2f, %.2f]' % tuple(np.exp(HALF * np.array(z))) for z in zip(r, a, b))); looked += 6
    print('   (ranges: whole moods redrawn, not proven)')
    b = np.array([low_at(nu) for _, nu, _ in C]); k = {'at the bottom': [slice(max(x - 7, 0), x + 8) for x in b], 'letting go, 25 to 10 s before': [slice(n - 25, n - 10) for _, _, n in C]}; V = {w: np.array([[np.nanmean(E[j][q, z]) / nu[z].mean() for q in range(3)] for (j, nu, n), z in zip(C, Z)]) for w, Z in k.items()}; print('\nBOTTOM TO RELEASE, one beat\'s worth, 1e-12 J a square meter: soft + middle + hard = all')
    for nm, lo, hi in (('sank 2 to 3', 2, 3), ('sank 3 to 4', 3, 4), ('sank 4 to 5', 4, 5), ('sank 5 or more', 5, 99), ('sank 2 or more', 2, 99)):
        m = (s >= lo) & (s < hi); o = [[1e12 * mid(V[w][m, q], d[m]) for q in range(3)] + [1e12 * mid(V[w][m].sum(1), d[m])] for w in k]; print('   %-15s ' % nm + ' -> '.join('%.2f + %.2f + %.2f = %.2f' % tuple(x) for x in o) + ' | hard %+.2f, soft and middle %+.2f, all %+.2f (middle of each dip\'s own change)' % tuple(1e12 * mid(z, d[m]) for z in ((V['letting go, 25 to 10 s before'] - V['at the bottom'])[m, 2], (V['letting go, 25 to 10 s before'] - V['at the bottom'])[m, :2].sum(1), (V['letting go, 25 to 10 s before'] - V['at the bottom'])[m].sum(1)))); looked += 11
    print('things looked at: %d' % looked)

@functools.lru_cache(None)
def folds(): T, N = rows(); return Laws(climbs(T, N, 1.))
@functools.lru_cache(None)
def when():
    None
    return np.array([q['tt'] + (s['t0'] - q['a']) / 86400. for q in RE()['EV']()['every']() for s in q['stretch']])
def off_by(a):
    None
    i, back = a; T, N = rows(); D = T['day']; k = seen(T); F = folds().F[fold_of()[D[i]]][0]; n = int(T['n'][i]); nu = N[i]; x = np.arange(*part(nu, n)); L = (n - x - back).astype(float); v = nu[x]; u = (L >= 20) & (L <= 150); o = [np.nan] * 4
    if u.sum() < 60: return (i, back, *o)
    z = np.arange(-60, 601, 3.); G = np.array([np.interp(np.log(np.maximum(L[u] + y, 3.5)), *F) for y in z]); f0 = np.interp(np.log(PIVOT), *F); say = lambda h: float(z[np.argmin((((v[u] - G) - ((v[u] - G).mean(1, keepdims=True) if h is None else h - f0)) ** 2).sum(1))]); o[0] = say(None); O = np.flatnonzero(k & (D == D[i])); O = O[O != i]; P = O[T['sank'][O] >= 2]
    if len(O): o[1] = say(np.median(T['rel'][O]))
    if len(P): o[2] = say(np.median(T['rel'][P]))
    j = k & (T['sank'] >= 2) & (T['n'] >= 60) & (D != D[i]); o[3] = say(mid(T['rel'][j], D[j])); return (i, back, *o)
def ahead(i):
    None
    T, N = rows(); D = T['day']; w0 = when(); k = seen(T) & (w0 < w0[i]) & (w0 > w0[i] - 3.5); nu, n = N[i], int(T['n'][i]); O = []
    if not k.any(): return O
    R = np.median(T['rel'][k]); m = np.convolve(nu, np.ones(15) / 15, 'valid'); lo = np.minimum.accumulate(m); at = np.maximum.accumulate(np.where(m == lo, np.arange(len(m)), 0))
    for x in range(40, min(len(nu), n) - 2, 5):
        j = x - 15; b = at[j] + 7; w = min(80, int(.6 * (x - b)))
        if R - lo[j] < 2 or m[j] - lo[j] < 1 or w < 20: continue
        h = w // 2; rise = nu[x - h:x].mean() - nu[x - w:x - w + h].mean(); L = np.exp(np.arange(0, 8, .05)); c = STEP * (np.log((L[:, None] + w - h + np.arange(h)).clip(1)).mean(1) - np.log((L[:, None] + np.arange(h)).clip(1)).mean(1)); p = float(np.exp(np.interp(-rise, -c, np.log(L)))) if rise > 0 else np.inf; q = float(PIVOT * np.exp((R - nu[x - 10:x].mean()) / STEP)); O.append((i, x, n - x, T['end'][i], min(p, 3000.), min(q, 3000.), float(np.sqrt(min(p, 3000.) * min(q, 3000.)))))
    return O
if mode == 'release':
    T, N = rows(); D = T['day']; J = [c[0] for c in climbs(T, N)]; B = (0, 30, 60, 100, 150); R = np.array(many(off_by, [(i, b) for b in B for i in J], 40), float); looked = 0; q = lambda x: 'middle %+4.0f, two in three %+4.0f to %+4.0f, half-spread %3.0f' % (np.median(x), *np.quantile(x, [.16, .84]), 1.4826 * np.median(abs(x - np.median(x))))
    print('WHERE EACH PUTS THE JUMP: seconds it says are still to come less the seconds that were (a call of more than 600 s stands at 600). The curve is from other moods; %d climbs that sank 2 or more' % len(J))
    for b in B:
        m = (R[:, 1] == b) & np.isfinite(R[:, 2:6]).all(1); print('   read %d to %d s before the jump, %d climbs, %d days' % (150 + b, 20 + b, m.sum(), len(set(D[R[m, 0].astype(int)]))))
        for j, nm in enumerate(('the pace alone, its height free', 'the height of the day\'s other stretches', 'the height of the day\'s other dips', 'one height for the hole')): print('      %-42s %s' % (nm, q(R[m, 2 + j] - b))); looked += 1
    K = np.flatnonzero((T['stand'] == 1) & (T['R'] >= SLOW)); A = np.array([o for O in many(ahead, [int(i) for i in K], 60) for o in O]); print('\nCALLED AHEAD with what was known by then: the curve\'s one step, the dip\'s own past seconds, and the releases of the 3.5 days before it. Once a dip has sunk by 2 and come back by 1: %d moments in %d stretches, %d days (of %d standing stretches that sank 2 or more, %d had no release in the 3.5 days before). First time a stretch says it; stretches the pointing cut off count as at least that long' % (len(A), len(set(A[:, 0])), len(set(D[A[:, 0].astype(int)])), (T['sank'][K] >= 2).sum(), sum(not (seen(T) & (when() < when()[i]) & (when() > when()[i] - 3.5)).any() for i in K[T['sank'][K] >= 2])))
    def wait(x, e, qs=(.5, .16, .84)): o = np.argsort(x); x, e = x[o], e[o]; S = np.cumprod(1 - e / (len(x) - np.arange(len(x)))); return [x[np.argmax(S <= 1 - z)] if (S <= 1 - z).any() else np.inf for z in qs]
    for c, nm in ((4, 'by its pace'), (5, 'by its height'), (6, 'by both')):
        print('   ' + nm);
        for a, b in ((4, 12), (12, 20), (20, 30), (30, 45), (45, 70), (70, 100), (100, 150), (150, 250), (250, 500)):
            m = np.flatnonzero((A[:, c] >= a) & (A[:, c] < b));
            if len(m) < 30: continue
            f = m[np.unique(A[m, 0], return_index=True)[1]]; w = wait(A[f, 2], A[f, 3]); print('      says %3d to %3d s: %3d stretches | came after %4.0f s, two in three %4.0f to %4.0f | still quiet at three times the call %2.0f in 100' % (a, b, len(f), *w, 100 * np.mean(A[f, 2] > 3 * A[f, c]))); looked += 1
    g = np.random.default_rng(5); pick = np.array([g.choice(np.flatnonzero(A[:, 0] == i)) for i in np.unique(A[:, 0])]); print('   one moment a stretch, drawn at random (%d): what came over what was said, middle and two in three' % len(pick))
    for nm, c in (('by its pace', A[pick, 4]), ('by its height', A[pick, 5]), ('by both', A[pick, 6]), ('no caller, one number for all', np.full(len(pick), wait(A[pick, 2], A[pick, 3])[0]))): w = wait(A[pick, 2] / c, A[pick, 3]); print('      %-30s x%.2f (x%.2f to x%.2f)' % (nm, *w)); looked += 1
    print('things looked at: %d' % looked)

if mode == 'apart':
    T, N = rows(); D = T['day']; E = lit(); looked = 0; k = seen(T); books(T, k & (T['n'] >= 60) & (T['sank'] >= 1), 'GRS 1915+105, the countdown'); J = range(3, 13); f17 = lambda nu: np.median(nu[-25:-10])
    print('\nSANK UNDER 1, AND UNDER 60 s: the last minute, beat less its own beat 25 to 10 s before the jump. A stretch can only follow the countdown from where its own bottom meets it'); print('   %-26s' % 'seconds left' + ' '.join('%6.0f' % MID[j] for j in J) + '   stretches, days'); print('   %-26s' % 'the countdown' + ' '.join('%6.2f' % (-STEP * np.log(MID[j] / PIVOT)) for j in J))
    def tail(m):
        Y = np.array([binned(ED, (int(n) - np.arange(len(nu)))[len(nu) // 3:].astype(float), nu[len(nu) // 3:] - f17(nu)) for nu, n in ((N[i], T['n'][i]) for i in np.flatnonzero(m) if len(N[i]) >= 40)]); d = D[np.flatnonzero(m)[[len(N[i]) >= 40 for i in np.flatnonzero(m)]]]; return ' '.join('%6.2f' % mid(Y[:, j], d) if np.isfinite(Y[:, j]).sum() >= 8 else '     -' for j in J) + '   %5d, %3d' % (len(Y), len(set(d)))
    for a, b in ((-9, 0), (0, .25), (.25, .5), (.5, .75), (.75, 1), (1, 1.5), (1.5, 2), (2, 99)): print('   %-26s' % ('sank %s, 60 s or more' % ('under 0' if a == -9 else '2 or more' if b == 99 else '%g to %g' % (a, b))) + tail(k & (T['n'] >= 60) & (T['sank'] >= a) & (T['sank'] < b))); looked += len(J)
    for a, b in ((-9, .5), (.5, 1), (1, 99)): m = k & (T['n'] < 60) & (T['sank'] >= a) & (T['sank'] < b); print('   %-26s' % ('under 60 s, sank %s' % ('under 0.5' if a == -9 else '1 or more' if b == 99 else '%g to %g' % (a, b))) + tail(m)); looked += len(J)
    m = (T['stand'] == 1) & (T['end'] == 1) & (T['R'] < SLOW); C = [(i, N[i], int(T['n'][i])) for i in np.flatnonzero(m & (T['n'] >= 60))]; X = steps(C); d = D[[c[0] for c in C]]; print('\nSLOW DAYS, release beat under %.1f a second: %d stretches on %d days; %d with a step of their own, middle day %.2f an e-fold (the hole\'s %.2f), as a share of its height %.2f (the hole\'s %.2f)' % (SLOW, m.sum(), len(set(D[m])), np.isfinite(X[:, 1]).sum(), mid(X[:, 1], d), STEP, mid(X[:, 1] / X[:, 0], d), STEP / 7.3)); looked += 2
    m = (T['stand'] == 1) & (T['end'] != 1) & (T['R'] >= SLOW); last = np.array([nu[-15:].mean() if len(nu) >= 15 else np.nan for nu in N]); x = (last - T['R'])[m]; d = D[m]; z = T['sank'][m]; print('CUT OFF BY THE POINTING, no jump to count back from: %d. Those that had sunk 2 or more: %d; their beat when the pointing ended stood %.1f under the day\'s release on the middle day (half %.1f to %.1f), and %d of them (%.0f in 100) were already at it or past it; of the ones seen to jump, %.0f in 100 of all their seconds are' % (m.sum(), (z >= 2).sum(), -mid(x[z >= 2], d[z >= 2]), *(-np.nanquantile(x[z >= 2], [.75, .25])), np.nansum(x[z >= 2] >= 0), 100 * np.nanmean(x[z >= 2] >= 0), 100 * np.mean(np.concatenate([sm(N[i])[low_at(N[i]):] >= T['R'][i] for i in np.flatnonzero(k & (T['sank'] >= 2) & (T['n'] >= 60))])))); looked += 4
    C = (T['stand'] == 1) & (T['end'] != 1); K = (('a day that lets go at %g or more' % SLOW, C & (T['R'] >= SLOW)), ('a slow day', C & (T['R'] < SLOW)), ('a day on which no jump was seen', C & ~np.isfinite(T['R']))); assert sum(m.sum() for _, m in K) == C.sum()
    print('\nTHE JUMP NOT SEEN, every one of the %d, by the kind of day (middle day; two in three days). Drift = the last 15 s less the 15 s that ended 100 s earlier; those under 115 s have none and are counted. Beside them the ones that were seen to jump, read the same way at their jump' % C.sum())
    for nm, m in (*K, ('seen to jump, sank 2 or more', k & (T['sank'] >= 2)), ('seen to jump, sank under 2', k & (T['sank'] < 2)), ('seen to jump, a slow day', (T['stand'] == 1) & (T['end'] == 1) & (T['R'] < SLOW))):
        I = np.flatnonzero(m); d = D[I]; b = np.array([np.median(N[i]) for i in I]); g = np.array([min(len(N[i]), int(T['n'][i])) >= 115 for i in I]); r = np.array([N[i][-15:].mean() - N[i][-115:-100].mean() if u else np.nan for i, u in zip(I, g)]); y = np.array([np.log(np.nanmean(E[i][:3, -15:].sum(0)) / np.nanmean(E[i][:3, -115:-100].sum(0))) if u else np.nan for i, u in zip(I, g)]); w = np.array([np.ptp(np.quantile(sm(N[i]), [.16, .84])) / 2 for i in I]); q = lambda v: (mid(v, d), *np.quantile(daily(v, d), [.16, .84]))
        print('   %-36s %5d on %3d days, %4.0f s the middle one, %8d s in all | beat %.2f (%.2f to %.2f), wander inside one %.2f | drift of the beat %+.2f (%+.2f to %+.2f), of all light x%.3f (x%.3f to x%.3f); %d too short' % (nm, len(I), len(set(d)), mid(T['n'][I], d), T['n'][I].sum(), *q(b), mid(w, d), *q(r), *np.exp(q(y)), (~g).sum())); looked += 5
    print()
    for nm, m in (('no beat stands (silent)', T['stand'] == 0), ('a beat stands, sank under 1', k & (T['sank'] < 1)), ('a beat stands, sank 2 or more', k & (T['sank'] >= 2))):
        S, d = [], []
        for i in np.flatnonzero(m & (T['end'] == 1) & (T['n'] >= 60)):
            e = E[i][:3]; n = e.shape[1]; L = (n - np.arange(n)).astype(float); g = np.isfinite(e).all(0) & (L >= 6) & (L <= min(250, .7 * n)); S.append([own_step(L[g], np.log(np.maximum(y[g], 1e-30)), lo=6, need=25, span=.8)[1] if g.sum() >= 25 else np.nan for y in (e.sum(0), *e)]); d.append(D[i])
        S = np.array(S).reshape(-1, 4); d = np.array(d); print('THE LIGHT\'S OWN COUNTDOWN, %-32s %5d stretches, %3d days: each halving of the seconds left multiplies all light x%.3f, soft x%.3f, middle x%.3f, hard x%.3f' % (nm, np.isfinite(S[:, 0]).sum(), len(set(d[np.isfinite(S[:, 0])])), *(np.exp(HALF * mid(S[:, q], d)) for q in range(4)))); looked += 4
    print('things looked at: %d' % looked)

@functools.lru_cache(None)
def kit():
    None
    T, N = rows(); C = climbs(T, N); Q = Laws(C); W = []; S = []; x01 = np.linspace(0, 1, 41)
    for (i, nu, n), f in zip(C, Q.fold):
        a, e = part(nu, n); b = low_at(nu); m = sm(nu); x = np.linspace(b, e - 1, 41).astype(int); S.append((m[x] - m[b]) / max(np.median(nu[-25:-10]) - m[b], .5)); L = np.maximum(n - np.arange(len(nu)), 1).astype(float); w = np.where((L >= 8) & (L <= 250) & (np.arange(len(nu)) >= a), 1 / L, 0)
        if (w > 0).sum() < 40 or np.ptp(np.log(L[w > 0])) < 1.2: continue
        X = np.log(L / PIVOT); y = nu - np.interp(np.log(np.maximum(L, 3.5)), *Q.F[f][0]); mx, my = (X * w).sum() / w.sum(), (y * w).sum() / w.sum(); y = y - my - ((X - mx) * (y - my) * w).sum() / ((X - mx) ** 2 * w).sum() * (X - mx); W.append(np.r_[y[-1], y[::-1][:n - a]])
    return C, Q, W, np.array([len(w) for w in W]), x01, np.nanmedian(np.array(S), 0)
WORLDS = (('one curve, beats add', 0), ('one curve, beats add', .2), ('one curve, beats multiply', 0), ('one curve, beats multiply', .2), ('the log countdown, one step', 0), ('the log countdown, one step', .2), ('one climb stretched to each dip', 0), ('their 3/7 as printed', 0), ('straight up in time', 0), ('wanders up to a line and goes', 0))
def world(nm, tilt, seed):
    None
    T, _ = rows(); C, Q, W, LEN, x01, S = kit(); g = np.random.default_rng([WORLDS.index((nm, tilt)), seed]); O = []; F = Q.F[0]
    for i, nu, n in C:
        m = len(nu); L = np.maximum(n - np.arange(m), 1).astype(float); b = low_at(nu); lo = T['low'][i]; r = np.median(nu[-25:-10]); X = np.log(np.maximum(L, 3.5) / PIVOT); t = np.exp(tilt * g.normal()); c = lambda q: np.interp(np.log(np.maximum(L, 3.5)), *F[q]) - np.interp(np.log(PIVOT), *F[q])
        if nm == 'one curve, beats add': y = r + t * c(0)
        elif nm == 'one curve, beats multiply': y = r * np.exp(t * c(1))
        elif nm == 'the log countdown, one step': y = r - STEP * t * X
        elif nm == 'one climb stretched to each dip': y = lo + (r - lo) * np.interp(np.clip((np.arange(m) - b) / max(n - b, 1), 0, 1), x01, S)
        elif nm == 'their 3/7 as printed': a, e = part(nu, n); l = L[a:e]; k, z = printed(nu[a:e], l, 1 / l); y = k * (L + z) ** P37
        elif nm == 'straight up in time': y = lo + (r - lo) * np.clip((np.arange(m) - b) / max(n - b, 1), 0, 1)
        else: y = r + .8 - np.sqrt(((.13 * np.cumsum(g.normal(size=(3, m)), 1)) ** 2).sum(0))[np.clip((L - 1).astype(int), 0, m - 1)]
        w = W[g.choice(np.flatnonzero(LEN >= min(n - b, LEN.max() * .6)))]; w = np.concatenate([w, w[::-1]] * int(np.ceil((n + 2) / (2 * len(w))))); y = np.maximum(y, lo) + w[np.clip(L.astype(int), 0, len(w) - 1)]; O.append((i, np.clip(np.where(np.arange(m) < b, np.maximum(y, sm(nu)), y), 1.5, 12.), n))
    return O
DEEPER = ((2, 3), (3, 4), (4, 5), (5, 99))
def profile(C):
    None
    T, _ = rows(); D = T['day']; _, R = race(C); i = np.array([c[0] for c in C]); d = D[i]; s = T['sank'][i]; X = steps(C); q = X[:, 1]; m = np.isfinite(q) & (q > .1); a, b = ups(np.log(X[m, 2]), np.log(q[m]), d[m]); return [mid(r[:, 1 + j], D[r[:, 0].astype(int)]) for r in R for j in range(len(NAMES))] + [mid(q[(s >= x) & (s < y)], d[(s >= x) & (s < y)]) for x, y in DEEPER] + [b, a]
def sown(a): return a[0], a[1], profile(world(*a))
if mode == 'plant':
    n = 12; T, N = rows(); H0 = np.array(profile(climbs(T, N))); O = many(sown, [(w, t, s) for w, t in WORLDS for s in range(n)]); K = len(NAMES); print('PLANTED WORLDS, %d of each, on the real seconds, bottoms and release beats, each climb wearing another dip\'s wobble. Columns: %s' % (n, '; '.join('%d %s' % (j + 1, x) for j, x in enumerate(NAMES))))
    f = lambda M: 'far says near ' + ' '.join('%4.2f' % x for x in M[:K]) + ' | near says far ' + ' '.join('%4.2f' % x for x in M[K:2 * K]) + ' | step by depth ' + ' '.join('%4.2f' % x for x in M[2 * K:2 * K + 4]) + ' | step on height: days %+.2f, inside %+.2f' % tuple(M[-2:]); print('%-48s' % 'THE HOLE' + f(H0)); use = np.r_[0:K, K:2 * K - 2, 2 * K - 1]; looked = 0
    for w, t in WORLDS: M = np.array([o[2] for o in O if o[:2] == (w, t)]); m = np.nanmedian(M, 0); first = [NAMES[j] for j in np.nanargmin(M[:, :K], 1)]; print('%-48s' % (w + (', steps own by %d in 100' % (100 * t) if t else '')) + f(m) + ' | off the hole\'s misses by %.0f in 100 | closest law: %s' % (100 * (np.exp(np.sqrt(np.mean((np.log(m[use]) - np.log(H0[use])) ** 2))) - 1), ', '.join('%s %d of %d' % (x, first.count(x), n) for x in sorted(sorted(set(first)), key=first.count, reverse=True)))); print('%-48s' % '   the hole\'s step by depth and on height, seen in the draws: %s' % ', '.join('%.2f to %.2f' % tuple(np.quantile(M[:, 2 * K + j], [0, 1])) for j in range(6))); looked += 2 * K + 6
    print('things looked at: %d' % looked)
@functools.lru_cache(None)
def places():
    None
    W = H + '/raw/grs1915/xte/'; F = {os.path.basename(p)[:-4]: W + f + 'cache/' for f in ('', 'more/', 'unseen/', 'all/') for p in sorted(glob.glob(W + f + 'cache/*.npz'))}; return [(q['obs'], int(s['t0']), F.get(q['obs'])) for q in RE()['EV']()['every']() for s in q['stretch']]
def onlight(a):
    None
    i, w = a; T, N = rows(); DI = lib('grs1915_dips.py'); o, t0, K = places()[i]; DI['K'] = K; FS = 128; F, _, _, _, on = DI['light'](o); j1 = t0 + int(T['n'][i]); A, B = j1 - 320, min(j1 + 20, len(F))
    if A < 0: return None
    g = np.random.default_rng([i, w]); n = B - A; m = np.convolve(np.pad(np.nan_to_num(F * on, nan=np.nanmedian(F * on))[A:B], 1, mode='edge'), np.ones(3) / 3, 'valid'); s = np.arange(A, B); L = np.maximum(j1 - s, 1).astype(float); r = np.median(N[i][-25:-10]); nu = (np.full(n, max(r - 1.5, 2.)), np.where(s < j1, r - STEP * np.log(np.maximum(L, 2) / PIVOT), r + 1.5), np.maximum(r - 2.4 * L / 250., r - 2.4))[w]; nu = np.clip(nu, 1.6, 11.); t = np.arange(n * FS) / FS; v = np.interp(t, np.arange(n) + .5, nu)
    def hum(v, dv):
        z = np.zeros(len(v), complex); e = g.normal(size=len(v)) + 1j * g.normal(size=len(v)); k = np.exp(-np.pi * dv / FS); r = np.exp(2j * np.pi * v / FS) * k; s0 = np.sqrt(1 - k ** 2); c = 0j
        for b in range(len(v)): c = c * r[b] + s0[b] * e[b]; z[b] = c
        return z.real
    y = np.interp(t, np.arange(n) + .5, m) / FS * np.exp(.12 * hum(v, v / 8.) + .084 * hum(np.zeros(len(v)), np.full(len(v), 3.))); x = g.poisson(np.maximum(y, 0)).astype(np.float32); S, f = DI['spectra'](x, np.ones(len(x), bool)); return i, w, L[s < j1], (DI['ridge'](S, f, 0, n)[0] - nu)[s < j1]
if mode == 'tracker':
    T, N = rows(); D = T['day']; g = np.random.default_rng(3); I = np.flatnonzero(seen(T) & (T['n'] >= 330) & (T['sank'] >= 3)); P = [int(g.choice(I[D[I] == u])) for u in g.permutation(np.unique(D[I]))[:36]]; O = [o for o in many(onlight, [(i, w) for i in P for w in range(3)]) if o]; E = (4, 6, 8, 11, 15, 20, 30, 45, 70, 110, 180, 300); print('THE TRACKER ON KNOWN BEATS, put on the real light before %d real jumps on %d days, %d plants. Read less true, beats a second: middle (spread), by seconds left' % (len({o[0] for o in O}), len({D[o[0]] for o in O}), len(O))); print('   %-20s' % '' + ' '.join('%5d-%-5d' % z for z in zip(E[:-1], E[1:])))
    for w, nm in enumerate(('a steady beat', 'the countdown', 'straight up in time')): X = np.array([[o[3][(o[2] >= a) & (o[2] < b)].mean() for a, b in zip(E[:-1], E[1:])] for o in O if o[1] == w]); print('   %-20s' % nm + ' '.join('%+5.2f(%.2f)' % (np.median(X[:, j]), 1.4826 * np.median(abs(X[:, j] - np.median(X[:, j])))) for j in range(X.shape[1])))
    print('things looked at: %d' % (3 * (len(E) - 1)))
