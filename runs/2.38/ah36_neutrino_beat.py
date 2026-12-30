# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

None
import os, sys, json, time
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS', 'MKL_NUM_THREADS'): os.environ[_k] = '1'
from concurrent.futures import ProcessPoolExecutor
import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); D = H + '/raw/ah36/nu/'; mode = (sys.argv[1:] or ['none'])[0] if __name__ == '__main__' else 'none'; K = 2.534; DG = np.round(np.concatenate([np.arange(-.1, .4001, .01), np.arange(.45, 1.21, .05)]), 3); SIZES = (0., .002, .006, .042, .055, .108, .144, .169)
E0 = 4.
def damp(phi, d, e=None): return np.exp(-d * phi * (1 if e is None else e / E0)) * np.cos(phi)

KL = np.loadtxt(D + 'EnergySpectrum_0.1MeVbin_4th_result.dat'); EP, SEEN, FREE, PRINTED, ACC, ALN, LI, GU, GT = KL.T
PLANT = {'Kashiwazaki': (24.3, 160), 'Ohi': (13.7, 179), 'Takahama': (10.2, 191), 'Hamaoka': (10.6, 214), 'Tsuruga': (4.5, 138), 'Shika': (1.6, 88), 'Mihama': (4.9, 146), 'Fukushima-1': (14.2, 349), 'Fukushima-2': (13.2, 345), 'Tokai': (3.3, 295), 'Shimane': (3.8, 401), 'Ikata': (6.0, 561), 'Genkai': (10.1, 755), 'Onagawa': (6.5, 431), 'Tomari': (3.3, 783), 'Sendai': (5.3, 830), 'Ulchin': (11.2, 750), 'Kori': (8.9, 700)}
PW, PL = np.array(list(PLANT.values()), float).T; SH0 = PW / PL ** 2; SH0 /= SH0.sum()
FE = np.arange(.905, 9.2, .01); SF = np.interp(FE, EP, FREE, right=0); SF = np.where(FE > 8.45, FREE[-1] * np.exp(-(FE - 8.45) * 4), SF)
def smear(blur):
    s = blur * np.sqrt(FE); M = np.exp(-.5 * ((EP[:, None] - FE) / s) ** 2) / s; M *= SF; return M
def klbeat(dm, d, sh, blur=.064, M=None, far=False):
    M = smear(blur) if M is None else M; c = sum(w * damp(K * dm * L * 1e3 / (FE + .784), d, FE + .784 if far else None) for w, L in zip(sh, PL)); return (M @ c) / M.sum(1)
def printed(sh, blur=.064):
    t = .436; A = 4 * t / (1 + t) ** 2; c = klbeat(7.49e-5, 0., sh, blur); return .968 ** 2 * (1 - A / 2 * (1 - c)) + .032 ** 2
def spread():
    from scipy.optimize import least_squares
    w = np.sqrt(np.maximum(PRINTED, .3)); r = PRINTED / FREE; f = lambda p: np.concatenate([(printed(SH0 * np.exp(p[:-1]) / (SH0 * np.exp(p[:-1])).sum()) * np.exp(p[-1]) - r)[4:] * w[4:] * 6, p[:-1] / .3, [p[-1] / .02]]); s = least_squares(f, np.zeros(len(PL) + 1)); sh = SH0 * np.exp(s.x[:-1]); return sh / sh.sum(), float(np.exp(s.x[-1]))
class Kam:
    def __init__(o, blur=1., size=1., raw=False, dm=None, dg=DG, far=False):
        o.size = size; o.blur = .064 * blur; o.sh, o.trim = (SH0, 1.) if raw else spread(); o.dm = np.linspace(6.0e-5, 9.2e-5, 33) if dm is None else dm; M = smear(.064 * blur); o.C = np.array([[klbeat(m, d, o.sh, M=M, far=far) for d in dg] for m in o.dm]) * FREE * size; sl = np.gradient(PRINTED, EP) * EP * .012; o.fix = (ACC + ALN + LI) * size; o.X = np.stack([FREE * size, GU * size, GT * size, ALN * size, LI * size, ACC * size, sl * size], 1); o.pen = np.array([0, 0, 0, 1 / .11, 1 / .3, 1 / .02, 1.]) ** 2
    def fit(o, n, wall=False):
        T = o.C.reshape(-1, len(EP)); G = len(T); X = np.concatenate([np.broadcast_to(o.X, (G,) + o.X.shape), T[:, :, None]], 2); q = X.shape[2]; b = np.zeros((G, q)); b[:, 0] = .55; b[:, 1:3] = 1; b[:, -1] = .3; P = np.zeros((q, q)); P[range(3, 7), range(3, 7)] = o.pen[3:]; v = np.zeros(q); v[0] = v[-1] = 1; P += np.outer(v, v) / .041 ** 2; t = np.zeros(q); t += v / .041 ** 2
        for _ in range(9): mu = np.maximum(o.fix + np.einsum('gbq,gq->gb', X, b), .02); W = 1 / np.maximum(mu, .02); g = np.einsum('gbq,gb->gq', X, n * W - 1) - b @ P + t; S = np.einsum('gbq,gb,gbr->gqr', X, W, X, optimize=True) + P + np.eye(q) * 1e-6; b = b + np.linalg.solve(S, g[..., None])[..., 0]
        mu = np.maximum(o.fix + np.einsum('gbq,gq->gb', X, b), .02); c = 2 * (mu - n + np.where(n > 0, n * np.log(np.maximum(n, 1e-9) / mu), 0)).sum(1) + (b @ P * b).sum(1) - 2 * b @ t + 1 / .041 ** 2; return c.reshape(o.C.shape[:2]), b.reshape(o.C.shape[:2] + (q,)), mu.reshape(o.C.shape[:2] + (-1,))
    def lay(o, A, dm, d, g=None):
        mu = FREE * o.size * (1 - A / 2) + A / 2 * klbeat(dm, d, o.sh, o.blur) * FREE * o.size + o.fix + (GU + GT) * o.size; return mu if g is None else g.poisson(mu).astype(float)

LD = np.array([[362.38, 371.76, 903.47, 817.16, 1353.62, 1265.32], [357.94, 368.41, 903.35, 816.90, 1354.23, 1265.89], [1332.48, 1358.15, 467.57, 489.58, 557.58, 499.21], [1337.43, 1362.88, 472.97, 495.35, 558.71, 501.07], [1919.63, 1894.34, 1533.18, 1533.63, 1551.38, 1524.94], [1917.52, 1891.98, 1534.92, 1535.03, 1554.77, 1528.05], [1925.26, 1899.86, 1538.93, 1539.47, 1556.34, 1530.08], [1923.15, 1897.51, 1540.67, 1540.87, 1559.72, 1533.18]]); W6, W8 = np.array([2.082, 2.874, 2.516, 2.554, 2.825, 1.976]), np.array([2.514, 2.447, 2.566, 2.519, 2.519, 2.550]); AD = {(0, 0): (0, 1), (0, 1): (0, 1), (0, 2): (1,), (1, 0): (2,), (1, 1): (2, 3), (1, 2): (2, 3), (2, 0): (4, 5, 6), (2, 1): (4, 5, 6, 7), (2, 2): (4, 5, 6, 7)}
class Daya:
    def __init__(o, blur=1., size=1., dm=None, dg=DG, far=False):
        o.blurred = blur != 1; o.dm = np.linspace(2.1e-3, 2.95e-3, 35) if dm is None else dm; B = [np.loadtxt(D + 'DayaBay_BackgroundSpectrum_EH%d_3158days.txt' % h).reshape(3, 26, 9) for h in (1, 2, 3)]; N = [np.loadtxt(D + 'DayaBay_IBDPromptSpectrum_EH%d_3158days.txt' % h) for h in (1, 2, 3)]; o.lo, o.hi = N[0][:, 0], N[0][:, 1]; o.key = [(h, p) for h in range(3) for p in range(3)]; o.n = np.concatenate([N[h][:, 3 + p] for h, p in o.key]) * size; o.pred = np.concatenate([N[h][:, 6 + p] for h, p in o.key]) * size; o.bg = np.concatenate([B[h][p][:, 3] for h, p in o.key]) * size; kinds = [np.concatenate([B[h][p][:, 4 + k] for h, p in o.key]) * size for k in range(5)]; o.grid = np.arange(.5, 12, .02); e = o.grid; tot = N[1][:, 7] / (o.hi - o.lo); S = np.interp(e, N[1][:, 2], tot); s = blur * e * np.sqrt(.016 ** 2 + .081 ** 2 / e + .026 ** 2 / e ** 2)
        from scipy.special import erf
        c = lambda x: .5 * (1 + erf((x[:, None] - e) / s / 2 ** .5)); o.M = (c(o.hi) - c(o.lo)) * S; o.M /= o.M.sum(1, keepdims=True); o.wt = []
        for h, p in o.key: w = (W6 if p == 0 else W8) / LD[list(AD[h, p])] ** 2; o.wt.append((w / w.sum(), LD[list(AD[h, p])]))
        s12 = np.sin(2 * np.arctan(.307 ** .5 / .693 ** .5)) ** 2; o.p21 = o.mean(lambda L: .9565 * s12 * np.sin(1.267 * 7.53e-5 * L / (e + .784)) ** 2); o.base = 1 - o.p21 - .0851 / 2 * (1 - o.beat(2.519e-3, 0.)); o.no = o.pred / o.base
        o.C = np.array([[o.beat(m, d, far) for d in dg] for m in o.dm]); o.sys(kinds)
    def mean(o, f): return np.concatenate([o.M @ sum(w[a, r] * f(L[a, r]) for a in range(len(L)) for r in range(6)) for w, L in o.wt])
    def beat(o, dm, d, far=False): return o.mean(lambda L: damp(K * dm * L / (o.grid + .784), d, o.grid + .784 if far else None))
    def sys(o, kinds):
        m = o.pred + o.bg; V = np.diag(m.astype(float)); h_ = np.repeat([k[0] for k in o.key], 26); p_ = np.repeat([k[1] for k in o.key], 26); add = lambda v, s: np.outer(v, v) * s ** 2
        for h in range(3): V += add(np.where(h_ == h, o.pred, 0), .0013 / 2 ** .5); sl = np.concatenate([np.gradient(o.pred[i * 26:(i + 1) * 26] / (o.hi - o.lo), (o.lo + o.hi) / 2) * (o.hi - o.lo) * (o.lo + o.hi) / 2 for i in range(9)]); V += add(np.where(h_ == h, sl, 0), .002 / 2 ** .5)
        for r in range(6): v = np.concatenate([np.full(26, w[:, r].sum()) for w, L in o.wt]) * o.pred; V += add(v, .006)
        for v, s in zip(kinds, (.01, .5, .45, .25, .15)):
            for h in range(3): V += add(np.where(h_ == h, v, 0), s)
        o.V0 = V.copy()
        for b in range(26):
            for p in range(3): v = np.where((np.arange(234) % 26 == b) & (p_ == p), o.pred, 0); V += add(v, 1.) if p == 0 else add(v, .003)
            v = np.where(np.arange(234) % 26 == b, o.pred, 0); V += add(v, 3.)
        o.V = V; o.I = np.linalg.inv(V); T = o.C.reshape(-1, 234); o.J = -.5 * o.no * (1 - T); o.JI = o.J @ o.I; o.JJ = (o.JI * o.J).sum(1); o.L0 = np.linalg.cholesky(o.V0)
    def fit(o, n):
        r = n - o.bg - o.no * (1 - o.p21); a = (o.JI @ r) / o.JJ; return (r @ o.I @ r - a ** 2 * o.JJ).reshape(o.C.shape[:2]), a.reshape(o.C.shape[:2])
    def lay(o, A, dm, d, g=None): no = model('db').no if o.dm is model('db').dm or o.blurred else o.no; mu = no * (1 - o.p21 - A / 2 * (1 - o.beat(dm, d))) + o.bg; return mu if g is None else mu + o.L0 @ g.normal(size=234)
def span(c, up=3.84):
    p = c.min(0); x = np.linspace(DG[0], DG[-1], 13001); from scipy.interpolate import CubicSpline; y = CubicSpline(DG, p)(x); y -= y.min(); k = y <= up; j = y.argmin(); q = np.where(x >= max(x[j], 0), y, 0); top = x[np.argmax(q > 2.71 + (y[np.argmin(abs(x))] if x[j] < 0 else 0))] if (q > 2.71 + (y[np.argmin(abs(x))] if x[j] < 0 else 0)).any() else np.inf; return x[j], x[k].min(), x[k].max(), float(np.interp(0, x, y)), top, y, x
if mode == 'spread':
    sh, t = spread(); r = PRINTED / FREE; print('KamLAND: shares of the plants, power over distance squared -> trimmed'); [print('  %-12s %4.0f km  %.3f -> %.3f' % (k, PL[i], SH0[i], sh[i])) for i, k in enumerate(PLANT)]; a, b = printed(SH0), printed(sh) * t; print('my blur against the release\'s expected spectrum for the printed beat, 1.3 to 8 MeV: off by %.3f in the middle, %.3f at most, untrimmed; %.3f and %.3f trimmed; count trimmed by %.3f; mean distance %.0f km' % (np.median(abs(a - r)[4:70]), abs(a - r)[4:70].max(), np.median(abs(b - r)[4:70]), abs(b - r)[4:70].max(), t, (sh * PL).sum()))
    y = Daya(); print('Daya Bay: with the paper\'s own best-fit counts laid in as if seen, my fit gives'); c, a = y.fit(y.pred + y.bg); i, j = np.unravel_index(c.argmin(), c.shape); print('  depth %.4f at %.3fe-3, d %.2f, chi squared %.2f; at d = 0: depth %.4f at %.3fe-3 (theirs .0851, 2.519)' % (a[i, j], 1e3 * y.dm[i], DG[j], c[i, j], a[c[:, 10].argmin(), 10], 1e3 * y.dm[c[:, 10].argmin()]))

TRUE = {'kl': (4 * .436 / 1.436 ** 2, 7.49e-5), 'db': (.0851, 2.519e-3)}; MADE = {}
def model(w, **k):
    key = (w, str(sorted(k.items(), key=str))); MADE[key] = MADE[key] if key in MADE else (Kam if w == 'kl' else Daya)(**k); return MADE[key]
def world(o, w, d, g):
    A, dm = TRUE[w]
    if w == 'db': return o.lay(A, dm, d, g)
    mu = o.lay(A, dm, d) - o.fix - (GU + GT); return g.poisson(np.maximum(mu * (1 + .041 * g.normal()) + o.X[:, 6] * g.normal() + ACC * (1 + .02 * g.normal()) + ALN * max(0, 1 + .11 * g.normal()) + LI * max(0, 1 + .3 * g.normal()) + GU + GT, .01)).astype(float)
def src_(w, k): return model(w) if k == 'as is' else model(w, blur=1.1) if k == 'blur +10' else model(w, blur=.9) if k == 'blur -10' else model(w, raw=True)
def one(a):
    w, d, kind, seed = a; g = np.random.default_rng([36, seed, int(d * 1000), len(w) * 7 + ord(w[0]), len(kind)]); o = model(w); src = src_(w, kind)
    c = o.fit(world(src, w, d, g))[0]; x, lo, hi, z, top, y, xx = span(c); return x, lo, hi, z, top, float(np.interp(d, xx, y))
def click(a):
    w, f, seed = a; g = np.random.default_rng([37, seed, int(f * 1e5), ord(w[0])]); dm = np.geomspace(2e-5, 3e-4, 60) if w == 'kl' else np.geomspace(8e-4, 8e-3, 50); o = model(w, size=f, dm=dm, dg=np.array([0.])); A, d2 = TRUE[w]; out = []
    if w == 'kl':
        if not hasattr(o, 'no'): C = o.C; o.C = C[:1] * 0; o.zero = lambda n, C=C: (setattr(o, 'C', C[:1] * 0), o.fit(n)[0].min(), setattr(o, 'C', C))[1]; o.C = C; o.no = 1
        sg = o.lay(A, d2, 0.); lv = (sg - o.fix - (GU + GT) * f).sum() / (FREE * f).sum(); fl = FREE * f * lv + o.fix + (GU + GT) * f
        for mu in (sg, fl): n = g.poisson(mu).astype(float); out.append(o.zero(n) - o.fit(n)[0].min())
    else:
        for A_ in (A, 0.):
            n = o.lay(A_, d2, 0., g); r = n - o.bg - o.no * (1 - o.p21); out.append(r @ o.I @ r - o.fit(n)[0].min())
    return out
def pool(f, jobs):
    with ProcessPoolExecutor(4) as ex: return list(ex.map(f, jobs, chunksize=max(1, len(jobs) // 32)))
OUTJ = D + 'plants_%s.json'
if mode == 'plants':
    N = 200
    for w in sys.argv[2:] or ('kl', 'db'):
        for k in ('blur +10', 'blur -10') + (('shares untrimmed',) if w == 'kl' else ()):
            A, dm = TRUE[w]; e = model(w).lay(A, dm, 0.); q = src_(w, k).lay(A, dm, 0.); print('  %s, %s: expected counts moved by up to %.2f of their own scatter' % (w, k, (abs(q - e) / np.sqrt(e)).max())); assert abs(q - e).max() > .01, 'the %s plant changes nothing' % k
        t = time.time(); R = {}; jobs = [(w, d, 'as is', i) for d in SIZES for i in range(N)] + [(w, d, k, i) for k in ('blur +10', 'blur -10', 'shares untrimmed')[:3 if w == 'kl' else 2] for d in (0., .042, .144) for i in range(N)]; r = pool(one, jobs)
        for a, b in zip(jobs, r): R.setdefault('%s|%s' % (a[2], a[1]), []).append(b)
        json.dump(R, open(OUTJ % w, 'w')); print('PLANTS', w, '%d worlds each' % N); print('run time %.0f s' % (time.time() - t), file=sys.stderr); lim = np.percentile([b[0] for b in R['as is|0.0']], 95)
        for k, v in R.items(): v = np.array(v); d = float(k.split('|')[1]); print('  %-17s laid %.3f: found, middle %+.3f [%+.3f, %+.3f] (95 of 100); true size inside the raw 95 range %3.0f of 100; drop that holds 95 of 100: %.2f; zero ruled out %3.0f of 100; found above the top of the zero plants %3.0f of 100' % (k.split('|')[0], d, *np.percentile(v[:, 0], (50, 2.5, 97.5)), 100 * np.mean((v[:, 1] <= d) & (v[:, 2] >= d)), np.percentile(v[:, 5], 95), 100 * np.mean((v[:, 1] > 0)), 100 * np.mean(v[:, 0] > lim)))
        print('  told apart (the bigger size found above 95 of 100 of the smaller one\'s finds, in at least 95 of 100 worlds):')
        for i, a in enumerate(SIZES):
            for b in SIZES[i + 1:]: q = 100 * np.mean(np.array(R['as is|%s' % b])[:, 0] > np.percentile(np.array(R['as is|%s' % a])[:, 0], 95)); print('    %.3f against %.3f: %3.0f of 100 %s' % (a, b, q, 'TOLD APART' if q >= 95 else 'not told apart'))
        sys.stdout.flush()
if mode == 'clicks':
    for w, full, sizes in (('kl', 2106, (.001, .003, .01, .02, .03, .05, .07, .1, .15, .2, .3, .5, 1.)), ('db', None, (.001, .002, .003, .005, .007, .01, .015, .02, .03, .05, .1, .3, 1.))):
        o = model(w); full = full or o.n.sum(); print('CLICKS', w, 'full size %.0f clicks; 400 worlds with the beat and 400 flat at each size' % full); jobs = [(w, f, i) for f in sizes for i in range(400)]; r = np.array(pool(click, jobs)).reshape(len(sizes), 400, 2); hit = [100 * np.mean(r[i, :, 0] > np.percentile(r[i, :, 1], 99)) for i in range(len(sizes))]
        for f, h in zip(sizes, hit): print('  %.3f of full, %9.0f clicks: the beat shows in %3.0f of 100' % (f, f * full, h))
        k = next((i for i in range(len(sizes)) if min(hit[i:]) >= 95), None); print('  needed for 95 of 100: ' + ('about %.0f clicks (between %.0f and that)' % (sizes[k] * full, sizes[k - 1] * full if k else 0) if k is not None else 'more than it has')); sys.stdout.flush()
