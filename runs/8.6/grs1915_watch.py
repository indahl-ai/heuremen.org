# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

None
import json, os, sys, functools, warnings; warnings.filterwarnings('ignore')
os.environ.setdefault('OMP_NUM_THREADS', '1')
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from scipy.stats import rankdata
H = os.path.dirname(os.path.abspath(__file__)); D = H + '/raw/grs1915/'; W = D + 'xte/'; mode = sys.argv[1] if __name__ == '__main__' else ''
def lib(f, *swap):
    a = sys.argv; sys.argv = ['x', 'none', '']; s = open(H + '/' + f).read()
    for x, y in swap: assert s.count(x) == 1, (f, x); s = s.replace(x, y)
    N = {'__file__': H + '/' + f, '__name__': 'x'}; exec(s, N); sys.argv = a; return N
FOLD = {'': 'dips_marks.json', 'more/': 'more/dips.json', 'unseen/': 'unseen/dips.json'}
GAIN = (50163, 50188, 51259, 51677)
@functools.lru_cache(None)
def readers():
    R = {}
    for f in FOLD: N = lib('grs1915_unseen.py', ('xte/unseen/', 'xte/' + f)); N['G']['light'] = functools.lru_cache(40)(N['G']['light']); R[f] = N
    first = R['']['G']['epoch']; when = {r['obs']: (f, r['day']) for f, j in FOLD.items() for r in json.load(open(W + j))}; by_date = lambda o: 1 + sum(when[o][1] >= x for x in GAIN)
    assert all(first(o) == by_date(o) for o, (f, t) in when.items() if f == ''), 'the first lookup, by proposal number, was written for the ten days of F522 and must agree there'
    for N in R.values(): N['G']['epoch'] = by_date
    return R
@functools.lru_cache(None)
def dips():
    None
    L = lib('grs1915_flares.py'); out = []
    for f, j in FOLD.items():
        for r in json.load(open(W + j)): L['closing'](r, readers()[f]); r['fold'] = f; r['d'] = int(r['day'] + 1e-6); r['len'] = r['spike_s'] - r['a']; r['whole'] = r['cut'] == '' and not r['open']; out.append(r)
    return out
def comb(t, d, P):
    None
    t, d = np.asarray(t, float), np.asarray(d); z = np.exp(2j * np.pi * t[:, None] / P[None]); U = sorted(set(d)); m = np.array([z[d == u].mean(0) for u in U]); s = m.sum(0) / len(U); return abs(s), s.real
def best(t, d, P): R, C = comb(t, d, P); return R.max(), P[R.argmax()], C.max(), P[C.argmax()]
def blur(t, d, g, both=.18):
    None
    U = sorted(set(d)); f = dict(zip(U, g.normal(0, both, len(U)))); return t * np.exp(np.array([f[x] for x in d]) + g.normal(0, both, len(t)))
PS, PB = np.exp(np.linspace(np.log(40), np.log(400), 460)), np.exp(np.linspace(np.log(200), np.log(3000), 540))
def chances(a):
    t, d, P, seed, n = a; g = np.random.default_rng(seed); return np.array([(lambda b: (b[0], b[2]))(best(blur(t, d, g), d, P)) for _ in range(n)])
def test(t, d, P, tag, p, n=500):
    t, d = np.asarray(t, float), np.asarray(d); r, pr, c, pc = best(t, d, P); X = np.concatenate(list(p.map(chances, [(t, d, P, s, n) for s in range(4)]))); k = abs(P - 100).argmin(); R, C = comb(t, d, P); at = ' | at 100 s: any offset %.2f, whole multiples %+.2f' % (R[k], C[k]) if P[0] < 100 else ''
    print('   %-46s %3d dips, %2d days | best step %4.0f (%.2f), washed-out lengths as good %.3f | best whole-multiple step %4.0f (%+.2f), as good %.3f%s' % (tag, len(t), len(set(d)), pr, r, (X[:, 0] >= r).mean(), pc, c, (X[:, 1] >= c).mean(), at))
if mode == 'ticksplant':
    A = [r for r in dips() if r['whole']]; t0 = np.array([r['len'] for r in A], float); d = np.array([r['d'] for r in A]); g = np.random.default_rng(5)
    with ProcessPoolExecutor(4) as p:
        nul = np.concatenate(list(p.map(chances, [(t0, d, PS, 90 + s, 400) for s in range(4)]))); cut = np.quantile(nul, .95, axis=0); print('PLANTED STEPS OF 100 s in the real spread of %d whole dips on %d days; found = beats 95 of 100 washed-out sets, best step within 3 of 100' % (len(t0), len(set(d))))
        for e in (0, 5, 10, 15, 20, 30):
            hit = 0; rng = 60
            for _ in range(rng): x = blur(t0, d, g); x = np.maximum(np.round(x / 100), 1) * 100 + g.normal(0, e, len(x)) if e >= 0 else x; r, pr, c, pc = best(x, d, PS); hit += c > cut[1] and abs(pc / 100 - 1) < .03
            print('   steps with a scatter of %2d s: found in %3.0f%%' % (e, 100 * hit / rng))
        print('   no steps at all: called in %.0f%% of washed-out sets by any step from 40 to 400 s (5 is right)' % (100 * np.mean([best(blur(t0, d, g), d, PS)[2] > cut[1] for _ in range(200)])))
if mode == 'ticks':
    A = [r for r in dips() if r['whole']]; hard = [r for r in A if r['sure'] >= .6]; deep = [r for r in hard if r['low_pitch'] < 5.5]
    print('%d quiet stretches on disk, %d seen whole on %d days; the marks rule sees none under 50 s' % (len(dips()), len(A), len({r['d'] for r in A})))
    idn = lambda r: '%s %s@%d' % (r['fold'], r['obs'], r['a']); lib_nd = {'__file__': H + '/nodrop.py', '__name__': 'x'}; exec(compile(open(H + '/nodrop.py').read(), 'nodrop.py', 'exec'), lib_nd); lib_nd['ledger']('quiet stretches', [idn(r) for r in dips()], [idn(r) for r in A], {'start or end not seen, so its length is only a least one': {idn(r): 'at least %d s, lowest beat %.2f, beat on %.2f' % (r['len'], r['low_pitch'], r['sure']) for r in dips() if not r['whole']}}, show=False)
    print('\nWHOLE STEPS? in seconds, any step from 40 to 400 s')
    with ProcessPoolExecutor(4) as p:
        for tag, V in (('every whole stretch', A), ('beat standing', hard), ('sank under 5.5 a second', deep), ('sank under 5.5, longer than 200 s', [r for r in deep if r['len'] > 200]), ('stretches of 50 to 200 s', [r for r in A if r['len'] <= 200])): test([r['len'] for r in V], [r['d'] for r in V], PS, tag, p)
        T = [l.split('\t') for l in open(H + '/grs1915_throws.tsv') if l[0].isdigit()]; test([float(x[4]) for x in T], [int(float(x[1])) for x in T], PS, "the paper's 54 printed lengths", p)
        print('\nIN ITS OWN BEATS, any step from 200 to 3,000 beats'); cum = lambda r: float(np.sum(r['_nu'][:r['len']]))
        for tag, V in (('beat standing', hard), ('sank under 5.5 a second', deep), ('sank under 5.5, longer than 200 s', [r for r in deep if r['len'] > 200])): test([cum(r) for r in V], [r['d'] for r in V], PB, tag, p)
    print('\nHOW MANY OF EACH LENGTH, whole stretches (days in brackets)'); e = [50, 60, 70, 80, 90, 100, 110, 120, 130, 150, 175, 200, 250, 300, 400, 500, 600, 700, 800, 900, 1000, 1200, 1500, 2000, 4000]
    for a, b in zip(e, e[1:]): v = [r for r in A if a <= r['len'] < b]; w = [r for r in v if r in deep]; print('   %4d to %4d s: %3d (%2d) %-60s | sank under 5.5: %d (%d)' % (a, b, len(v), len({r['d'] for r in v}), '#' * min(60, len(v)), len(w), len({r['d'] for r in w})))
def kw():
    None
    F = lib('grs1915_more_fetch.py'); return {o: (r['cls'].replace('$', '').replace('\\', ''), r['radio'].replace('$', '').replace('\\', '').replace('~', ' ')) for r in F['table']() for o in r['obs']}
if mode == 'floor':
    K = kw(); A = [r for r in dips() if r['whole'] and r['sure'] >= .6 and r['low_pitch'] < 5.5]; print('EVERY WHOLE DIP THAT SANK UNDER 5.5 A SECOND AND LASTED LESS THAN 450 s (%d of %d)' % (sum(r['len'] < 450 for r in A), len(A)))
    for r in sorted(A, key=lambda r: r['len']):
        if r['len'] < 450: c = K.get(r['obs'], ('not in that table', '')); print('   %4d s | day %.4f %-16s | %-8s | lowest %.2f (tallest single peak %.2f), %3d s in, ends at %.1f | light least %4.0f, closing spike x%.1f | hard %.3f | %s' % (r['len'], r['day'], r['obs'], c[0][:18], r['low_pitch'], r['summed_top'], r['low_at'], r['end_pitch'], r['low_light'], r['jump'], r['hard'], c[1][:60]))
    n = np.array([r['len'] for r in A], float); s = np.sort(np.log(n)); g = np.diff(s); i = g.argmax(); print('\nTHE EMPTY STRETCH: the widest gap in log length runs from %.0f to %.0f s' % (np.exp(s[i]), np.exp(s[i + 1])))
    inside = [(110 < x < 440) for x in n]; print('   between 110 and 440 s: %d dips that sank under 5.5; below it %d on %d days, above it %d on %d days' % (sum(inside), sum(n <= 110), len({r['d'] for r in A if r['len'] <= 110}), sum(n >= 440), len({r['d'] for r in A if r['len'] >= 440})))
    B = [r for r in dips() if r['whole'] and r['sure'] >= .6 and r['low_pitch'] >= 5.5]; m = np.array([r['len'] for r in B], float); print('   stretches that stayed above 5.5: %d, of them %d between 110 and 440 s, %d longer; longest %.0f s' % (len(m), ((m > 110) & (m < 440)).sum(), (m >= 440).sum(), m.max()))
    cut = [r for r in dips() if not r['whole'] and r['sure'] >= .6 and r['low_pitch'] < 5.5]; print('   dips under 5.5 with an end out of view, so at least this long: %d, of them seen for 110 to 440 s: %d' % (len(cut), sum(110 < r['len'] < 440 for r in cut)))

    print('\nHOW DEEP A STRETCH HAS SUNK BY THE TIME IT ENDS, by length (middle, lowest, highest), one line a length'); e = [50, 70, 90, 110, 150, 200, 300, 440, 600, 900, 1500, 4000]
    for a, b in zip(e, e[1:]): v = [r['low_pitch'] for r in A + B if a <= r['len'] < b]; print('   %4d to %4d s: %3d | %.2f, %.2f to %.2f' % (a, b, len(v), np.median(v), min(v), max(v)) if v else '   %4d to %4d s: none' % (a, b))
    print('\nTHE FLOOR BY DEPTH: longest dip with flat radio, shortest dip with a throw'); T = [l.rstrip('\n').split('\t') for l in open(H + '/grs1915_throws.tsv') if l[0].isdigit()]
    Q = lib('grs1915_shape.py')['table'](); th = [(r['sec'], r['low_pitch'], r['h'], 'F522 dip %d' % r['row']) for r in Q]; th += [(r['len'], r['low_pitch'], 0., 'day %d %s' % (r['d'], K[r['obs']][0])) for r in A + B if r['obs'] in K and 'Weak (' in K[r['obs']][1]]
    P = json.load(open(D + 'curves/pairs.json')); th += [(c['dip']['sec'], c['dip']['low_pitch'], c['flare']['size'], c['night']) for c in P if c['flare'] and c['owner'] and c['dip']['cut'] == '' and not c['dip']['open']]
    for a, b in ((1.5, 3), (3, 4), (4, 5.5), (5.5, 6.5), (6.5, 12)): v = [x for x in th if a <= x[1] < b]; no = [x for x in v if x[2] < 5]; yes = [x for x in v if x[2] >= 5]; f = lambda x: '%4.0f s at %.2f, %.0f mJy (%s)' % (x[0], x[1], x[2], x[3]); print('   lowest %4.1f to %4.1f: %3d dips | longest without a throw: %-52s | shortest with one: %s' % (a, b, len(v), f(max(no)) if no else 'none', f(min(yes)) if yes else 'none'))
def cycle(a):
    None
    f, o = a; N = readers()[f]; F, s, x, ok, on = N['G']['light'](o); y = np.log(F); g = np.isfinite(y); i = 0; C = []; J = {r['a']: r for r in json.load(open(W + FOLD[f])) if r['obs'] == o}
    while i < len(y):
        if not g[i]: i += 1; continue
        j = i
        while j < len(y) and (g[j] or (j + 5 < len(y) and g[j:j + 5].any())): j += 1
        if j - i >= 900:
            z = y[i:j].copy(); b = ~np.isfinite(z); z[b] = np.interp(np.flatnonzero(b), np.flatnonzero(~b), z[~b]); k = 401; m = np.convolve(np.pad(z, 200, mode='edge'), np.ones(k) / k, 'valid'); z = z - m; n = len(z); q = np.fft.irfft(abs(np.fft.rfft(z, 2 * n)) ** 2)[:401] / np.arange(n, n - 401, -1); C.append((q / q[0], n, z.std()))
        i = j
    if not C: return None
    w = np.array([c[1] for c in C], float); q = sum(c[0] * c[1] for c in C) / w.sum(); lag = np.arange(15, 400); p = [l for l in lag if q[l] == q[max(l - 6, 1):l + 7].max()]; p = [l for l in p if q[l] > .15 and q[l] - q[5:l].min() > .3]
    if not p: return o, f, float('nan'), 0., float(np.average([c[2] for c in C], weights=w)), 0., 0
    top = max(q[l] for l in p); l = next(l for l in p if q[l] >= .8 * top); v = [r for r in J.values() if r['sure'] >= .6]; pitch = np.median([r['beats'] / r['sec'] for r in v]) if v else float('nan'); return o, f, float(l), float(q[l]), float(np.average([c[2] for c in C], weights=w)), float(pitch), len(v)
if mode == 'heart':
    K = kw(); J = [(f, o) for f in FOLD for o in readers()[f]['OBS']]
    with ProcessPoolExecutor(4) as p: R = [r for r in p.map(cycle, J) if r]
    day = {o: int(readers()[f]['day'](o, 0)) for f, o in J}; print('%d pointings with a run of 900 s or more; %d with a fast cycle that echoes' % (len(R), sum(r[3] >= .3 for r in R)))
    for r in sorted(R, key=lambda r: day[r[0]]): print('   %d %-16s %-14s | %s' % (day[r[0]], r[0], K.get(r[0], ('', ''))[0][:14], 'cycle %3.0f s, echo %.2f, swing x%.2f%s' % (r[2], r[3], np.exp(r[4]), ', beat between pulses %.1f a second: %4.0f beats a cycle' % (r[5], r[5] * r[2]) if r[6] else '') if r[3] else 'no cycle'))
    V = [r for r in R if r[3] >= .3 and r[6]]; U = sorted({day[r[0]] for r in V}); m = lambda f: np.array([np.mean([np.log(f(r)) for r in V if day[r[0]] == d]) for d in U]); a, b, c = m(lambda r: r[2]), m(lambda r: r[5]), m(lambda r: r[2] * r[5])
    print('\ncycles that echo at .3 or more, %d days: seconds x%.2f around %.0f | pitch x%.2f around %.1f | beats a cycle x%.2f around %.0f' % (len(U), np.exp(a.std(ddof=1)), np.exp(a.mean()), np.exp(b.std(ddof=1)), np.exp(b.mean()), np.exp(c.std(ddof=1)), np.exp(c.mean()))); print('days with a cycle of 85 to 115 s: %s' % ' '.join('%d:%.0f' % (d, np.exp(x)) for d, x in zip(U, a) if 85 <= np.exp(x) <= 115))

NAMES = ['seconds since the start', 'its own beats since the start', 'light since the start', 'seconds since the bottom', 'its own beats since the bottom', 'light since the bottom', 'light gone missing since the start', 'light level', 'pitch', 'hardness (top band over bottom)', 'light in one of its own beats', 'soft light', 'middle light', 'hard light', 'light over its least', 'pitch over its lowest', 'light over the level outside', 'pace of the light\'s climb, a second', 'pace of the light\'s climb, a beat']
PAIR = [(0, 1), (3, 4), (17, 18)]
sm = lambda x, w=15: np.convolve(np.pad(x, w // 2, mode='edge'), np.ones(w) / w, 'valid')
def tracks(r):
    None
    N = readers()[r['fold']]; F, s, x, ok, on = N['G']['light'](r['obs']); a, n = r['a'], r['len']; fill = N['G']['fill']; L = fill(F[a:a + n].copy()); nu = np.array(r['_nu']); nu = np.r_[nu, np.full(max(n - len(nu), 0), nu[-1])][:n]; S = [fill(s[k][a:a + n].astype(float).copy()) for k in (0, 1, 2)]
    pre = F[max(a - 260, 0):max(a - 10, 0)]; pre = pre[np.isfinite(pre)]; post = F[a + n + 5:a + n + 260]; post = post[np.isfinite(post)]; out = np.median(pre) if len(pre) > 60 else np.median(post) if len(post) > 60 else np.nan
    return build(L, nu, S, out, int(r['low_at']))
def build(L, nu, S, out, b):
    n = len(L); t = np.arange(n) + 1.; c = np.cumsum; l, v = sm(L), sm(nu); ll = np.log(l); sl = np.full(n, np.nan)
    if n > 70: k = np.arange(60) - 29.5; w = k / (k ** 2).sum(); sl[59:] = np.convolve(ll, w[::-1], 'valid')
    z = lambda y: np.where(t > b, y - y[min(b, n - 1)], np.nan); X = [t, c(nu), c(L), z(t), z(c(nu)), z(c(L)), c(np.maximum(out - L, 0)), l, v, sm(S[2]) / sm(S[0]), l / v, sm(S[0]), sm(S[1]), sm(S[2]), l / l[min(b, n - 1)], v / v[min(b, n - 1)], l / out, np.where(sl > 0, sl, np.nan), np.where(sl > 0, sl / v, np.nan)]
    return np.array(X), b
def at(X, m): lo, hi = max(m - 25, 0), max(m - 5, 1); w = X[:, lo:hi]; return np.nanmedian(w, 1)
def race(Z, day, ep, moments):
    None
    V = np.log(np.array([at(X, m) for (X, b), m in zip(Z, moments)])); U = sorted(set(day)); day, ep = np.asarray(day), np.asarray(ep); q = V.shape[1]; sp, miss, near = np.full(q, np.nan), np.full(q, np.nan), np.full(q, np.nan)
    for k in range(q):
        y = V[:, k]; g = np.isfinite(y); Y = {d: (np.mean(y[g & (day == d)]), ep[day == d][0]) for d in U if (g & (day == d)).any()}
        E = {e: [v for v, w in Y.values() if w == e] for e in set(ep)}; res = [v - np.mean(E[w]) for v, w in Y.values() if len(E[w]) > 1]; sp[k] = np.sqrt(np.sum(np.square(res)) / max(len(res) - sum(len(v) > 1 for v in E.values()), 1)); D = {}
        for i, ((X, b), m) in enumerate(zip(Z, moments)):
            o = [v for d, (v, w) in Y.items() if d != day[i] and w == ep[i]]
            if len(o) < 2: continue
            c = np.mean(o); x = np.log(X[k, :m]); up = c >= np.nanmedian(x[max(b - 7, 0):b + 8]) if np.isfinite(x[max(b - 7, 0):b + 8]).any() else True; h = np.flatnonzero((x >= c) if up else (x <= c)); h = h[h > b]
            e = abs(np.log(max(h[0], 1) / m)) if len(h) else min(abs(c - y[i]) if np.isfinite(y[i]) else 1., 1.)
            D.setdefault(day[i], []).append(min(e, 1.))
        if D: a = [np.mean(v) for v in D.values()]; miss[k] = np.mean(a); near[k] = np.mean([np.mean(np.array(v) < .15) for v in D.values()])
    return sp, miss, near
def draw(a):
    Z, day, ep, seed, n = a; g = np.random.default_rng(seed); return np.array([race(Z, day, ep, [int(g.integers(b + 30, X.shape[1] - 5)) for X, b in Z])[:2] for _ in range(n)])
def planted(a):
    None
    Z, raw, day, ep, k, seed = a; g = np.random.default_rng(seed); lev = np.array([at(X, X.shape[1])[k] for X, b in Z]); E = {e: np.exp(np.nanmean(np.log(lev[np.array(ep) == e]))) for e in set(ep)}; Q, dd, ee, mm = [], [], [], []; U = {d: (np.exp(g.normal(0, .3)), np.exp(g.normal(0, .12))) for d in set(day)}
    for (L, nu, S, out, b), d, e in zip(raw, day, ep):
        st, dp = U[d]; st *= np.exp(g.normal(0, .15)); n = len(L); m = 60; w = lambda y: (lambda q: np.r_[q, q[-1] * np.exp(np.clip(np.polyfit(np.arange(min(200, n - b)), np.log(np.maximum(sm(y)[-min(200, n - b):], 1e-3)), 1)[0], 2e-4, .01) * np.arange(1, 3 * n))])(np.where(np.arange(n) < n, y, y)); f = lambda y: np.interp(np.arange(int(3.5 * n * st)) / st, np.arange(4 * n - 1), w(y)); L2, v2 = f(L) * dp, f(nu) * dp ** .5; S2 = [f(s) * dp for s in S]; X, bb = build(L2, v2, S2, out, int(b * st)); x = X[k]; c = E[e] * np.exp(g.normal(0, .05)); h = np.flatnonzero((x <= c) if k == 9 else (x >= c)); h = h[h > bb + 40]
        if not len(h) or h[0] < 60: continue
        Q.append((X[:, :h[0] + 1], bb)); dd.append(d); ee.append(e); mm.append(h[0] + 1)
    if len(set(dd)) < 6: return k, -1, -1
    sp, ms, nr = race(Q, dd, ee, mm); return k, int(np.nanargmin(ms)), int(np.nanargmin(sp))
def pick(lo, hi, deep):
    A = [r for r in dips() if r['whole'] and r['sure'] >= .6 and lo <= r['len'] < hi and (r['low_pitch'] < 5.5) == deep and r['len'] - r['low_at'] > 45]; return A
def raw(r):
    N = readers()[r['fold']]; F, s, x, ok, on = N['G']['light'](r['obs']); a, n = r['a'], r['len']; fill = N['G']['fill']; nu = np.array(r['_nu']); nu = np.r_[nu, np.full(max(n - len(nu), 0), nu[-1])][:n]; pre = F[max(a - 260, 0):max(a - 10, 0)]; pre = pre[np.isfinite(pre)]; return fill(F[a:a + n].copy()), nu, [fill(s[k][a:a + n].astype(float).copy()) for k in (0, 1, 2)], np.median(pre) if len(pre) > 60 else np.nan, int(r['low_at'])
if mode in ('trigger', 'triggerplant'):
    eps = lambda r: readers()['']['G']['epoch'](r['obs']); A = pick(200, 9999, True); Z = [tracks(r) for r in A]; day, ep = [r['d'] for r in A], [eps(r) for r in A]
if mode == 'triggerplant':
    R0 = [raw(r) for r in A]; J = [(Z, R0, day, ep, k, 100 * k + s) for k in range(len(NAMES) - 2) for s in range(16)]
    with ProcessPoolExecutor(4) as p: R = list(p.map(planted, J, chunksize=4))
    print('PLANTED TRIGGERS on %d long deep dips, %d days, %d sets a trigger: which quantity the reader names, by the miss in calling the moment, and by spread alone' % (len(A), len(set(day)), 16))
    for k in range(len(NAMES) - 2):
        v = [r for r in R if r[0] == k and r[1] >= 0]; f = lambda c: '; '.join('%s %d' % (NAMES[i], n) for i, n in sorted(((i, sum(r[c] == i for r in v)) for i in sorted(set(r[c] for r in v))), key=lambda q: -q[1])[:3]); print('   released by %-36s named right %3.0f%% by miss, %3.0f%% by spread | by miss: %s' % (NAMES[k], 100 * np.mean([r[1] == k for r in v]) if v else float('nan'), 100 * np.mean([r[2] == k for r in v]) if v else float('nan'), f(1)))
if mode == 'trigger':
    for tag, V in (('LONG DEEP DIPS, over 200 s and under 5.5 a second', A), ('the same without theta (bottoms under 4 a second)', [r for r in A if r['low_pitch'] < 4]), ('SHORT DEEP DIPS, 50 to 200 s and under 5.5', pick(50, 200, True)), ('SHORT SHALLOW ONES, 60 to 200 s, never under 5.5', pick(60, 200, False))):
        Z = [tracks(r) for r in V]; day, ep = [r['d'] for r in V], [eps(r) for r in V]
        if len(set(day)) < 4 or len(V) < 10: print('\n%s: %d dips on %d days with 45 s or more after the bottom, too few to race' % (tag, len(V), len(set(day)))); continue
        end = [X.shape[1] for X, b in Z]; sp, ms, nr = race(Z, day, ep, end)
        with ProcessPoolExecutor(4) as p: N = np.concatenate(list(p.map(draw, [(Z, day, ep, s, 60) for s in range(4)])))
        print('\n%s: %d dips, %d days; %d quantities tried' % (tag, len(V), len(set(day)), len(NAMES))); print('   %-36s | %-8s | %-31s | %-31s | %s' % ('at the release', 'spread', 'random moments: spread, tighter in', 'called from the other days: miss', 'called within 15 in 100'))
        for k in np.argsort(ms): print('   %-36s | x%.2f    | x%.2f, %3.0f%%                      | %.2f, random moments %.2f, better in %3.0f%% | %3.0f%%' % (NAMES[k], np.exp(sp[k]), np.exp(np.nanmedian(N[:, 0, k])), 100 * np.nanmean(N[:, 0, k] <= sp[k]), ms[k], np.nanmedian(N[:, 1, k]), 100 * np.nanmean(N[:, 1, k] <= ms[k]), 100 * nr[k]))
        print('   seconds against own beats: ' + ' | '.join('%s x%.2f, miss %.2f; in beats x%.2f, %.2f' % (NAMES[i], np.exp(sp[i]), ms[i], np.exp(sp[j]), ms[j]) for i, j in PAIR))
        y = np.log(np.array([at(X, X.shape[1]) for X, b in Z])); print('   middle value at the release by detector setting: ' + ' | '.join('setting %d: light %.0f, pitch %.1f, light a beat %.0f, hardness %.3f' % (e, *(np.exp(np.nanmedian(y[np.array(ep) == e][:, k])) for k in (7, 8, 10, 9))) for e in sorted(set(ep))))

MORE = ['pitch over the pitch at the start', 'pace of the pitch\'s climb, a second', 'pace of the pitch\'s climb, a beat']; ALL = NAMES + MORE; FAMILY = {k: 'light' for k in (7, 11, 12, 13)}; FAMILY[8] = 'pitch'; STEP = 10
def more(X, b):
    v = X[8]; n = len(v); lv = np.log(v); sl = np.full(n, 1e-5)
    if n > 70: k = np.arange(60) - 29.5; w = k / (k ** 2).sum(); sl[59:] = np.convolve(lv, w[::-1], 'valid')
    return np.vstack([X, v / np.median(v[8:30]), np.maximum(sl, 1e-5), np.maximum(sl / v, 1e-6)])
def steps(Z, moments):
    None
    R, Y, I = [], [], []
    for i, ((X, b), m) in enumerate(zip(Z, moments)):
        c = np.arange(m - 16, b + 10, -STEP)
        if len(c) < 2: continue
        x = np.log(np.maximum(np.nan_to_num(X[:, c], nan=1e-5), 1e-6)); x[6] = np.maximum(x[6], 0.); R.append(x.T); Y.append(np.arange(len(c)) == 0); I.append(np.full(len(c), i))
    return np.vstack(R), np.concatenate(Y).astype(float), np.concatenate(I)
def fit(Q, y, pen):
    None
    B = np.zeros(Q.shape[1]); B[0] = np.log(max(y.mean(), 1e-6)); f = lambda B: y @ (Q @ B) - np.exp(np.minimum(Q @ B, 30)).sum() - .5 * (pen * B * B).sum(); v = f(B)
    for _ in range(40):
        r = np.exp(np.minimum(Q @ B, 30)); g = Q.T @ (y - r) - pen * B; J = (Q * r[:, None]).T @ Q + np.diag(pen); d = np.linalg.solve(J + 1e-9 * np.eye(len(B)), g); t = 1.
        while t > 1e-4 and not f(B + t * d) >= v: t /= 2
        if t <= 1e-4: break
        B = B + t * d; w = f(B); done = w - v < 1e-7; v = w
        if done: break
    return B
def gain(R, y, I, day, ep, cols, settings):
    None
    day, ep = np.asarray(day)[I], np.asarray(ep)[I]; E = [(ep == e).astype(float) for e in sorted(set(ep))[1:]] if settings else []; base = np.column_stack([np.ones(len(y))] + E); G = {}
    for d in sorted(set(day)):
        t = day != d
        if settings and not all((e[t] > 0).any() for e in E): continue
        z = R[:, cols]; mu, sd = z[t].mean(0), z[t].std(0) + 1e-9; z = np.clip((z - mu) / sd, -6, 6); Q = np.column_stack([base, z]); p0 = np.r_[0, [.3] * len(E)]; b0 = fit(base[t], y[t], p0); b1 = fit(Q[t], y[t], np.r_[p0, [.05] * len(cols)]); L = lambda Q, B: y[~t] @ (Q[~t] @ B) - np.exp(np.minimum(Q[~t] @ B, 30)).sum(); G[d] = (L(Q, b1) - L(base, b0)) / y[~t].sum()
    return np.array(list(G.values()))
def singles(a):
    Z, day, ep, seed, settings, true = a; g = np.random.default_rng(seed); m = [X.shape[1] if true else int(g.integers(b + 45, X.shape[1] - 5)) for X, b in Z]; R, y, I = steps(Z, m); return [(lambda q: (q.mean(), np.median(q)))(gain(R, y, I, day, ep, [k], settings)) for k in range(R.shape[1])]
def couples(a):
    Z, day, ep, i, j, settings = a; R, y, I = steps(Z, [X.shape[1] for X, b in Z]); return i, j, gain(R, y, I, day, ep, [i, j], settings) - gain(R, y, I, day, ep, [i], settings)
def seeded(a):
    None
    Z, raws, day, ep, k, seed, settings = a; keep = {}; old = globals()['race']; globals()['race'] = lambda Q, dd, ee, mm: (keep.update(Q=Q, dd=dd, ee=ee), old(Q, dd, ee, mm))[1]
    try: planted((Z, raws, day, ep, k, seed))
    finally: globals()['race'] = old
    if not keep: return k, -1, np.nan, np.nan
    Q = [(more(X, b), b) for X, b in keep['Q']]; S1 = np.array(singles((Q, keep['dd'], keep['ee'], 0, settings, True)))[:, 0]; hh = [couples((Q, keep['dd'], keep['ee'], i, j, True))[2].mean() for i, j in ((7, 8), (8, 7))] if k in (7, 8, 11, 12, 13) else [np.nan] * 2; return k, int(np.argmax(S1)), *hh
if mode in ('release', 'releaseplant'):
    eps = lambda r: readers()['']['G']['epoch'](r['obs']); A = pick(200, 9999, True); T0 = [tracks(r) for r in A]; Z = [(more(X, b), b) for X, b in T0]; day, ep = [r['d'] for r in A], [eps(r) for r in A]
if mode == 'releaseplant':
    R0 = [raw(r) for r in A]; J = [(T0, R0, day, ep, k, 1000 + 100 * k + s, True) for k in range(len(NAMES) - 2) for s in range(12)]
    with ProcessPoolExecutor(4) as p: R = list(p.map(seeded, J, chunksize=3))
    print('PLANTED TRIGGERS, the rate reader: %d long deep dips, %d days, 12 sets a trigger, 5 in 100 of scatter; which of %d quantities it names' % (len(A), len(set(day)), len(ALL)))
    for k in range(len(NAMES) - 2): v = [r[1] for r in R if r[0] == k and r[1] >= 0]; print('   released by %-36s named %3.0f%% | %s' % (ALL[k], 100 * np.mean([x == k for x in v]) if v else float('nan'), '; '.join('%s %d' % (ALL[i], v.count(i)) for i in sorted(sorted(set(v)), key=lambda i: -v.count(i))[:4])))
    for nm, ks in (('light (any band)', (7, 11, 12, 13)), ('pitch', (8,))): h = np.array([r[2:] for r in R if r[0] in ks and np.isfinite(r[2])]); print('   HEAD TO HEAD, planted %s: pitch adds to the light level %+.2f (90 of 100 %+.2f to %+.2f), the light level adds to pitch %+.2f (%+.2f to %+.2f); pitch adds more in %d of %d' % (nm, np.median(h[:, 0]), *np.quantile(h[:, 0], [.05, .95]), np.median(h[:, 1]), *np.quantile(h[:, 1], [.05, .95]), (h[:, 0] > h[:, 1]).sum(), len(h)))
    li = [r[1] for r in R if r[0] in (7, 11, 12, 13) and r[1] >= 0]; pi = [r[1] for r in R if r[0] == 8 and r[1] >= 0]; print('   LIGHT AGAINST PITCH: planted light triggers (any band) called pitch %d of %d; planted pitch triggers called light %d of %d' % (sum(x in (8, 15, 19) for x in li), len(li), sum(x in FAMILY and FAMILY[x] == 'light' for x in pi), len(pi)))
if mode == 'release':
    sharp = [r['jump'] >= 1.5 for r in A]; low = [r['low_pitch'] < 4 for r in A]
    for tag, on in (('ALL LONG DEEP DIPS', [True] * len(A)), ('ONLY THOSE THAT END IN A JUMP OF x1.5 OR MORE IN 10 s', sharp), ('WITHOUT THETA, bottoms under 4 a second', low)):
        k = [i for i, o in enumerate(on) if o]; z, dd, ee = [Z[i] for i in k], [day[i] for i in k], [ep[i] for i in k]
        with ProcessPoolExecutor(4) as p:
            one, both = (np.array(q) for q in p.map(singles, [(z, dd, ee, 0, s, True) for s in (False, True)])); one, sett, mid = one[:, 0], both[:, 0], both[:, 1]; ran = np.array(list(p.map(singles, [(z, dd, ee, 7 + s, True, False) for s in range(40)])))[:, :, 0]; top = int(np.argmax(sett)); P = list(p.map(couples, [(z, dd, ee, 8, j, True) for j in range(len(ALL)) if j != 8] + [(z, dd, ee, j, 8, True) for j in range(len(ALL)) if j != 8]))
        print('\n%s: %d dips, %d days, %d quantities; worth = log likelihood a release over a steady rate, on days left out' % (tag, len(k), len(set(dd)), len(ALL))); print('   %-36s | one threshold for all | one a detector setting (middle day) | at random moments | pitch adds to it | it adds to pitch' % 'quantity'); add = {(i, j): g for i, j, g in P}
        for q in np.argsort(sett)[::-1]: print('   %-36s | %+6.2f                | %+6.2f (%+.2f)          | %+5.2f, best of 40 %+5.2f | %s | %s' % (ALL[q], one[q], sett[q], mid[q], np.median(ran[:, q]), ran[:, q].max(), '%+5.2f, %2d of %2d days' % (add[q, 8].mean(), (add[q, 8] > 0).sum(), len(add[q, 8])) if q != 8 else '                  ', '%+5.2f, %2d of %2d days' % (add[8, q].mean(), (add[8, q] > 0).sum(), len(add[8, q])) if q != 8 else ''))
    R, y, I = steps(Z, [X.shape[1] for X, b in Z]); print('\nHOW OFTEN A DIP LETS GO AT EACH VALUE, after the bottom, all %d dips' % len(A))
    for k, e in ((8, [1.5, 3, 4, 5, 5.5, 6, 6.5, 7, 7.5, 8, 9, 13]), (16, [0, .3, .45, .6, .75, .9, 1.05, 3]), (3, [0, 100, 200, 300, 400, 600, 800, 1200, 3000]), (4, [0, 500, 1000, 1500, 2000, 3000, 4500, 7000, 20000])):
        x = np.exp(R[:, k]); print('   %-32s ' % ALL[k] + ' | '.join('%g to %g: %d in %d s, %.1f a 1,000 s' % (a, b, y[m].sum(), STEP * m.sum(), 1000 * y[m].sum() / (STEP * m.sum())) for a, b in zip(e, e[1:]) for m in [(x >= a) & (x < b)] if m.sum()))
    print('\nDAY BY DAY, middle of its dips: pitch at the start, at the bottom, at the release | light at the release over the level outside | seconds from bottom to release'); T = []
    for d in sorted(set(day)): k = [i for i in range(len(A)) if day[i] == d]; at2 = lambda i: at(Z[i][0], Z[i][0].shape[1]); s0 = np.median([np.median(Z[i][0][8][8:30]) for i in k]); e0 = np.median([at2(i)[8] for i in k]); lo = np.median([A[i]['low_pitch'] for i in k]); lr = np.median([at2(i)[16] for i in k]); w = np.median([A[i]['len'] - A[i]['low_at'] for i in k]); T.append((s0, lo, e0, lr, w)); print('   %d: %d dips | %.1f, %.2f, %.1f | %.2f | %4.0f s' % (d, len(k), *T[-1]))
    T = np.log(np.array(T)); f = lambda x: 'x%.2f' % np.exp(np.nanstd(x, ddof=1)); print('   spread over %d days: pitch at the start %s, at the bottom %s, at the release %s, release over start %s | light at the release over outside %s | seconds bottom to release %s' % (len(T), f(T[:, 0]), f(T[:, 1]), f(T[:, 2]), f(T[:, 2] - T[:, 0]), f(T[:, 3]), f(T[:, 4])))

def centered(v):
    None
    o = np.isfinite(v); r = np.zeros(len(v)); r[o] = rankdata(v[o]) - (o.sum() + 1) / 2; return r
GQ = np.arange(-8, 4.01, .25); rk = lambda a, b: float(np.corrcoef(rankdata(a), rankdata(b))[0, 1])
def bend(y):
    None
    t = np.linspace(-1, 1, len(y)); l = np.log(y / np.median(y)); S = []
    for q in GQ: z = l if q == 0 else np.expm1(q * l) / q; w = np.polyval(np.polyfit(t, z, 1), t); S.append(np.mean(((w if q == 0 else np.log(np.maximum(1 + q * w, 1e-4)) / q) - l) ** 2))
    return float(GQ[int(np.argmin(S))])
def curve(q, lo, hi, n): u = np.linspace(0, 1, n); return lo * (hi / lo) ** u if q == 0 else (lo ** q + (hi ** q - lo ** q) * u) ** (1 / q)
def votes(x, day): x, day = np.asarray(x, float), np.asarray(day); return np.array([np.nanmedian(x[day == d]) for d in sorted(set(day))])
def climbers(): A = [r for r in pick(200, 9999, True) if r['len'] - r['low_at'] >= 100]; return A, [tracks(r) for r in A], [r['d'] for r in A]
if mode == 'pullplant':
    A, Z, day = climbers(); g = np.random.default_rng(3); print('PLANTED CLIMBS: the real bottoms, releases and lengths of %d dips on %d days, the real wobble left over after each dip\'s own best curve, put back in shuffled 40 s blocks' % (len(A), len(set(day))))
    for name, k in (('pitch', 8), ('light', 7)):
        for q in (2, 1, 0, -1, -2, -3, -5):
            got = []
            for (X, b) in Z:
                y = X[k][b:-10]; q0 = bend(y); w = np.log(y) - np.log(curve(q0, *np.exp(np.polyfit(np.linspace(0, 1, len(y)), np.log(y), 1) @ np.array([[0, 1], [1, 1]])), len(y))); w = w - np.convolve(np.pad(w, 100, mode='edge'), np.ones(201) / 201, 'valid'); B = [w[i:i + 40] for i in range(0, len(w), 40)]; w = np.concatenate([B[i] for i in g.permutation(len(B))]); got.append(bend(curve(q, np.median(y[:20]), np.median(y[-20:]), len(y)) * np.exp(w)))
            v = votes(got, day); print('   %s, power %+d put in: middle of the days %+.2f, 90 of 100 dips %+.1f to %+.1f' % (name, q, np.median(v), *np.quantile(got, [.05, .95])))
def before(X, k, f, m):
    None
    y, v = X[k][:m - 10], X[8][:m - 10]; top = np.median(X[k][m - 25:m - 10]); h = np.flatnonzero(y <= f * top); return (np.nan,) * 2 if not len(h) else (float(m - h[-1]), float(v[h[-1]:].sum()))
if mode == 'pull':
    A, Z, day = climbers(); eps = lambda r: readers()['']['G']['epoch'](r['obs']); low = np.array([r['low_pitch'] for r in A]); th = low >= 4; U = np.array(sorted(set(day))); D = np.array(day); g = np.random.default_rng(4); T = np.array([r['len'] - r['low_at'] for r in A], float)
    print('%d long deep dips with a climb of 100 s or more, %d days\n\nTHE SHAPE OF THE CLIMB, bottom to release: the power that makes it run straight (1 the same amount a second, 0 the same fraction a second, -1 the same fraction an own beat, above 1 a spring coming to rest, below -1 running away)' % (len(A), len(U)))
    for name, k in (('pitch', 8), ('light', 7)):
        q = np.array([bend(X[k][b:-10]) for X, b in Z]); v = votes(q, D); half = np.array([(np.log(X[k][b + int(t / 2)]) - np.log(X[k][b])) / (np.log(np.median(X[k][-25:-10])) - np.log(X[k][b])) for (X, b), t in zip(Z, T)]); h = votes(half, D)
        print('   %s: middle of the days %+.2f | days below 1: %d, below 0: %d, below -1: %d of %d | share of the climb (in log) done at half time, middle day %.2f, days under a half %d | theta days %+.2f, the rest %+.2f\n      day by day: %s' % (name, np.median(v), (v < 1).sum(), (v < 0).sum(), (v < -1).sum(), len(v), np.median(h), (h < .5).sum(), np.median(q[th]), np.median(votes(q[~th], D[~th])), ' '.join('%d:%+.1f' % z for z in zip(U, v))))
    print('\nTHE LAST RUN-UP: how long before the release the quantity last stood at this share of its value there; middle of the days and spread over days, in seconds and in own beats')
    for name, k in (('pitch', 8), ('light', 7)):
        for tag, sel in (('all', np.ones(len(A), bool)), ('no theta', ~th)):
            for f in (.9, .8, .7, .6, .5): a = np.array([before(X, k, f, X.shape[1]) for X, b in Z]); s, n = (np.log(votes(a[sel, i], D[sel])) for i in (0, 1)); ok = np.isfinite(s); print('   %s at %.0f%% (%s): %4.0f s, x%.2f | %5.0f beats, x%.2f | share of the climb x%.2f | %d days' % (name, 100 * f, tag, np.exp(np.median(s[ok])), np.exp(s[ok].std(ddof=1)), np.exp(np.median(n[ok])), np.exp(n[ok].std(ddof=1)), np.exp((s - np.log(votes(T[sel], D[sel])))[ok].std(ddof=1)), ok.sum()))
    E = np.array([[1 / max(at(more(X, b), X.shape[1])[i], 1e-5) for i in (17, 20, 18, 21)] if np.isfinite(at(X, X.shape[1])[17]) else [np.nan] * 4 for X, b in Z]); print('\nTHE PULL AT THE RELEASE, time to grow by e at the pace of the last minute (middle day, spread, days where it was climbing)')
    for i, name in enumerate(('light, seconds', 'pitch, seconds', 'light, own beats', 'pitch, own beats')): v = np.log(votes(np.where(E[:, i] < (5e3 if i < 2 else 5e4), E[:, i], np.nan)[~th], D[~th])); v = v[np.isfinite(v)]; print('   %-18s %5.0f, x%.2f, %d days | %s' % (name, np.exp(np.median(v)), np.exp(v.std(ddof=1)), len(v), ' '.join('%.0f' % x for x in sorted(np.exp(v)))))
    e = np.array([at(X, X.shape[1]) for X, b in Z]); start = np.array([np.median(X[8][8:30]) for X, b in Z]); bot = lambda k: np.array([X[k][b] for X, b in Z]); N = np.array([X[8][b:].sum() for X, b in Z]); setting = np.array([eps(r) for r in A]); flat = lambda x: np.log(x) - np.array([np.nanmean([np.nanmean(np.log(x)[(setting == w) & (D == d)]) for d in set(D[setting == w])]) for w in setting])
    print('\nTHE THRESHOLD AGAINST THE BOTTOM, one vote a day')
    for tag, sel in (('all', np.ones(len(A), bool)), ('no theta', ~th)):
        x, y = np.log(votes(low[sel], D[sel])), np.log(votes(e[sel, 8], D[sel])); n = len(x); null = np.array([rk(x, g.permutation(y)) for _ in range(20000)]); c = np.polyfit(x, y, 1); lo = [np.polyfit(np.delete(x, i), np.delete(y, i), 1)[0] for i in range(n)]; print('   %s, %d days: pitch at the release against the lowest pitch %+.2f (%.5f); release grows as bottom to the %.2f (%.2f to %.2f, any day out): 0 is one fixed threshold, 1 a fixed rise | spread of the release x%.2f, after this line x%.2f, of the rise x%.2f' % (tag, n, rk(x, y), (abs(null) >= abs(rk(x, y))).mean(), c[0], min(lo), max(lo), np.exp(y.std(ddof=1)), np.exp((y - np.polyval(c, x)).std(ddof=2)), np.exp((y - x).std(ddof=1))))
    M = {'climb, seconds': np.log(T), 'climb, own beats': np.log(N), 'pull a second': np.log(np.log(e[:, 8] / low) / T), 'pull a beat': np.log(np.log(e[:, 8] / low) / N)}; miss = np.array([X[6][b] for X, b in Z]); V = {'lowest pitch': np.log(low), 'light at the bottom': flat(bot(7)), 'light outside': flat(e[:, 7] / e[:, 16]), 'bottom over outside light': np.log(bot(16)), 'hardness at the bottom': flat(bot(9)), 'seconds of sinking': np.log(np.array([max(r['low_at'], 5) for r in A])), 'depth of the sink (start over lowest)': np.log(start / low), 'light gone missing by the bottom': np.log(np.maximum(miss, 1e3)), 'light in a beat at the bottom': flat(bot(10))}
    for tag, sel in (('all', np.ones(len(A), bool)), ('no theta', ~th)):
        print('\nWHAT THE PULL FOLLOWS (%s), one vote a day, %d days; %d pairs tried; rank, chance' % (tag, len(set(D[sel])), len(M) * len(V))); C = {}; Q = {k: votes(v[sel], D[sel]) for k, v in {**M, **V}.items()}; order = [g.permutation(len(set(D[sel]))) for _ in range(4000)]; best = np.zeros(4000)
        for j, w in enumerate(V):
            row = []
            for m in M: x, y = Q[w], Q[m]; o = np.isfinite(x) & np.isfinite(y); r = rk(x[o], y[o]); rx, ry = (centered(v) for v in (x, y)); n = np.array([rx @ ry[p] for p in order]) / np.sqrt((rx @ rx) * (ry @ ry)); best = np.maximum(best, abs(n)); row.append('%s %+.2f (%.3f)%s' % (m, r, (abs(n) >= abs(r)).mean(), '' if o.all() else ' on %d days' % o.sum())); C[w, m] = r
            print('   %-38s | %s' % (w, ' | '.join(row)))
        k = max(C, key=lambda c: abs(C[c])); print('   strongest: %s with %s, %+.2f; as strong a best of %d by shuffled days: %.3f' % (*k, C[k], len(C), (best >= abs(C[k])).mean()))
    pairs = [(x, y, a, c) for i, (x, a) in enumerate(zip(low, T)) for y, c, d in zip(low[i + 1:], T[i + 1:], D[i + 1:]) if d == D[i]]; far = [abs(np.log(x / y)) > .1 for x, y, _, _ in pairs]; same, near = ([p for p, f in zip(pairs, far) if f == w] for w in (True, False))
    longer = lambda S: (sum((x < y) == (a > c) for x, y, a, c in S), sum((x < y) != (a > c) for x, y, a, c in S)); print('\nSAME DAY, two dips whose bottoms differ by 10%% or more: the deeper one took longer to climb back in %d, less in %d' % longer(same)); print('   the other %d of the %d same-day pairs, bottoms within 10%%: the deeper one took longer in %d, less in %d; every pair together: longer in %d, less in %d' % (len(near), len(pairs), *longer(near), *longer(pairs)))
if mode == 'next':
    G = {}; [G.setdefault((r['fold'], r['obs']), []).append(r) for r in dips()]; R = []
    for (f, o), L in G.items():
        F = readers()[f]['G']['light'](o)[0]; deep = sorted([r for r in L if r['sure'] >= .6 and r['low_pitch'] < 5.5], key=lambda r: r['a'])
        for r in deep:
            if r['cut'] in ('end', 'both') or r['open']: continue
            e = r['spike_s']; n = next((q for q in deep if q['a'] > e), None); stop = n['a'] if n else len(F); on = np.isfinite(F[e:stop]); gap = 0; end = stop
            for i in range(len(on)):
                gap = 0 if on[i] else gap + 1
                if gap > 60: end = e + i - gap; break
            seen = n is not None and end == stop and n['cut'] not in ('start', 'both'); L2 = F[e:end]; R.append(dict(r=r, d=r['d'], wait=float(end - e), seen=seen, light=float(np.nanmean(L2) * (end - e)) if np.isfinite(L2).any() else 0., n=n if seen else None, start=float(np.nanmedian(F[max(end - 60, 0):end])) if np.isfinite(F[max(end - 60, 0):end]).any() else np.nan))
    print('FROM ONE THROW TO THE NEXT DEEP DIP: %d throws, %d with the next dip seen in unbroken data, %d where the satellite left first ("at least")' % (len(R), sum(q['seen'] for q in R), sum(not q['seen'] for q in R)))
    for q in sorted(R, key=lambda q: q['r']['day']):
        if q['seen'] or q['wait'] > 400: print('   day %.4f | dip %4d s, lowest %.2f | wait %s%4.0f s | %s' % (q['r']['day'], q['r']['len'], q['r']['low_pitch'], '' if q['seen'] else 'at least ', q['wait'], 'next: %4d s %s, lowest %.2f' % (q['n']['sec'], q['n']['cut'], q['n']['low_pitch']) if q['seen'] else ''))
    g = np.random.default_rng(6)
    def conc(S, size):
        None
        P = {}
        for i, a in enumerate(S):
            for j, b in enumerate(S):
                if a['d'] >= b['d'] or not np.isfinite(size[i] + size[j]) or size[i] == size[j]: continue
                w = 1 if a['wait'] > b['wait'] and b['seen'] else -1 if b['wait'] > a['wait'] and a['seen'] else 0
                if w: P.setdefault((a['d'], b['d']), []).append((w > 0) == (size[i] > size[j]))
        return np.mean([np.mean(v) for v in P.values()]) if P else np.nan, len(P)
    for tag, S in (('every deep dip', R), ('every deep dip, waits under 60 s left out (one dip cut in two by a flicker)', [q for q in R if not (q['seen'] and q['wait'] < 60)]), ('long ones only (200 s or more), waits of 60 s or more', [q for q in R if q['r']['len'] >= 200 and not (q['seen'] and q['wait'] < 60)]), ('long, no theta, waits of 60 s or more', [q for q in R if q['r']['len'] >= 200 and q['r']['low_pitch'] < 4 and not (q['seen'] and q['wait'] < 60)])):
        s = [q for q in S if q['seen']]; d = np.array([q['d'] for q in s]); print('\n%s: %d waits seen on %d days, %d more at least' % (tag, len(s), len(set(d)), len(S) - len(s)))
        if len(set(d)) < 5: continue
        W = {'seconds to the next dip': [q['wait'] for q in s], 'light shone to the next dip': [q['light'] for q in s]}; B = {'depth before (1 over lowest pitch)': [1 / q['r']['low_pitch'] for q in s], 'length before': [q['r']['len'] for q in s], 'depth of the next': [1 / q['n']['low_pitch'] if q['n']['sec'] > 60 else np.nan for q in s], 'length of the next, where seen whole': [q['n']['len'] if q['n']['whole'] else np.nan for q in s]}
        for w, x in W.items():
            for b, y in B.items():
                X, Y = votes(np.log(x), d), votes(np.log(y), d); o = np.isfinite(X) & np.isfinite(Y); X, Y = X[o], Y[o]
                if len(X) >= 5: r = rk(X, Y); print('   %-28s against %-38s %+.2f on %2d days, shuffled as strong %.3f' % (w, b, r, len(X), np.mean([abs(rk(X, g.permutation(Y))) >= abs(r) - 1e-9 for _ in range(4000)])))
        for b, z in (('deeper', [1 / q['r']['low_pitch'] for q in S]), ('longer', [q['r']['len'] for q in S])):
            c, n = conc(S, z); u = sorted({q['d'] for q in S}); nul = []
            for _ in range(1000): p = dict(zip(u, g.permutation(u))); by = {k: np.mean([v for v, q in zip(z, S) if q['d'] == k]) for k in u}; nul.append(conc(S, [by[p[q['d']]] for q in S])[0])
            print('   with the "at least" waits: after the %s dip the wait is longer in %.0f%% of %d day pairs; shuffled days as far from half %.3f' % (b, 100 * c, n, np.mean(abs(np.array(nul) - .5) >= abs(c - .5))))

PI = np.exp(np.linspace(np.log(20), np.log(250), 90))
def wob(y):
    None
    l = np.log(y); l = l - np.convolve(np.pad(l, 150, mode='reflect'), np.hanning(303)[1:-1] / np.hanning(303)[1:-1].sum(), 'valid'); n = len(l); h = np.hanning(n); f = np.fft.rfftfreq(n)[1:]; p = abs(np.fft.rfft(l * h))[1:] ** 2; k = (f > 1 / 250) & (f < 1 / 20); c = np.polyfit(np.log(f[k]) + 4.3, np.log(p[k] + 1e-12), 2); q = abs(np.exp(-2j * np.pi * np.arange(n)[None] / PI[:, None]) @ (l * h)) ** 2; return q / np.exp(np.polyval(c, -np.log(PI) + 4.3) + .5772), c, l.std()
def fake(n, c, sd, g): f = np.fft.rfftfreq(4 * n); f[0] = f[1]; a = np.exp(.5 * np.polyval(c, np.log(np.clip(f, 1 / 250, 1 / 20)) + 4.3)); x = np.fft.irfft(a * np.exp(2j * np.pi * g.random(len(f))) * np.sqrt(g.exponential(1, len(f))))[:n]; return np.exp(x / x.std() * sd)
def pile(P, day): D = np.array(day); return np.mean([np.mean([p for p, d in zip(P, D) if d == u], 0) for u in sorted(set(day))], 0)
def madeup(a):
    I, day, amp, seed, n = a; g = np.random.default_rng(seed); O = []
    for _ in range(n): O.append(pile([wob(fake(m, c, sd, g) * np.exp(amp * np.sin(2 * np.pi * (np.arange(m) / 100 + g.random()))))[0] for m, c, sd in I], day))
    return np.array(O)
if mode in ('inside', 'insideplant'):
    A = [r for r in pick(200, 9999, True) if r['len'] >= 400]; Z = [raw(r)[:2] for r in A]; day = [r['d'] for r in A]
    for name, k in (('pitch', 1), ('light', 0)):
        Y = [X[k][10:-20] for X in Z]; W = [wob(y) for y in Y]; I = [(len(y), w[1], w[2]) for y, w in zip(Y, W)]; S = pile([w[0] for w in W], day)
        with ProcessPoolExecutor(4) as p:
            N = np.concatenate(list(p.map(madeup, [(I, day, 0., s, 75) for s in range(4)]))); top = np.quantile(N.max(1), .95)
            if mode == 'insideplant': print('%s, a steady 100 s wobble put into made-up dips with the real wobble\'s own colour, %d dips, %d days (highest point beats 95 of 100 made-up sets and sits at 90 to 111 s):' % (name, len(A), len(set(day))) + ' | '.join('%.1f%%: found %3.0f%%' % (100 * a, 100 * np.mean([(x.max() > top) and 90 < PI[x.argmax()] < 111 for x in np.concatenate(list(p.map(madeup, [(I, day, a, 50 + s, 15) for s in range(4)])))])) for a in (0, .01, .02, .03, .05)))
        if mode == 'inside': i = int(S.argmax()); j = abs(PI - 100).argmin(); print('%s inside %d dips of 400 s or more, %d days: the tallest period is %.0f s, %.2f times the dip\'s own smooth law; made-up dips with no tick reach that anywhere from 20 to 250 s in %.3f | at 100 s %.2f (made-up middle %.2f, 90 of 100 within %.2f to %.2f) | typical wobble %.1f%%' % (name, len(A), len(set(day)), PI[i], S[i], (N.max(1) >= S[i]).mean(), S[j], np.median(N[:, j]), *np.quantile(N[:, j], [.05, .95]), 100 * np.median([w[2] for w in W]))); print('   every tenth period: ' + ' '.join('%.0f:%.2f' % (PI[x], S[x]) for x in range(0, 90, 6)))

def last(v, f, m=None):
    None
    m = len(v) if m is None else m; top = np.median(v[max(m - 25, 0):m - 10]); h = np.flatnonzero(v[:m - 10] <= f * top); return (np.nan, np.nan) if not len(h) else (float(m - h[-1]), float(v[h[-1]:m].sum()))
sx = lambda y: float(np.exp(np.nanstd(np.log(y), ddof=1)))
def three_ways(V, T, D, f):
    None
    a = np.array([last(v, f) for v in V]); s, n, h = votes(a[:, 0], D), votes(a[:, 1], D), votes(a[:, 0] / T, D); return s, n, h
def shapes(kind, B, g, f0=.7, sec=123., beats=613.):
    None
    O = []
    for lo, hi, n, w in B:
        if kind == 'one shape': y = curve(-1.75, lo, hi, n)
        else:
            u = max(f0 * hi, lo * 1.02); k = sec if kind == 'seconds' else beats / (.85 * hi); k = int(np.clip(k, 20, n - 20)); y = np.r_[curve(-1., lo, u, n - k), curve(-1.75, u, hi, k)]
        q = [w[i:i + 40] for i in range(0, len(w), 40)]; q = np.concatenate([q[i] for i in g.permutation(len(q))])[:n]; O.append(y[:len(q)] * np.exp(q))
    return O
def enders(lo=0, hi=99999, deep=5.5): return [r for r in dips() if r['cut'] not in ('end', 'both') and not r['open'] and r['sure'] >= .6 and r['low_pitch'] < deep and lo <= r['len'] < hi and r['len'] - r['low_at'] >= 30]
def smooth(r): nu = np.array(r['_nu']); return sm(np.r_[nu, np.full(max(r['len'] - len(nu), 0), nu[-1])][:r['len']])
FS_ = (.9, .8, .7, .6, .5)
if mode in ('runup', 'runupplant'):
    A = [r for r in enders(200) if r['cut'] == '' and r['len'] - r['low_at'] >= 100]; V = [smooth(r) for r in A]; D = np.array([r['d'] for r in A]); T = np.array([r['len'] - r['low_at'] for r in A], float); low = np.array([r['low_pitch'] for r in A]); g = np.random.default_rng(11)
if mode == 'runupplant':
    B = []; GAP = (lambda q: np.log(sx(q[1]) / sx(q[0])))(three_ways(V, T, D, .7))
    for v, r in zip(V, A): y = v[r['low_at']:-10]; q = bend(y); w = np.log(y) - np.log(curve(q, np.median(y[:20]), np.median(y[-20:]), len(y))); w = w - np.convolve(np.pad(w, 100, mode='edge'), np.ones(201) / 201, 'valid'); B.append((np.median(y[:20]), np.median(y[-20:]), len(y), w))
    print('THREE MADE-UP HOLES, %d dips on %d days, real bottoms, releases, climb lengths and wobble; spread over days of the last climb from 70%% of the release pitch: seconds | own beats | share of the climb (middle of 60 sets, 90 of 100 within)' % (len(A), len(set(D))))
    for kind in ('one shape', 'beats', 'seconds'): R = np.array([[sx(z) for z in three_ways(shapes(kind, B, g), T, D, .7)] for _ in range(60)]); print('   %-44s ' % {'one shape': 'one shape, stretched to each length', 'beats': 'any slow part, then 613 of its own beats', 'seconds': 'any slow part, then 123 of our seconds'}[kind] + ' | '.join('x%.2f (x%.2f to x%.2f)' % (np.median(R[:, i]), *np.quantile(R[:, i], [.05, .95])) for i in range(3)) + ' | beats looser than seconds by as much as on the hole (%.3f in log) in %.2f of sets' % (GAP, np.mean(np.log(R[:, 1] / R[:, 0]) >= GAP)))
if mode == 'runup':
    def show(tag, V, T, D):
        n = 0; print('\n%s: %d dips, %d days' % (tag, len(V), len(set(D))))
        for f in FS_:
            s, b, h = three_ways(V, T, D, f); k = np.isfinite(s)
            if k.sum() < 4: print('   from %.0f%%: only %d days got that low' % (100 * f, k.sum())); continue
            J = [sx(np.delete(s[k], i)) for i in range(k.sum())]; i = np.array([g.integers(0, k.sum(), k.sum()) for _ in range(4000)]); S = [np.log(x[k])[i].std(1, ddof=1) for x in (s, b, h)]; print('   from %.0f%% of the release pitch: %4.0f s, x%.2f over days (any day out x%.2f to x%.2f) | %5.0f own beats, x%.2f | share of the climb %.2f, x%.2f | redrawn days where beats are the steadier %.3f, the share %.3f | %d days' % (100 * f, np.nanmedian(s), sx(s), min(J), max(J), np.nanmedian(b), sx(b), np.nanmedian(h), sx(h), (S[1] < S[0]).mean(), (S[2] < S[0]).mean(), k.sum()))
    show('LONG DEEP DIPS SEEN WHOLE', V, T, D); th = low >= 4; W = [v for v, t in zip(V, th) if not t]; show('the same without theta', W, T[~th], D[~th])
    E = enders(200); D2 = np.array([r['d'] for r in E]); T2 = np.array([max(r['len'] - r['low_at'], 1) for r in E], float); show('EVERY LONG DEEP DIP WITH ITS END SEEN, start seen or not', [smooth(r) for r in E], T2, D2)
    s70 = votes([last(v, .7)[0] for v in V], D); U = np.array(sorted(set(D))); print('\nTHE LAST CLIMB FROM 70%%, day by day (seconds): %s' % ' '.join('%d:%.0f' % z for z in zip(U, s70) if np.isfinite(z[1])))
    k = np.isfinite(s70); print('does it follow anything? one vote a day, rank and shuffled chance, %d days' % k.sum()); Vv = {'length of the whole climb': votes(T, D), 'length of the dip': votes([r['len'] for r in A], D), 'lowest pitch': votes(low, D), 'pitch at the release': votes([np.median(v[-25:-10]) for v in V], D), 'seconds of sinking': votes([r['low_at'] for r in A], D), 'the date': U.astype(float)}
    for n, x in Vv.items(): r = rk(x[k], s70[k]); q = np.array([rk(x[k], g.permutation(s70[k])) for _ in range(5000)]); print('   %-28s %+.2f (%.3f)' % (n, r, (abs(q) >= abs(r) - 1e-9).mean()))
    fixed = lambda v, l: (lambda h: float(len(v) - h[-1]) if len(h) and np.median(v[-25:-10]) > l else np.nan)(np.flatnonzero(v[:-10] <= l)); print('from a fixed pitch instead of a share of the release pitch: ' + ' | '.join('last at %.1f a second %.0f s before the release, x%.2f over %d days' % (l, np.nanmedian(q), sx(q), np.isfinite(q).sum()) for l in (5.5, 5., 4.5, 4., 3.5) for q in [votes([fixed(v, l) for v in V], D)]))
    print('\nSHORT DIPS (50 to 200 s, under 5.5 a second): are they only the last climb?'); Sh = enders(50, 200)
    for d in sorted({r['d'] for r in Sh}): q = [r for r in Sh if r['d'] == d]; a = np.array([[last(smooth(r), f)[0] for f in FS_[:3]] for r in q]); print('   day %d: %d dips of %d to %d s, bottom at %.0f%% of the release pitch (middle) | from 90%% %.0f s, from 80%% %.0f s (%d dips got there), from 70%% %s' % (d, len(q), min(r['len'] for r in q), max(r['len'] for r in q), 100 * np.median([r['low_pitch'] / np.median(smooth(r)[-25:-10]) for r in q]), np.nanmedian(a[:, 0]), np.nanmedian(a[:, 1]), np.isfinite(a[:, 1]).sum(), '%.0f s (%d dips)' % (np.nanmedian(a[:, 2]), np.isfinite(a[:, 2]).sum()) if np.isfinite(a[:, 2]).any() else 'none got there'))
    print('\nAT RANDOM MOMENTS of the same climbs instead of the release (200 sets): '+' | '.join('from %.0f%%: middle %.0f s, spread x%.2f, tighter than the release in %.3f' % (100 * f, np.median([np.nanmedian(z) for z in Q]), np.median([sx(z) for z in Q]), np.mean([sx(z) <= sx(votes([last(v, f)[0] for v in V], D)) for z in Q])) for f in (.8, .7) for Q in [[votes([last(v, f, int(g.integers(r['low_at'] + 60, len(v) - 5)))[0] for v, r in zip(V, A)], D) for _ in range(200)]]))
if mode == 'road':
    A = enders(200); V = [smooth(r) for r in A]; D = np.array([r['d'] for r in A]); LV = [2.5, 3, 3.5, 4, 4.5, 5, 5.5, 6, 6.5, 7, 7.5]
    for tag, sel in (('bottoms under 4 a second', [r['low_pitch'] < 4 for r in A]), ('theta, bottoms of 4 or more', [r['low_pitch'] >= 4 for r in A])):
        sel = np.array(sel); print('\nTHE ROAD UP, %s: %d dips, %d days; from the last second at one pitch to the last second at the next' % (tag, sel.sum(), len(set(D[sel])))); C = np.array([[(lambda h: h[-1] if len(h) and v[-25:-10].mean() > l and r['low_pitch'] < l else np.nan)(np.flatnonzero(v <= l)) for l in LV] for v, r, k in zip(V, A, sel) if k], float); N = np.array([[v[int(a):int(b)].sum() if np.isfinite(a + b) else np.nan for a, b in zip(c, c[1:])] for c, v in zip(C, [v for v, k in zip(V, sel) if k])])
        for i in range(len(LV) - 1): s, n = votes(C[:, i + 1] - C[:, i], D[sel]), votes(N[:, i], D[sel]); k = np.isfinite(s) & (s > 0); print('   %.1f to %.1f: %4.0f s, x%.2f | %5.0f own beats, x%.2f | %d days' % (LV[i], LV[i + 1], np.median(s[k]), sx(s[k]), np.median(n[k]), sx(np.maximum(n[k], 1)), k.sum()) if k.sum() > 3 else '   %.1f to %.1f: %d days' % (LV[i], LV[i + 1], k.sum()))
    F = [r for r in dips() if r['whole'] and r['sure'] >= .6 and r['low_pitch'] < 4 and r['len'] >= 200 and r['low_at'] > 40]; Dd = np.array([r['d'] for r in F]); print('\nTHE FALL AT THE START, bottoms under 4: %d dips, %d days; from the start until the pitch first stands at this share of its value over seconds 8 to 30' % (len(F), len(set(Dd))))
    for f in (.9, .8, .7, .6, .5): q = [(lambda v: (lambda h: float(h[0]) if len(h) else np.nan)(np.flatnonzero(v <= f * np.median(v[8:30]))))(smooth(r)) for r in F]; s = votes(q, Dd); h = votes(np.array(q) / np.array([r['low_at'] for r in F]), Dd); k = np.isfinite(s) & (s > 0); print('   to %.0f%%: %4.0f s, x%.2f over %d days | as a share of the sinking x%.2f' % (100 * f, np.median(s[k]), sx(s[k]), k.sum(), sx(h[k])))
