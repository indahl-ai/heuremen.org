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
def LU(): return lib('grs1915_lineup.py')
@functools.lru_cache(None)
def RATE(): W = lib('grs1915_watch.py'); return W['fit'], W['gain']
GAIN = (50163, 50188, 51259, 51677); BAND = ['all light', 'soft', 'middle', 'hard']; KEY = ['F', 'b0', 'b1', 'b2']; STEP = 10
sx = lambda y: float(np.exp(np.nanstd(np.log(y), ddof=1)))
rk = lambda a, b: float(np.corrcoef(rankdata(a), rankdata(b))[0, 1])
def votes(x, day): x, day = np.asarray(x, float), np.asarray(day); return np.array([np.nanmedian(x[day == d]) if np.isfinite(x[day == d]).any() else np.nan for d in sorted(set(day))])
def price(a, b, g, n=4000): o = np.isfinite(a) & np.isfinite(b); a, b = a[o], b[o]; c = rk(a, b); return c, float(np.mean([abs(rk(g.permutation(a), b)) >= abs(c) - 1e-9 for _ in range(n)])), int(o.sum())
@functools.lru_cache(None)
def stretches():
    None
    L = LU()['LINE'](); A = L['whole']()[1]; sm = LU()['smooth']; O = []
    for q in L['runs']():
        for s in q['stretch']:
            r, n = s['row'], s['length']
            if not (s['beat'] and s['end'] and s['start'] and n >= 60): continue
            a, b = q['at'] + max(s['t0'] - q['a'], 0), q['at'] + max(s['t1'] - q['a'], 1); nu = A['s_nu'][r['nu_at']:r['nu_at'] + r['sec']].astype(float); nu = np.r_[nu, np.full(max(n - len(nu), 0), nu[-1])][:n]; f = []
            for k in KEY: x = A[k][a:b].astype(float); x = np.r_[x, np.full(max(n - len(x), 0), np.nan)][:n]; i = np.arange(n); g = np.isfinite(x); f.append(sm(np.interp(i, i[g], x[g])) if g.sum() > 20 else np.full(n, np.nan))
            O.append(dict(day=q['day'], obs=q['obs'], new=q['fold'] == 'all/', n=n, v=sm(nu), L=np.array(f), low=s['pitch'], b=min(r['low_at'], n - 1), deep=s['deep'], fired=s['fired'], jump=r['jump'], ep=int(np.searchsorted(GAIN, q['tt']))))
    return O
def dips(least=200):
    None
    return [s for s in stretches() if s['deep'] and s['fired'] and s['n'] >= least and s['n'] - s['b'] > 51 and np.isfinite(s['L']).all() and (s['L'] > 0).all() and max(np.median(s['v'][8:30]), np.median(s['v'][-25:-10])) >= 1.25 * s['low']]
def tick(s, under=0.): return np.log(np.maximum(s['L'] - np.array([under, 0, 0, under])[:, None], 1.) / s['v'])
def mjy(d, head=None):
    None
    assert any('flareK (dereddened)' in l for l in open(H + '/grs1915_fired.tsv') if l[:1] == '#'), 'the table no longer says its infrared column is dust corrected'
    y = float(d['flareK_mJy']) if d['flareK_mJy'] else float(d['smax15_mJy']) if d['smax15_mJy'] else float(d['flare15_mJy']) / .653 if d['flare15_mJy'] else np.nan
    assert not y > 700, 'a throw of %.0f mJy: more than this hole gave in any of these papers, a scale was applied twice' % y; return y
own = lambda e: np.median(e[:, 8:30], 1)
@functools.lru_cache(None)
def quiet():
    None
    D = {}; [D.setdefault((s['day'], s['ep']), []).append(np.median(tick(s), 1)) for s in stretches() if not s['deep'] and np.isfinite(s['L']).all()]; day = {k[0]: np.median(v, 0) for k, v in D.items()}; E = {}; [E.setdefault(k[1], []).append(np.median(v, 0)) for k, v in D.items()]; return day, {k: np.median(v, 0) for k, v in E.items()}
def lines(s): e = tick(s); d, h = quiet(); no = np.full(4, np.nan); return own(e), d.get(s['day'], no), h.get(s['ep'], no)
END = lambda x: np.median(x[..., -25:-10], -1)

if mode == 'lift':
    S = dips(); g = np.random.default_rng(1); looked = 0; d = np.array([s['day'] for s in S]); U = sorted(set(d)); print('%d dips on %d days, 200 s or more, both ends seen, a climb of 51 s or more' % (len(S), len(U)))
    def path(s, z): e = tick(s) - z[:, None]; i = np.arange(s['n']); b = int(np.clip(s['b'], 19, s['n'] - 30)); q = np.r_[np.linspace(18, b, 6), np.linspace(b, s['n'] - 18, 11)[1:]]; return np.array([np.interp(q, i, x) for x in e])
    def path0(s): i = np.arange(s['n']); b = int(np.clip(s['b'], 19, s['n'] - 30)); q = np.r_[np.linspace(18, b, 6), np.linspace(b, s['n'] - 18, 11)[1:]]; return np.array([np.interp(q, i, np.log(x / np.median(x[8:30]))) for x in [s['v']] + list(s['L'])])
    P = np.array([path0(s) for s in S]); show = lambda x: ' '.join('%.2f' % v for v in np.exp(x)); print('\nTHE BEAT AND THE LIGHTS over their own start, middle day: start to bottom in 5 steps | bottom to release in 10')
    for j, nm in enumerate(['the beat'] + BAND): V = np.array([np.median(P[d == u, j], 0) for u in U]); m = np.median(V, 0); print('   %-10s %s | %s' % (nm, show(m[:6]), show(m[6:])))
    print('\nTHE LIFT: light per beat over the line, middle day | days above the line at the bottom, at the release | spread over days at the bottom, at the release')
    for w, wn in enumerate(('OWN start', 'the DAY\'s quiet stretches', 'the HOLE\'s middle day')):
        Q = np.array([path(s, lines(s)[w]) for s in S])
        for j, nm in enumerate(BAND):
            V = np.array([np.median(Q[d == u, j], 0) for u in U]); V = V[np.isfinite(V[:, 0])]; m = np.median(V, 0); looked += 1; print('   %-26s %-10s %s | %s | %.2f, %.2f of %d days | x%.2f, x%.2f' % (wn, nm, show(m[:6]), show(m[6:]), (V[:, 5] > 0).mean(), (V[:, -1] > 0).mean(), len(V), np.exp(V[:, 5].std(ddof=1)), np.exp(V[:, -1].std(ddof=1))))
    print('\nBY KIND, own start: light per beat at the bottom and at the release, middle day (days above)')
    kinds = (('first 104 pointings', lambda s: not s['new']), ('new ones', lambda s: s['new']), ('bottoms under 4', lambda s: s['low'] < 4), ('bottoms of 4 or more', lambda s: s['low'] >= 4), ('dim days (middle light under 900)', lambda s: np.median(s['L'][0]) < 900), ('ends in a jump of x1.5 or more', lambda s: s['jump'] >= 1.5))
    for nm, f in kinds:
        k = [s for s in S if f(s)]; dd = [s['day'] for s in k]; row = []
        for j in range(4): a = votes([tick(s)[j, min(max(s['b'], 19), s['n'] - 30)] - own(tick(s))[j] for s in k], dd); b = votes([END(tick(s)[j]) - own(tick(s))[j] for s in k], dd); looked += 1; row.append('%s x%.2f (%.0f%%), x%.2f (%.0f%%)' % (BAND[j], np.exp(np.median(a)), 100 * (a > 0).mean(), np.exp(np.median(b)), 100 * (b > 0).mean()))
        print('   %-36s %3d dips, %3d days | %s' % (nm, len(k), len(set(dd)), ' | '.join(row)))
    print('\nTHE BACKGROUND, own start: the instrument\'s own counts sit in the hard band; the lift with 0, 10 and 20 counts a second a detector taken off')
    for c in (0., 10., 20.): a = votes([tick(s, c)[3, min(max(s['b'], 19), s['n'] - 30)] - own(tick(s, c))[3] for s in S], d); b = votes([END(tick(s, c)[3]) - own(tick(s, c))[3] for s in S], d); looked += 1; print('   less %2.0f: hard light per beat at the bottom x%.2f, above the line on %.0f%% of days; at the release x%.2f, %.0f%%' % (c, np.exp(np.median(a)), 100 * (a > 0).mean(), np.exp(np.median(b)), 100 * (b > 0).mean()))
    print('\nTHE CONTROL, quiet stretches of 100 s or more, the same read at their own lowest beat'); K = [s for s in stretches() if not s['deep'] and s['n'] >= 100 and s['n'] - s['b'] > 30 and s['b'] > 30 and np.isfinite(s['L']).all() and (s['L'] > 0).all()]; dd = [s['day'] for s in K]
    print('   %d stretches, %d days, beat at the lowest over the start x%.2f | ' % (len(K), len(set(dd)), np.exp(np.median(votes([np.log(s['v'][s['b']] / np.median(s['v'][8:30])) for s in K], dd)))) + ' | '.join('%s x%.2f (%.0f%% of days above)' % (BAND[j], np.exp(np.median(a)), 100 * (a > 0).mean()) for j in range(4) for a in [votes([tick(s)[j, s['b']] - own(tick(s))[j] for s in K], dd)])); looked += 4
    print('\nDOWN AGAINST UP at the same beat, halfway in log between the start and the bottom: light per beat over the start'); M = []
    for s in S:
        v, b = s['v'], s['b']; mid = np.sqrt(np.median(v[8:30]) * v[b]); i, j = np.flatnonzero(v[:b] >= mid), np.flatnonzero(v[b:] >= mid)
        if len(i) and len(j) and b > 40 and v[b] < .8 * np.median(v[8:30]): e = tick(s) - own(tick(s))[:, None]; M.append((s['day'], e[:, i[-1]], e[:, b + j[0]]))
    dd = [m[0] for m in M]
    for j in range(4): a, b, c = (votes(x, dd) for x in ([m[1][j] for m in M], [m[2][j] for m in M], [m[2][j] - m[1][j] for m in M])); looked += 1; print('   %-10s going down x%.2f, coming up x%.2f | up over down x%.2f, more on the way up on %.0f%% of %d days' % (BAND[j], *(np.exp(np.median(x)) for x in (a, b, c)), 100 * (c > 0).mean(), len(c)))
    print('\nthings looked at: %d' % looked)

NAMES = ['seconds since the start', 'seconds since the bottom', 'own beats since the bottom', 'the beat', 'beat over its lowest', 'beat over its start'] + ['%s over its start' % b for b in BAND] + ['%s a beat, back to the line' % b for b in BAND] + ['%s a beat, near the line' % b for b in BAND] + ['hardness over its start']
FAM = ['time'] * 3 + ['beat'] * 3 + ['light'] * 4 + ['line'] * 8 + ['light']
def columns(v, L, b):
    None
    n = len(v); t = np.arange(n) + 1.; e = np.log(np.maximum(L, 1.) / v); e = e - np.median(e[:, 8:30], 1)[:, None]; l = np.log(np.maximum(L, 1.)); l = l - np.median(l[:, 8:30], 1)[:, None]; s = np.sign(e[:, b])[:, None]; s[s == 0] = 1; c = np.cumsum(v); x = lambda y: np.log(np.maximum(y - y[b], 1.)); return np.vstack([np.log(t), x(t), x(c), np.log(v), np.log(v / v[b]), np.log(v / np.median(v[8:30])), l, -s * e, -np.abs(e), l[3] - l[1]])
def steps(Z, ends):
    None
    R, Y, I = [], [], []
    for i, ((X, b), m) in enumerate(zip(Z, ends)):
        c = np.arange(m - 16, b + 10, -STEP)
        if len(c) >= 2: R.append(X[:, c].T); Y.append(np.arange(len(c)) == 0); I.append(np.full(len(c), i))
    return np.vstack(R), np.concatenate(Y).astype(float), np.concatenate(I)
def worth(a):
    None
    Z, day, seed, true, cols = a; g = np.random.default_rng(seed); m = [X.shape[1] if true else int(g.integers(b + 45, X.shape[1] - 5)) for X, b in Z]; R, y, I = steps(Z, m); G = RATE()[1]; return [G(R, y, I, day, [0] * len(day), list(k), False).mean() for k in cols]
ONE = [(k,) for k in range(len(NAMES))]
def carried(s, g, day_k):
    None
    n, b = s['n'], s['b']; w = lambda y: (lambda l, k: np.r_[y, np.exp(l[-1] + k * np.arange(1, 3 * n))])(np.log(y), float(np.clip(np.polyfit(np.arange(min(200, n - b)), np.log(y[-min(200, n - b):]), 1)[0], 3e-4, .01))); t = np.arange(int(3 * n * day_k)) / day_k; rub = np.exp(g.normal(0, .25)); tl = np.where(t < b, t, b + (t - b) * rub); i = np.arange(4 * n - 1); v = np.interp(t, i, w(s['v'])); L = np.array([np.interp(tl, i, w(x)) for x in s['L']]); return v, L, int(b * day_k)
def planted(a):
    law, seed = a; g = np.random.default_rng(seed); S = dips(); K = {d: np.exp(g.normal(0, .3)) for d in {s['day'] for s in S}}; Z, day = [], []
    for s in S:
        v, L, b = carried(s, g, K[s['day']] * np.exp(g.normal(0, .15))); X = columns(v, L, b); h = X.shape[1]; e = g.normal(0, .05)
        if law.startswith('line'): j = 10 + (3 if 'hard' in law else 0); lift = -X[j]; f = np.flatnonzero((lift <= e) & (np.arange(h) > b + 45)); ok = lift[b] > .1; m = f[0] if len(f) and ok else 0
        elif law == 'beat': f = np.flatnonzero((X[5] >= np.log(.94) + e) & (np.arange(h) > b + 45)); m = f[0] if len(f) else 0
        elif law == 'time': m = int(550 * np.exp(g.normal(0, .1))); m = m if m > b + 45 else 0
        else: m = int(b + 45 + g.exponential(350)); m = m if m < h - 5 else 0
        if m > 60 and m > b + 45: Z.append((X[:, :m + 1], b)); day.append(s['day'])
    w = worth((Z, day, 0, True, ONE)); return law, len(Z), w
if mode == 'plant':
    LAWS = ['line, all light', 'line, hard light', 'beat', 'time', 'random']; J = [(l, 100 * i + s) for i, l in enumerate(LAWS) for s in range(24)]
    with ProcessPoolExecutor(CORES) as p: R = list(p.map(planted, J, chunksize=2))
    floor = float(np.quantile([max(w) for l, n, w in R if l == 'random'], .95)); print('PLANTED SLINGSHOTS on the hole\'s %d real dips, carried on past their ends, 24 sets a law, 5 in 100 of scatter; the reader names the family of the best of %d quantities, or random when the best is worth under %.2f (95 in 100 of the random sets)' % (len(dips()), len(NAMES), floor))
    for l in LAWS:
        r = [(n, w) for k, n, w in R if k == l]; c = ['random' if max(w) <= floor else FAM[int(np.argmax(w))] for n, w in r]; best = [NAMES[int(np.argmax(w))] for n, w in r]; print('   lets go by %-18s %3d dips a set | called line %2d, beat %2d, light %2d, time %2d, random %2d of 24 | worth %+.2f | most often: %s' % (l, np.median([n for n, w in r]), *(c.count(k) for k in ('line', 'beat', 'light', 'time', 'random')), np.median([max(w) for n, w in r]), '; '.join('%s %d' % (k, best.count(k)) for k in sorted(set(best), key=lambda k: -best.count(k))[:3])))
if mode == 'release':
    S = dips(); g = np.random.default_rng(2); looked = 0
    for tag, V in (('ALL', S), ('FIRST 104 POINTINGS', [s for s in S if not s['new']]), ('NEW ONES', [s for s in S if s['new']]), ('ENDING IN A JUMP OF x1.5 OR MORE', [s for s in S if s['jump'] >= 1.5]), ('BOTTOMS UNDER 4', [s for s in S if s['low'] < 4])):
        d = np.array([s['day'] for s in V]); Z = [(columns(s['v'], s['L'], s['b']), s['b']) for s in V]; cols = [5, 6, 7, 8, 9]; print('\n%s: %d dips, %d days\n   AT THE RELEASE (25 to 10 s before the closing jump): value over the line, days above | spread over days | the same at random moments of the same climbs, 400 sets: middle, spread, as tight, as near the line' % (tag, len(V), len(set(d))))
        for nm, f, w in [(NAMES[k], lambda X, m, k=k: np.median(X[k, m - 25:m - 10]), 0) for k in cols] + [('%s a beat, own line' % BAND[j], lambda X, m, j=j: np.median(X[6 + j, m - 25:m - 10] - X[5, m - 25:m - 10]), 0) for j in range(4)]:
            r = votes([f(X, X.shape[1]) for X, b in Z], d); N = np.array([(lambda y: (np.median(y), np.std(y, ddof=1)))(votes([f(X, int(g.integers(min(b + 45, X.shape[1] - 1), X.shape[1] + 1))) for X, b in Z], d)) for _ in range(400)]); looked += 1; print('      %-26s x%.2f, %3.0f%% | x%.2f | x%.2f, x%.2f, %.4f, %.4f' % (nm, np.exp(np.median(r)), 100 * (r > 0).mean(), np.exp(np.std(r, ddof=1)), np.exp(np.median(N[:, 0])), np.exp(np.median(N[:, 1])), np.mean(N[:, 1] <= np.std(r, ddof=1)), np.mean(abs(N[:, 0]) <= abs(np.median(r)))))
        for w, wn in ((1, 'the DAY\'s line'), (2, 'the HOLE\'s line')):
            for j in (0, 3): r = votes([END(tick(s)[j]) - lines(s)[w][j] for s in V], d); r = r[np.isfinite(r)]; looked += 1; print('      %-26s x%.2f, %3.0f%% | x%.2f on %d days' % ('%s a beat, %s' % (BAND[j], wn), np.exp(np.median(r)), 100 * (r > 0).mean(), np.exp(np.std(r, ddof=1)), len(r)))
        for j in (0, 3): a = votes([tick(s)[j, min(max(s['b'], 19), s['n'] - 30)] - own(tick(s))[j] for s in V], d); b = votes([END(tick(s)[j]) - own(tick(s))[j] for s in V], d); r = price(a, b, g); looked += 1; print('      does a bigger lift let go further from the line? %-9s rank %+.2f (%.4f), slope %+.2f (0 = always at the same place, 1 = keeps its lift), left at no lift x%.2f' % (BAND[j], r[0], r[1], *(lambda p: (p[0], np.exp(p[1])))(np.polyfit(a, b, 1))))
        with ProcessPoolExecutor(CORES) as p: w = list(p.map(worth, [(Z, list(d), 0, True, [k]) for k in ONE], chunksize=2)); N = np.array(list(p.map(worth, [(Z, list(d), 50 + s, False, ONE) for s in range(12)])))
        w = np.array(w)[:, 0]; looked += len(NAMES); print('   WHAT CALLS IT: worth on days not fitted, log odds a release over a steady rate | the best of 12 sets of random moments')
        for k in np.argsort(-w): print('      %-34s %+.2f | %+.2f' % (NAMES[k], w[k], N[:, k].max()))
        top = [3, 4, 5, 13, 17, int(np.argmax(w))]; pair = sorted({(i, j) for i in top for j in top if i != j})
        with ProcessPoolExecutor(CORES) as p: q = dict(zip(pair, [x[0] for x in p.map(worth, [(Z, list(d), 0, True, [k]) for k in pair], chunksize=2)]))
        for i in sorted({3, 4, 5}): looked += 2; print('      with %-22s: hard light a beat back to the line adds %+.2f; the beat adds to the line %+.2f' % (NAMES[i], q[i, 13] - w[i], q[13, i] - w[13]))
    print('\nthings looked at: %d' % looked)

if mode == 'throw':
    F = [l.rstrip('\n').split('\t') for l in open(H + '/grs1915_fired.tsv') if l[:1] != '#']; h = F[0]; g = np.random.default_rng(3); K = []; S = [s for s in stretches() if s['deep'] and np.isfinite(s['L']).all() and (s['L'] > 0).all()]
    for r in F[1:]:
        d = dict(zip(h, r)); y = mjy(d)
        if not np.isfinite(y): continue
        t = [s for s in S if s['obs'] == d['pointing'] and abs(s['n'] - float(d['length_s'])) <= 3 and abs(s['low'] / float(d['lowest_pitch']) - 1) < .03]; assert len(t) < 2
        if t: K.append((t[0], max(y, 1.), 'infrared' if d['flareK_mJy'] else 'radio'))
    d = np.array([k[0]['day'] for k in K]); y = np.array([k[1] for k in K]); looked = 0; print('THE THROWS THAT WERE MEASURED and whose dips were seen whole: %d on %d days (%d infrared, dust corrected in the table; %d radio)' % (len(K), len(set(d)), sum(k[2] == 'infrared' for k in K), sum(k[2] == 'radio' for k in K)))
    X = {'the beat\'s sink: 7.3 / lowest - 1': np.array([7.3 / k[0]['low'] - 1 for k in K]), 'the beat\'s sink: own start / lowest': np.array([np.median(k[0]['v'][8:30]) / k[0]['low'] for k in K])}
    for j, nm in enumerate(BAND): E = [tick(k[0])[j] - own(tick(k[0]))[j] for k in K]; X['%s a beat, lift at the bottom' % nm] = np.array([e[min(max(k[0]['b'], 19), k[0]['n'] - 20)] for e, k in zip(E, K)]); X['%s a beat, furthest lift either way' % nm] = np.array([np.abs(e[20:-10]).max() for e in E]); X['%s gone at the bottom (start over bottom)' % nm] = np.array([np.median(k[0]['L'][j][8:30]) / k[0]['L'][j][min(max(k[0]['b'], 19), k[0]['n'] - 20)] for k in K])
    X['seconds in the dip'] = np.array([float(k[0]['n']) for k in K]); ny = np.log(y)
    print('   rank of the throw against each, one vote a day (shuffled days as strong) | inside days with two or more: pairs in the same order, one vote a day | radio days only | infrared pairs only')
    for nm, x in X.items():
        a = price(votes(x, d), votes(ny, d), g); rad = np.array([k[2] == 'radio' for k in K]); r2 = price(votes(x[rad], d[rad]), votes(ny[rad], d[rad]), g); P = {}
        for i in range(len(K)):
            for j in range(i): (P.setdefault((d[i], bool(rad[i])), []).append((x[i] > x[j]) == (y[i] > y[j])) if d[i] == d[j] and rad[i] == rad[j] and x[i] != x[j] and abs(np.log(y[i] / y[j])) > .1 else None)
        q = [np.mean(v) for v in P.values()]; qi = [np.mean(v) for (_, r), v in P.items() if not r]; looked += 4; print('      %-48s %+.2f (%.4f) | %.2f on %d days | %+.2f (%.4f) on %d | %s' % (nm, a[0], a[1], np.mean(q), len(q), r2[0], r2[1], r2[2], '%.2f on %d' % (np.mean(qi), len(qi)) if qi else '-'))
    S2 = dips(); dd = [s['day'] for s in S2]; print('\n   ALL %d DIPS, the closing jump of the light in place of the throw, rank over %d days' % (len(S2), len(set(dd))))
    for nm, f in (('the beat\'s sink: 7.3 / lowest - 1', lambda s: 7.3 / s['low'] - 1), ('hard light a beat, lift at the bottom', lambda s: tick(s)[3, min(max(s['b'], 19), s['n'] - 30)] - own(tick(s))[3]), ('all light a beat, lift at the bottom', lambda s: tick(s)[0, min(max(s['b'], 19), s['n'] - 30)] - own(tick(s))[0])): r = price(votes([f(s) for s in S2], dd), votes([np.log(s['jump']) for s in S2], dd), g); looked += 1; print('      %-48s %+.2f (%.4f)' % (nm, r[0], r[1]))
    print('\nthings looked at: %d' % looked)

def rate(Z, day, true=True, seed=0):
    None
    g = np.random.default_rng(seed); m = [X.shape[1] if true else int(g.integers(b + 45, X.shape[1] - 5)) for X, b in Z]; R, y, I = steps(Z, m); low = np.array([X[3, b] for X, b in Z])[I]; st = np.array([np.median(X[3, 8:30]) for X, b in Z])[I]; return np.column_stack([R[:, 3], low, st]), y, I
def slide(Q, y, I, day, cols, days):
    d = np.asarray(day)[I]; w = np.zeros(len(y)); rel = {u: y[d == u].sum() for u in set(d)}
    for u, k in days.items(): w[d == u] = k / rel[u]
    X = np.column_stack([np.ones(len(y)), Q[:, cols] - Q[:, cols].mean(0)]); B = np.zeros(X.shape[1]); B[0] = np.log((w * y).sum() / w.sum())
    for _ in range(60):
        r = w * np.exp(np.minimum(X @ B, 30)); G = X.T @ (w * y - r) - 1e-3 * B; J = (X * r[:, None]).T @ X + 1e-3 * np.eye(len(B)); s = np.linalg.solve(J, G); B = B + s * min(1, 1 / max(abs(s).max(), 1e-9))
        if abs(s).max() < 1e-7: break
    return -B[2:] / B[1]
def plane(V, dd, j, day_line=False):
    None
    st, bo, re = (votes(x, dd) for x in zip(*[(lambda e, r: (lines(s)[1][j] if day_line else np.median(e[8:30]), np.median(e[max(s['b'] - 20, 0):s['b'] + 21]), np.median(e[r - 25:r - 10])))(tick(s)[j], s['n']) for s in V])); o = np.isfinite(st); X = np.column_stack([np.ones(o.sum()), st[o], bo[o]]); re = re[o]; return np.linalg.lstsq(X, re, rcond=None)[0][1:], X, re
def lineplant(a):
    seed, blur = a; g = np.random.default_rng(seed); V, dd = [], []
    for s in dips():
        v, L, b = carried(s, g, np.exp(g.normal(0, .15))); e = np.log(np.maximum(L[3], 1) / v); e = e - np.median(e[8:30]); f = np.flatnonzero((e <= g.normal(0, .05) + blur * g.normal()) & (np.arange(len(e)) > b + 45))
        if len(f) and e[b] > .1 and f[0] > 60: V.append(dict(v=v[:f[0] + 1], L=L[:, :f[0] + 1], b=b, n=f[0] + 1)); dd.append(s['day'])
    return plane(V, dd, 3)[0]
if mode == 'rule':
    S = dips(); g = np.random.default_rng(4)
    for tag, V in (('ALL', S), ('FIRST 104 POINTINGS', [s for s in S if not s['new']]), ('NEW ONES', [s for s in S if s['new']]), ('ENDING IN A JUMP OF x1.5 OR MORE', [s for s in S if s['jump'] >= 1.5]), ('BOTTOMS UNDER 4', [s for s in S if s['low'] < 4])):
        d = [s['day'] for s in V]; U = sorted(set(d)); Z = [(columns(s['v'], s['L'], s['b']), s['b']) for s in V]; Q, y, I = rate(Z, d); G = RATE()[1]; one = {u: 1 for u in U}; W = {nm: G(X, y, I, d, [0] * len(d), list(range(X.shape[1])), False) for nm, X in (('one height', Q[:, [0]]), ('so many times the bottom', Q[:, [0]] - Q[:, [1]]), ('back to its own start', Q[:, [0]] - Q[:, [2]]), ('height and bottom, free', Q[:, :2]), ('height and start, free', Q[:, [0, 2]]), ('all three, free', Q))}
        print('\n%s: %d dips, %d days. Worth on days not fitted: ' % (tag, len(V), len(U)) + ' | '.join('%s %+.2f' % (k, v.mean()) for k, v in W.items())); boot = [{u: int((r == u).sum()) for u in set(r)} for r in (g.choice(U, len(U)) for _ in range(300))]
        for nm, c in (('bottom', [0, 1]), ('start', [0, 2]), ('bottom, start', [0, 1, 2])): a = slide(Q, y, I, d, c, one); B = np.array([slide(Q, y, I, d, c, b) for b in boot]); print('   the release height goes as the %-14s to the %s (days redrawn, interval not proven)' % (nm, ', '.join('%+.2f [%+.2f, %+.2f]' % (a[i], *np.quantile(B[:, i], [.025, .975])) for i in range(len(a)))))
        for j in range(4):
            p, X, re = plane(V, d, j); B = np.array([np.linalg.lstsq(X[i], re[i], rcond=None)[0][1:] for i in (g.integers(0, len(re), len(re)) for _ in range(3000))]); print('   light per beat at the release, %-9s: its start to the %+.2f [%+.2f, %+.2f], its bottom to the %+.2f [%+.2f, %+.2f]' % (BAND[j], p[0], *np.quantile(B[:, 0], [.025, .975]), p[1], *np.quantile(B[:, 1], [.025, .975])))
    print('\nTHE DAY\'S LINE in place of the dip\'s own start, all dips on days with quiet stretches')
    for j in range(4): p, X, re = plane(S, [s['day'] for s in S], j, True); B = np.array([np.linalg.lstsq(X[i], re[i], rcond=None)[0][1:] for i in (g.integers(0, len(re), len(re)) for _ in range(3000))]); print('   light per beat at the release, %-9s: the day\'s line to the %+.2f [%+.2f, %+.2f], its bottom to the %+.2f [%+.2f, %+.2f], %d days' % (BAND[j], p[0], *np.quantile(B[:, 0], [.025, .975]), p[1], *np.quantile(B[:, 1], [.025, .975]), len(re)))
    for blur in (0., .15, .3):
        with ProcessPoolExecutor(CORES) as p: R = np.array(list(p.map(lineplant, [(40 + i, blur) for i in range(24)])))
        print('PLANTED: the same dips let go on their own hard-light line, our reading of that line off by %2.0f%% (24 sets): start to the %+.2f (%.2f to %.2f), bottom to the %+.2f (%.2f to %.2f)' % (100 * blur, np.median(R[:, 0]), *np.quantile(R[:, 0], [.05, .95]), np.median(R[:, 1]), *np.quantile(R[:, 1], [.05, .95])))
    print('\nthings looked at: %d' % (5 * (6 + 4 + 8) + 8))
if mode == 'power':
    S = [s for s in dips() if s['b'] >= 60]; g = np.random.default_rng(6); looked = 0
    for tag, V in (('ALL', S), ('FIRST 104 POINTINGS', [s for s in S if not s['new']]), ('NEW ONES', [s for s in S if s['new']]), ('BOTTOMS UNDER 4', [s for s in S if s['low'] < 4]), ('BOTTOMS OF 4 OR MORE', [s for s in S if s['low'] >= 4])):
        d = [s['day'] for s in V]; print('\n%s: %d dips, %d days. The beat as the light to the power p (1 = each beat gives off the same light); middle day (half the days), rank of the two inside a dip; three fits: beat on light, light on beat turned over, the line between' % (tag, len(V), len(set(d))))
        for way, cut in (('sinking', lambda s: slice(8, s['b'] + 1)), ('climbing', lambda s: slice(s['b'], s['n'] - 12))):
            for j in range(4):
                P = []
                for s in V: a, b = np.log(s['L'][j][cut(s)]), np.log(s['v'][cut(s)]); C = np.cov(a, b); P.append((C[0, 1] / C[0, 0], C[1, 1] / C[0, 1], np.sign(C[0, 1]) * np.sqrt(C[1, 1] / C[0, 0]), rk(a, b)))
                P = np.array(P); v = np.array([votes(P[:, i], d) for i in range(4)]); v = v[:, np.isfinite(v).all(0)]; looked += 1; print('   %-9s %-10s beat on light %+.2f (%+.2f to %+.2f) | turned over %+.2f | between %+.2f (%+.2f to %+.2f) | rank %+.2f | %d days' % (way, BAND[j], np.median(v[0]), *np.quantile(v[0], [.25, .75]), np.median(v[1]), np.median(v[2]), *np.quantile(v[2], [.25, .75]), np.median(v[3]), v.shape[1]))
    print('\nthings looked at: %d' % looked)

if mode == 'tick':
    g = np.random.default_rng(8); Q = [s for s in stretches() if not s['deep'] and np.isfinite(s['L']).all() and (s['L'] > 0).all()]; looked = 0; print('ONE TICK AT BALANCE: %d quiet stretches on %d days, the beat never under 5.5 a second. X-ray counts a beat, one detector; one vote a day' % (len(Q), len({s['day'] for s in Q})))
    span = ('before 21 Mar 1996', '21 Mar to 15 Apr 1996', '15 Apr 1996 to 22 Mar 1999', '22 Mar 1999 to 13 May 2000', 'after 13 May 2000')
    for e in range(5):
        V = [s for s in Q if s['ep'] == e]; d = [s['day'] for s in V]
        if len(set(d)) < 5: continue
        T = np.array([votes([np.median(np.exp(tick(s)[j])) for s in V], d) for j in range(4)]); v = votes([np.median(s['v']) for s in V], d); L = votes([np.median(s['L'][0]) for s in V], d); fit = lambda a, b: np.polyfit(np.log(b), np.log(a), 1)[0]; looked += 6
        print('   %-28s %3d days | %s | the beat %.1f a second, x%.2f; the light %.0f a second, x%.2f | a tick\'s light goes as the light to the %+.2f, as the beat to the %+.2f; the beat goes as the light to the %+.2f' % (span[e], len(set(d)), ' | '.join('%s %.0f, x%.2f' % (BAND[j], np.median(T[j]), sx(T[j])) for j in range(4)), np.median(v), sx(v), np.median(L), sx(L), fit(T[0], L), fit(T[0], v), fit(v, L)))
    S = dips(); print('\nTHE SAME IN THE DEEP DIPS, all settings together, as a share of the quiet tick of the same setting: ' + ' | '.join('%s: start x%.2f, bottom x%.2f, release x%.2f' % (BAND[j], *(np.exp(np.median(votes([f(s)[j] - lines(s)[2][j] for s in S], [s['day'] for s in S]))) for f in (lambda s: own(tick(s)), lambda s: tick(s)[:, min(max(s['b'], 19), s['n'] - 30)], lambda s: END(tick(s))))) for j in range(4))); looked += 12
    print('\nthings looked at: %d' % looked)
