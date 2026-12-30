# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

None
import functools, os, sys, warnings; warnings.filterwarnings('ignore')
os.environ.setdefault('OMP_NUM_THREADS', '1')
import multiprocessing as mp
from concurrent.futures import ProcessPoolExecutor
import datetime as dt
import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); mode = sys.argv[1] if __name__ == '__main__' and len(sys.argv) > 1 else ''; CORES = int(sys.argv[2]) if __name__ == '__main__' and len(sys.argv) > 2 else 4
def lib(f): a = sys.argv; sys.argv = ['x', 'none', '']; N = {'__file__': H + '/' + f, '__name__': 'x'}; exec(compile(open(H + '/' + f).read(), f, 'exec'), N); sys.argv = a; return N
@functools.lru_cache(None)
def CD(): return lib('grs1915_countdown.py')
@functools.lru_cache(None)
def SP(): return lib('grs1915_split.py')
def many(f, J):
    if CORES == 1: return [f(j) for j in J]
    with ProcessPoolExecutor(CORES, mp_context=mp.get_context('fork')) as p: return list(p.map(f, J, chunksize=2))
FALL, SLOW, LAYER, LO, HI = 5., 3.5, 51676, -60, 120
BEFORE = ('the stretch\'s own middle', 'its 15 s of lowest beat', 'its last 12 to 2 s'); AFTER = {'20 to 60 s': (20, 60), '6 to 20 s': (6, 20), '60 to 120 s': (60, 120)}; MIRROR = ('60 to 10 s before its start', 'its first half', 'its second half'); LINE, HUSH, GREY = .684, 45, 16.
date = lambda d: (dt.date(1858, 11, 17) + dt.timedelta(int(d))).strftime('%d %b %Y')
def moods(d, gap=30): u = np.unique(d); return dict(zip(u, np.r_[0, np.cumsum(np.diff(u) > gap)]))
def votes(d): _, i, c = np.unique(d, return_inverse=True, return_counts=True); return 1 / c[i]
def daily(v, d): g = np.isfinite(v); v, d = v[g], d[g]; return np.array([np.median(v[d == u]) for u in np.unique(d)])
def mid(v, d): x = daily(np.asarray(v, float), d); return tuple(np.quantile(x, (.5, .25, .75))) if len(x) else (np.nan,) * 3
def share(f, d): return 100 * float(np.mean([f[d == u].mean() for u in np.unique(d)])) if len(d) else np.nan
@functools.lru_cache(None)
def data():
    None
    T, N = CD()['rows'](); T = dict(T); n = T['n'].astype(int); EV = CD()['RE']()['EV'](); A = EV['LI']()['whole']()[1]; M = SP()['maps'](); K = SP()['KEV'] * 1e11; J = len(n); E = {b: np.full((J, 3), np.nan) for b in BEFORE + tuple(AFTER) + MIRROR}; back, hush, hushed = (np.full(J, np.nan) for _ in range(3)); left = np.zeros(J); key = []; st = T['stand'].astype(bool); nu = np.asarray(A['nu'], float); j = -1
    med = lambda Y, a, b, L: np.median(Y[:, max(a, 0):min(b, L)], 1) if min(b, L) - max(a, 0) >= 8 else np.full(3, np.nan)
    for q in EV['every']():
        k = slice(q['at'], q['at'] + q['b'] - q['a']); m = M[int(np.searchsorted(SP()['GAIN'], q['tt']))]; Y = (m[:, :1] + m[:, 1:] @ np.array([np.asarray(A[c][k], float) for c in ('b0', 'b1', 'b2')])) * K; L = Y.shape[1]; j0 = j + 1; W = [(max(int(s['t0'] - q['a']), 0), int(s['t0'] - q['a']) + n[j0 + i]) for i, s in enumerate(q['stretch'])]
        for s in q['stretch']:
            j += 1; e = int(s['t0'] - q['a']) + n[j]; a = max(e - n[j], 0); t = N[j]; w = np.convolve(t, np.ones(15) / 15, 'valid') if len(t) >= 15 else np.array([np.nan]); b = a + max((e - a) - len(t), 0) + (int(np.nanargmin(w)) if np.isfinite(w).any() else 0)
            E[BEFORE[0]][j] = med(Y, a, e, L); E[BEFORE[1]][j] = med(Y, b, b + 15, L); E[BEFORE[2]][j] = med(Y, e - 12, e - 2, L)
            for nm, (x, z) in AFTER.items(): E[nm][j] = med(Y, e + x, e + z, L)
            if T['start'][j] == 1: E[MIRROR[0]][j] = med(Y, a - 60, a - 10, L)
            E[MIRROR[1]][j], E[MIRROR[2]][j] = med(Y, a, (a + e) // 2, L), med(Y, (a + e) // 2, e, L); i = j - j0
            if a >= HUSH + 60: hush[j] = i > 0 and a - W[i - 1][1] <= HUSH and not st[j - 1]
            if L - e >= HUSH + 60: hushed[j] = i + 1 < len(W) and W[i + 1][0] - e <= HUSH and not st[j + 1]
            v = nu[q['at'] + e + 10:q['at'] + min(e + 60, L)]; v = v[np.isfinite(v)]; back[j] = np.median(v) if len(v) >= 20 else np.nan; left[j] = L - e; key.append((q['obs'], int(round(q['a'] + e))))
    h = {k: 100 * v[:, 2] / v.sum(1) for k, v in E.items()}; T.update(E=E, h=h, back=back, left=left, hush=hush, hushed=hushed, key=key, x=T['low'] / T['R'], own=T['low'] / T['sta'], slow=T['R'] < SLOW)
    T['fall'] = change(T, BEFORE[0], '20 to 60 s'); T['seen'] = (T['end'] == 1) & T['stand'].astype(bool) & np.isfinite(T['x']) & np.isfinite(T['fall']); return T
def change(T, b, a):
    None
    y = T['h'][a] - T['h'][b]; return np.where(np.isfinite(y), y, T['h']['6 to 20 s'] - T['h'][b])
def one_step(x, f, w):
    None
    o = np.argsort(x, kind='stable'); x, f, w = x[o], f[o] * 1., w[o]; W, Y = np.cumsum(w), np.cumsum(w * f); k = np.flatnonzero(x[1:] > x[:-1]); W1, Y1, W2, Y2 = W[k], Y[k], W[-1] - W[k], Y[-1] - Y[k]
    def l(y, v): p = np.clip(y / v, 1e-3, 1 - 1e-3); return -2 * (y * np.log(p) + (v - y) * np.log(1 - p))
    s = l(Y1, W1) + l(Y2, W2); j = int(s.argmin()); a, b = Y1[j] / W1[j], Y2[j] / W2[j]; bad = (W1[j] - Y1[j] + Y2[j]) if a > b else (Y1[j] + W2[j] - Y2[j]); return float(s[j]), float(x[k[j]] + x[k[j] + 1]) / 2, a, b, float(bad / W[-1])
KNEE, WIDE = np.arange(.45, .951, .01), (.02, .03, .05, .07, .1, .15)
def columns(x, kind, k, s=0):
    o = np.ones(len(x)); u = np.maximum(k - x, 0)
    return np.column_stack({'straight line': (o, x), 'slope from a knee': (o, u), 'step': (o, x < k), 'step, then a slope': (o, x < k, u), 'soft step': (o, 1 / (1 + np.exp(np.clip((x - k) / s, -50, 50))))}[kind])
FORMS = {'straight line': [(0, 0)], 'slope from a knee': [(k, 0) for k in KNEE], 'soft step': [(k, s) for s in WIDE for k in KNEE], 'step': [(k, 0) for k in KNEE], 'step, then a slope': [(k, 0) for k in KNEE]}
def fits(x, y, w, fold=None):
    None
    O = {}; V = np.average((y - np.average(y, weights=w)) ** 2, weights=w); r = np.sqrt(w); N = int(fold.max()) + 1 if fold is not None else 0
    for f, G in FORMS.items():
        B = []; C = []
        for g in G:
            X = columns(x, f, *g); XX, Xy = (X * w[:, None]), None; A = X.T @ XX + 1e-9 * np.eye(X.shape[1]); c = np.linalg.solve(A, XX.T @ y); B.append((np.average((y - X @ c) ** 2, weights=w), g, c))
            if N: C.append([(lambda m, t: (np.average((y[m] - X[m] @ np.linalg.solve(X[m].T @ XX[m] + 1e-9 * np.eye(X.shape[1]), XX[m].T @ y[m])) ** 2, weights=w[m]), ((y[t] - X[t] @ np.linalg.solve(X[m].T @ XX[m] + 1e-9 * np.eye(X.shape[1]), XX[m].T @ y[m])) ** 2 * w[t]).sum()))(fold != i, fold == i) for i in range(N)])
        j = min(range(len(G)), key=lambda i: B[i][0]); C = np.array(C); O[f] = (B[j][0] / V, B[j][1], B[j][2], (sum(C[C[:, i, 0].argmin(), i, 1] for i in range(N)) / w.sum() / V) if N else np.nan)
    return O
def folds(d, n=8): m = moods(d); size = {}; [size.__setitem__(v, size.get(v, 0) + 1) for v in m.values()]; load = np.zeros(n); at = {}; [(at.__setitem__(k, int(load.argmin())), load.__setitem__(int(load.argmin()), load.min() + size[k])) for k in sorted(size, key=lambda k: (-size[k], k))]; return np.array([at[m[u]] for u in d])
def redraw(d, f, n=400, seed=0):
    None
    m = moods(d); U = sorted(set(m.values())); g = np.random.default_rng(seed); I = {k: np.flatnonzero(np.array([m[u] == k for u in d])) for k in U}; O = []
    for _ in range(n): p = g.integers(0, len(U), len(U)); i = np.concatenate([I[U[k]] for k in p]); dd = np.concatenate([d[I[U[k]]] + 1e6 * j for j, k in enumerate(p)]); O.append(f(i, dd))
    return np.array(O)
STEPS = (1.7, 1, .95, .9, .86, .82, .79, .76, .74, .72, .70, .68, .66, .64, .62, .6, .57, .54, .5, .45, .4, .35, .2)
if mode == 'line':
    T = data(); s = T['seen']; d, y, turn = T['day'], T['fall'], T['fall'] < -FALL; looked = 0; ledger = lib('nodrop.py')['ledger']; say = lambda i: 'lowest %.2f, stood %.2f, hard share %.1f > %.1f' % (T['low'][i], T['share'][i], T['h'][BEFORE[0]][i], T['h']['20 to 60 s'][i])
    why = np.where(T['end'] != 1, 'its end not seen', np.where(~T['stand'].astype(bool), 'no beat stands in it', np.where(~np.isfinite(T['R']), 'no release beat that day', np.where(~s, 'the view ends under 14 s after it', '')))); ledger('stretches', [T['name'][i] + ' %d' % i for i in range(len(d))], [T['name'][i] + ' %d' % i for i in np.flatnonzero(s)], {w: {T['name'][i] + ' %d' % i: say(i) for i in np.flatnonzero(why == w)} for w in sorted(set(why) - {''})}, show=False)
    for nm, x in (('ITS OWN START BEAT', T['own']), ('THE DAY\'S RELEASE BEAT', T['x'])):
        k0 = s & np.isfinite(x); print('\nTHE TURN BY HOW LOW THE BEAT SANK OVER %s: %d ends, %d days; one vote a day, middle (half the days)\n     lowest over it   ends days | hard share, points: after less before | before > after | turn, in 100 | light after over before: soft, middle, hard, all' % (nm, k0.sum(), len(np.unique(d[k0]))))
        for hi, lo in zip(STEPS, STEPS[1:]):
            k = k0 & (x <= hi) & (x > lo); looked += 6
            if k.sum() < 2: continue
            r = T['E']['20 to 60 s'] / T['E'][BEFORE[0]]; a = T['E']['20 to 60 s'].sum(1) / T['E'][BEFORE[0]].sum(1); b = mid(T['h'][BEFORE[0]][k], d[k])[0]; v = mid(y[k], d[k]); print('     %.2f to %.2f    %5d %4d | %+6.1f (%+.1f to %+.1f) | %4.1f > %4.1f | %3.0f | x%.2f, x%.2f, x%.2f, x%.2f' % (lo, hi, k.sum(), len(np.unique(d[k])), *v, b, b + v[0], share(turn[k], d[k]), *[mid(r[k, c], d[k])[0] for c in range(3)], mid(a[k], d[k])[0]))
    print('\nWHERE ONE STEP SITS, by what is taken as before and after (turn = falls %d points or more; under it | over it, in 100): over its own start beat; over the day\'s release beat' % FALL)
    for b in BEFORE:
        for a in AFTER:
            z = change(T, b, a); o = []
            for x in (T['own'], T['x']): k = s & np.isfinite(x) & np.isfinite(z); st = one_step(x[k], z[k] < -FALL, votes(d[k])); o.append('x%.3f (%2.0f | %2.0f)' % (st[1], 100 * st[2], 100 * st[3])); looked += 1
            print('     %-26s %-12s %s' % (b, a, '; '.join(o)))
    for th in (3, 8, 12): print('     falls %2d or more, the first choice, own start; release: ' % th + '; '.join('x%.3f (%2.0f | %2.0f)' % (st[1], 100 * st[2], 100 * st[3]) for x in (T['own'], T['x']) for k in [s & np.isfinite(x)] for st in [one_step(x[k], y[k] < -th, votes(d[k]))])); looked += 2
    for nm, x in (('its own start beat', T['own']), ('the day\'s release beat', T['x'])): k = np.flatnonzero(s & np.isfinite(x)); B = redraw(d[k], lambda i, dd: one_step(x[k][i], turn[k][i], votes(dd))[1]); print('     over %s, moods redrawn 400 times: half between x%.3f and x%.3f, 95 of 100 between x%.3f and x%.3f (not proven)' % (nm, *np.quantile(B, (.25, .75, .025, .975))))
    for nm, k in (('before 12 May 2000', s & (d < LAYER)), ('after it', s & (d >= LAYER))): st = one_step(T['x'][k], turn[k], votes(d[k])); print('     %-20s x%.3f of the release beat (%2.0f | %2.0f), %d ends, %d days' % (nm, st[1], 100 * st[2], 100 * st[3], k.sum(), len(np.unique(d[k])))); looked += 1
    print('\nTHE ROWS KEPT APART, READ: how many turn, in 100 (one vote a day), and their hard share before > after')
    for w in sorted(set(why) - {''}):
        k = (why == w) & np.isfinite(y); looked += 2
        print('     %-34s %4d rows, %4d with light to read after' % (w, (why == w).sum(), k.sum()) + (', %d days: %3.0f turn, %4.1f > %4.1f' % (len(np.unique(d[k])), share(turn[k], d[k]), *[mid(v[k], d[k])[0] for v in (T['h'][BEFORE[0]], T['h'][BEFORE[0]] + y)]) if k.sum() else ''))
    k = (T['end'] == 1) & np.isfinite(T['x']) & np.isfinite(y); st = one_step(T['x'][k], turn[k], votes(d[k])); print('     put in with the rest, their weak beats taken as read (%d ends, %d days): x%.3f of the release beat (%2.0f | %2.0f)' % (k.sum(), len(np.unique(d[k])), st[1], 100 * st[2], 100 * st[3])); looked += 1
    with open(H + '/grs1915_flip.tsv', 'w') as f:
        f.write('\t'.join(('end', 'day', 'date', 'seconds', 'lowest_beat', 'over_own_start', 'over_day_release', 'hard_share_own_middle', 'hard_share_lowest_beat', 'hard_share_last_12_to_2_s', 'hard_share_6_to_20_s', 'hard_share_20_to_60_s', 'hard_share_60_to_120_s', 'light_own_middle', 'light_20_to_60_s', 'beat_10_to_60_s_after', 'read')) + '\n')
        for i in range(len(d)): f.write('\t'.join(['%s@%d' % T['key'][i], '%.0f' % d[i], date(d[i]), '%d' % T['n'][i]] + ['' if not np.isfinite(v) else '%.3f' % v for v in (T['low'][i], T['own'][i], T['x'][i], *[T['h'][b][i] for b in BEFORE], *[T['h'][a][i] for a in ('6 to 20 s', '20 to 60 s', '60 to 120 s')], T['E'][BEFORE[0]][i].sum(), T['E']['20 to 60 s'][i].sum(), T['back'][i])] + ['yes' if s[i] else why[i]]) + '\n')
    print('\nthings looked at: %d' % looked)
def world_shape(a):
    None
    kind, seed = a; x, y, w, fo, F = SHAPE; g = np.random.default_rng([seed, sorted(MAKERS).index(kind)]); f, p, c = MAKERS[kind]; z = columns(x, f, *p) @ c; b = F['step, then a slope']; e = y - columns(x, 'step, then a slope', *b[1]) @ b[2]; k = x < b[1][0]
    for side in (k, ~k): i = np.flatnonzero(side); z[i] += e[g.permutation(i)]
    O = fits(x, z, w); return kind, np.log(O['slope from a knee'][0] / O['step'][0]), np.log(O['straight line'][0] / O['step'][0]), O['soft step'][1][1], O['step'][1][0]
if mode == 'shape':
    T = data(); s = T['seen']; d = T['day']; looked = 0
    for nm, x in (('ITS OWN START BEAT', T['own']), ('THE DAY\'S RELEASE BEAT', T['x'])):
        k = s & np.isfinite(x); X, Y, w, fo = x[k], np.clip(T['fall'][k], -30, 15), votes(d[k]), folds(d[k]); F = fits(X, Y, w, fo); SHAPE = (X, Y, w, fo, F); looked += len(F); print('\nTHE CHANGE OF THE HARD SHARE AGAINST THE LOWEST BEAT OVER %s, %d ends, %d days: scatter left by each form, fitted | on days not used' % (nm, k.sum(), len(np.unique(d[k]))))
        for f, (l, p, c, o) in F.items(): print('     %-20s %.3f | %.3f   %s' % (f, l, o, '' if f == 'straight line' else 'at x%.2f' % p[0] + (', %.2f wide' % p[1] if p[1] else '') + ('; it falls %.1f points' % -c[1] if f in ('step', 'soft step') else '; %.1f points at once, then %.1f for each .1' % (-c[1], -c[2] / 10) if f == 'step, then a slope' else '; %.1f points for each .1' % (-c[1] / 10))))
        q = F['step, then a slope']; soft = lambda s: min((fits_at(X, Y, w, 'soft step', (kn, s)) for kn in KNEE), key=lambda v: v[0])
        def fits_at(x, y, w, f, g): A = columns(x, f, *g); c = np.linalg.solve((A * w[:, None]).T @ A + 1e-9 * np.eye(A.shape[1]), (A * w[:, None]).T @ y); return np.average((y - A @ c) ** 2, weights=w), g, c
        MAKERS = {'a step': ('step', F['step'][1], F['step'][2]), 'a step, then a slope': ('step, then a slope', q[1], q[2]), 'a soft step .05 wide': ('soft step', *soft(.05)[1:]), 'a soft step .10 wide': ('soft step', *soft(.1)[1:]), 'a slope from a knee': ('slope from a knee', F['slope from a knee'][1], F['slope from a knee'][2]), 'a straight line': ('straight line', F['straight line'][1], F['straight line'][2])}
        h = np.log(F['slope from a knee'][0] / F['step'][0]), np.log(F['straight line'][0] / F['step'][0]); O = many(world_shape, [(m, j) for m in MAKERS for j in range(60)]); looked += 2; print('     the hole: a slope leaves more than a step by %+.3f in the log, a straight line by %+.3f; the soft step comes out %.2f wide. 60 made-up holes of each kind:' % (*h, F['soft step'][1][1]))
        for m in MAKERS: v = np.array([o[1:] for o in O if o[0] == m]); print('        %-22s slope over step %+.3f (highest %+.3f), %2d reach the hole\'s; line over step %+.3f, %2d reach; soft step .02 or .03 wide in %2d; the step comes out at x%.2f (%.2f to %.2f)' % (m, np.median(v[:, 0]), v[:, 0].max(), (v[:, 0] >= h[0]).sum(), np.median(v[:, 1]), (v[:, 1] >= h[1]).sum(), (v[:, 2] <= .03).sum(), np.median(v[:, 3]), *np.quantile(v[:, 3], (.025, .975))))
    print('\nthings looked at: %d' % looked)
def table(T, k):
    return {'lowest beat over the day\'s release beat': T['x'][k], 'lowest beat over its own start beat': T['own'][k], 'the lowest beat itself': T['low'][k], 'beats under the day\'s release beat': (T['low'] - T['R'])[k], 'its own start beat': T['sta'][k], 'the day\'s release beat': T['R'][k], 'seconds it lasted': -T['n'][k], 'its light': T['E'][BEFORE[0]][k].sum(1), 'its hard share': -T['h'][BEFORE[0]][k], 'hard share at its lowest beat': -T['h'][BEFORE[1]][k], 'hard share at its end': -T['h'][BEFORE[2]][k]}
def world_ruler(a):
    None
    r, seed = a; g = np.random.default_rng([seed, r]); names, X, w, slow, S = RULE; st = S[names[r]]; f = g.random(len(w)) < np.where(X[names[r]] < st[1], st[2], st[3]); L = lambda k: [one_step(X[n][k], f[k], w[k] if k.all() else votes(DAYS[k]))[0] for n in names[:3]]; a, b = L(np.ones(len(w), bool)), L(~slow); return r, a[2] - a[0], a[1] - a[0], b[2] - b[0], b[1] - b[0]
if mode == 'rulers':
    T = data(); s = T['seen'] & np.isfinite(T['own']) & np.isfinite(T['h'][BEFORE[2]]); d = T['day']; turn = T['fall'] < -FALL; looked = 0
    for nm, k in (('EVERY ROW', s), ('THE SLOW DAYS OUT (they let go under 3.5 beats a second)', s & ~T['slow']), ('100 s OR LONGER', s & (T['n'] >= 100)), ('UNDER 100 s', s & (T['n'] < 100))):
        w, f = votes(d[k]), turn[k]; p = np.average(f, weights=w); X = table(T, k); print('\n%s: %d ends, %d days. One step in each: 2 ln L left (nothing: %.1f), where, turns under it | over it, in 100 of the votes put wrong' % (nm, k.sum(), len(np.unique(d[k])), -2 * (w * (f * np.log(p) + (1 - f) * np.log(1 - p))).sum()))
        for n, v in X.items(): st = one_step(v, f, w); looked += 1; print('     %-42s %6.1f at %7.3f (%3.0f | %3.0f) %5.1f' % (n, st[0], abs(st[1]), 100 * st[2], 100 * st[3], 100 * st[4]))
        print('     the line as a power of the day\'s release beat (0 a fixed beat, 1 a share of it): ' + ', '.join('%.2f %.1f' % (p, one_step(T['low'][k] / T['R'][k] ** p, f, w)[0]) for p in (0, .25, .5, .75, 1, 1.25))); looked += 6
    k = s & T['slow']; print('\nthe slow days on their own: %d ends on %d days, lowest beat %.2f to %.2f a second, x%.2f to x%.2f of the day\'s release; %d turn' % (k.sum(), len(np.unique(d[k])), T['low'][k].min(), T['low'][k].max(), T['x'][k].min(), T['x'][k].max(), turn[k].sum()))
    k = T['seen'] & T['slow']; print('   with the ones whose start was not seen: %d ends on %d days, %d turn' % (k.sum(), len(np.unique(d[k])), turn[k].sum()))
    k = s; w = votes(d[k]); X = table(T, k); names = list(X); DAYS = d[k]; RULE = (names, X, w, T['slow'][k], {n: one_step(X[n], turn[k], w) for n in names[:3]}); L = lambda m: [one_step(X[n][m], turn[k][m], w if m.all() else votes(DAYS[m]))[0] for n in names[:3]]; a, b = L(np.ones(k.sum(), bool)), L(~T['slow'][k]); print('\nMADE-UP HOLES, 100 of each, whose light turns by one ruler\'s line: how much more a fixed beat leaves than the share of the release beat, every row | slow days out; and how much more the share of the own start leaves')
    print('     the hole: %+.1f | %+.1f; %+.1f | %+.1f' % (a[2] - a[0], b[2] - b[0], a[1] - a[0], b[1] - b[0])); O = many(world_ruler, [(r, j) for r in range(3) for j in range(100)])
    for r in range(3): v = np.array([o[1:] for o in O if o[0] == r]); print('     line on %-42s ' % names[r] + '; '.join('%+.1f (%+.1f to %+.1f) | %+.1f (%+.1f to %+.1f)' % (np.median(v[:, i]), *np.quantile(v[:, i], (.025, .975)), np.median(v[:, i + 2]), *np.quantile(v[:, i + 2], (.025, .975))) for i in (0, 1)))
    print('\nthings looked at: %d' % looked)
def cell(k, v, d): return '%3.0f in 100 (%d of %d, %d days)' % (share(v[k], d[k]), v[k].sum(), k.sum(), len(np.unique(d[k]))) if k.any() else 'none'
def four(f, a, b, w):
    None
    def l(c): return -2 * sum((lambda y, v: (lambda p: y * np.log(p) + (v - y) * np.log(1 - p))(np.clip(y / v, 1e-3, 1 - 1e-3)))((w[c == u] * f[c == u]).sum(), w[c == u].sum()) for u in np.unique(c))
    return l(np.zeros(len(f), int)), l(a.astype(int)), l(b.astype(int)), l(a.astype(int) + 2 * b)
def world_back(a):
    None
    kind, seed = a; x, z, w, f, s, b = MIR; g = np.random.default_rng([seed, kind]); v, E = ((x, STEPS[::-1]), (z, (-20, 8, 10, 12, 13, 14, 15, 16, 17, 18, 19, 20, 22, 24, 28, 60)))[kind]; c = np.digitize(v, E); p = np.zeros(len(f)); [p.__setitem__(c == u, np.average(f[c == u], weights=w[c == u])) for u in np.unique(c)]; o = four(g.random(len(f)) < p, s, b, w); return kind, o[2] - o[3], o[1] - o[3]
if mode == 'back':
    T = data(); d, x, own, h = T['day'], T['x'], T['own'], T['h']; b4, one, two = (h[m] for m in MIRROR); af = np.where(np.isfinite(h['20 to 60 s']), h['20 to 60 s'], h['6 to 20 s']); s = T['seen'] & np.isfinite(b4) & np.isfinite(af); out, way = af - two < -FALL, one - b4 > FALL; soft, was, sil = af < GREY, b4 < GREY, s & np.isfinite(T['hush']) & np.isfinite(T['hushed']); looked = 0
    print('THE MIRROR, no second shared between the way in (first half less 60 to 10 s before) and the way out (after less second half): %d ends on %d days; one vote a day\n   lowest beat over the day\'s release | ends days | hard share before > first half > second half > after | came in harder by 5 or more, went out softer by 5 or more, in 100 | silent just before, just after, in 100 | silent after, of those with the beat on before' % (s.sum(), len(np.unique(d[s]))))
    for hi, lo in zip(STEPS, STEPS[1:]):
        k = s & (x <= hi) & (x > lo); q = sil & k; u = q & (T['hush'] == 0)
        if k.sum() > 2: looked += 9; print('     %.2f to %.2f  %5d %4d | %4.1f > %4.1f > %4.1f > %4.1f | %3.0f, %3.0f | %3.0f, %3.0f | %s' % (lo, hi, k.sum(), len(np.unique(d[k])), *[mid(v[k], d[k])[0] for v in (b4, one, two, af)], share(way[k], d[k]), share(out[k], d[k]), share(T['hush'][q] == 1, d[q]), share(T['hushed'][q] == 1, d[q]), cell(u, T['hushed'] == 1, d)))
    for nm, sunk in (('past x%.3f of the day\'s release beat' % LINE, x < LINE), ('past x0.70 of its own start beat', own < .7)):
        print('\nTWO BY TWO, sunk = %s; soft before = hard share under %d in 100, 60 to 10 s before the start' % (nm, GREY)); k0 = s & np.isfinite(own)
        for a, k1 in (('sunk', sunk), ('not sunk', ~sunk)):
            for b, k2 in (('soft before', was), ('hard before', ~was)): k = k0 & k1 & k2; q = k & sil; looked += 4; print('   %-9s %-12s soft after: %s | turns: %s | silence after: %s | silence after, beat on before: %s' % (a, b, cell(k, soft, d), cell(k, T['fall'] < -FALL, d), cell(q, T['hushed'] == 1, d), cell(q & (T['hush'] == 0), T['hushed'] == 1, d)))
    print('\nWHAT EACH SIDE ADDS once the other is known (2 ln L), and in 100 made-up holes that go by the sink only, or by the light before only')
    for nm, k, f in (('soft after', s, soft), ('turns', s, T['fall'] < -FALL), ('silence after', sil, T['hushed'] == 1)):
        w = votes(d[k]); o = four(f[k], x[k] < LINE, was[k], w); MIR = (x[k], b4[k], w, f[k], x[k] < LINE, was[k]); W = many(world_back, [(j, i) for j in (0, 1) for i in range(100)]); looked += 2; q = [np.array([v[1:] for v in W if v[0] == j]) for j in (0, 1)]; print('   %-14s nothing %.0f, the sink %.0f, the light before %.0f, both %.0f | the sink adds %.1f; holes that go by the light before: %.1f (highest %.1f) | the light before adds %.1f; holes that go by the sink: %.1f (highest %.1f)' % (nm, *o, o[2] - o[3], np.median(q[1][:, 0]), q[1][:, 0].max(), o[1] - o[3], np.median(q[0][:, 1]), q[0][:, 1].max()))
    U = [u for u in np.unique(d[s]) if (s & (d == u) & (x < LINE)).any() and (s & (d == u) & (x >= LINE)).any()]; v = np.array([np.median(b4[s & (d == u) & (x < LINE)]) - np.median(b4[s & (d == u) & (x >= LINE)]) for u in U]); looked += 1; print('\ninside a day, the light before the dips that sink less the light before the ones that do not: %+.1f points (half %+.1f to %+.1f), softer on %d of %d days' % (np.median(v), *np.quantile(v, (.25, .75)), (v < 0).sum(), len(v)))
    k = s & (x >= .6) & (x < .76); y = T['fall'][k]; looked += 1; print('either or? the %d ends between x0.60 and x0.76: the hard share falls 8 or more in %d, 4 to 8 in %d, less or rises in %d' % (k.sum(), (y < -8).sum(), ((y >= -8) & (y < -4)).sum(), (y >= -4).sum())); print('\nthings looked at: %d' % looked)
if mode == 'split':
    T = data(); at = {k: i for i, k in enumerate(T['key'])}; J = [o for o in SP()['jumps']() if not o['why']]; X = SP()['exits'](J)[0]; ix = np.array([next(at[o['t']['obs'], int(o['t']['b']) + e] for e in (0, -1, 1, -2, 2) if (o['t']['obs'], int(o['t']['b']) + e) in at) for o in J]); assert len(set(ix)) == len(J); deep = np.array([o['kind'] == 'deep' for o in J]); d, y, x = T['day'], T['fall'], T['x']; print('F536\'s %d jumps that end a stretch of 100 s or more, its own names, every one found here again: the hard share over the stretch, in F536\'s before (its last 25 to 10 s stand close to our last 12 to 2), and after; how many TURN against the stretch\'s own middle' % len(J)); tot = {}
    for nm, k in (('goes dark', deep & (X == 'dark')), ('goes bright', deep & (X == 'lit')), ('"hard light stays"', deep & (X == 'hard')), ('never sank, hard light stays', ~deep & (X == 'hard')), ('never sank, soft exit', ~deep & np.isin(X, ('dark', 'lit')))):
        i = ix[k]; t = y[i] < -FALL; c = {'slow days': T['slow'][i], 'under x0.684 of the day\'s release beat': ~T['slow'][i] & (x[i] < LINE), 'over it': ~T['slow'][i] & (x[i] >= LINE)}; print('   %-30s %4d on %3d days: %4.1f, %4.1f > %4.1f; %d turn' % (nm, k.sum(), len(np.unique(d[i])), mid(T['h'][BEFORE[0]][i], d[i])[0], mid(T['h'][BEFORE[2]][i], d[i])[0], mid((T['h'][BEFORE[0]] + y)[i], d[i])[0], t.sum()) + ' | ' + ', '.join('%s %d, %d turn' % (a, v.sum(), t[v].sum()) for a, v in c.items()))
        for a, v in c.items(): p = tot.setdefault(a, [0, 0]); p[0] += int(v.sum()); p[1] += int(t[v].sum())
    print('   all together: ' + '; '.join('%s %d of %d turn (%.0f in 100)' % (a, v[1], v[0], 100 * v[1] / v[0]) for a, v in tot.items()))
if mode == 'odd':
    T = data(); s = T['seen']; d, x, own, y = T['day'], T['x'], T['own'], T['fall']; turn = y < -FALL; b4, af = T['E'][BEFORE[2]].sum(1), T['E']['20 to 60 s'].sum(1); past = s & ~T['slow'] & (x < LINE); no = past & ~turn; print('PAST THE LINE (x0.684 of the day\'s release beat): %d ends on %d days, %d turn. THE %d THAT DON\'T, one by one' % (past.sum(), len(np.unique(d[past])), (past & turn).sum(), no.sum()))
    going = no & (np.abs(T['back'] - T['rel']) < .6) & (T['rel'] < .69 * T['R']) & (T['h'][BEFORE[0]] > 20); soft = no & (T['h'][BEFORE[0]] < 14); high = no & ~going & ~soft & (own >= .70); few = no & ~going & ~soft & ~high & (y < -2); rest = no & ~going & ~soft & ~high & ~few
    for nm, k in (('the dip had not ended: its beat was still down at the mark and stayed down after', going), ('already soft before', soft), ('not past x0.70 of its own start beat', high), ('it fell 2 to 5 points', few), ('none of these', rest)):
        print('   %s: %d' % (nm, k.sum())); [print('      %s %-24s %5d s, x%.2f of the release, x%s of its start | hard share %4.1f, last seconds %4.1f > %4.1f | light at the end %.1f > %.1f | beat at the end %.1f, after %.1f | %d s of view left' % (date(d[i]), '%s@%d' % T['key'][i], T['n'][i], x[i], '%.2f' % own[i] if np.isfinite(own[i]) else '(not seen)', T['h'][BEFORE[0]][i], T['h'][BEFORE[2]][i], T['h'][BEFORE[0]][i] + y[i], b4[i], af[i], T['rel'][i], T['back'][i], T['left'][i])) for i in np.flatnonzero(k)]
    odd = s & (x >= LINE) & turn; still = s & (x >= LINE) & ~turn & ~T['slow']; print('\nA TURN WITH NO SINK: %d ends on %d days, of %d ends that did not sink past the line. Beside the turns after a sink and the ends that do neither, one vote a day' % (odd.sum(), len(np.unique(d[odd])), (s & (x >= LINE)).sum()))
    for nm, v in (('its lowest beat', T['low']), ('its own start beat', T['sta']), ('the day\'s release beat', T['R']), ('seconds', T['n']), ('hard share over it', T['h'][BEFORE[0]]), ('hard share after', T['h'][BEFORE[0]] + y), ('light at its end', b4), ('light after', af)): print('   %-26s no sink, turns %6.1f (%.1f to %.1f) | sinks, turns %6.1f (%.1f to %.1f) | neither %6.1f (%.1f to %.1f)' % (nm, *mid(v[odd], d[odd]), *mid(v[past & turn], d[past & turn]), *mid(v[still], d[still])))
    print('   by the day\'s release beat, ends that did not sink past the line and how many turn, in 100 (one vote a day):')
    for lo, hi in ((0, 3.5), (3.5, 5), (5, 5.5), (5.5, 6), (6, 6.5), (6.5, 7), (7, 8), (8, 9), (9, 14)):
        k = s & (x >= LINE) & (T['R'] >= lo) & (T['R'] < hi)
        if k.any(): print('      %4.1f to %4.1f a second: %4d ends, %3d days, %3.0f turn; their lowest beat %.1f, hard share %.1f' % (lo, hi, k.sum(), len(np.unique(d[k])), share(turn[k], d[k]), mid(T['low'][k], d[k])[0], mid(T['h'][BEFORE[0]][k], d[k])[0]))
    c = sorted(np.unique(d[odd]), key=lambda u: (-(odd & (d == u)).sum(), u)); print('   the days with most (turns with no sink, of the ends with none): ' + ', '.join('%s %d of %d' % (date(u), (odd & (d == u)).sum(), (s & (x >= LINE) & (d == u)).sum()) for u in c[:16]) + '; %d days hold one or two' % sum((odd & (d == u)).sum() <= 2 for u in c))
