# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

None
import functools, os, re, sys, warnings; warnings.filterwarnings('ignore')
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS'): os.environ.setdefault(_k, '1')
import multiprocessing as mp
import numpy as np
from scipy.signal import lfilter
from scipy.stats import rankdata
H = os.path.dirname(os.path.abspath(__file__)); D = H + '/raw/grs1915/'; mode = sys.argv[1] if __name__ == '__main__' and len(sys.argv) > 1 else ''; CORES = int(sys.argv[2]) if __name__ == '__main__' and len(sys.argv) > 2 else 4
def lib(f): a = sys.argv; sys.argv = ['x', 'none', '']; N = {'__file__': H + '/' + f, '__name__': 'x'}; exec(compile(open(H + '/' + f).read(), f, 'exec'), N); sys.argv = a; return N
@functools.lru_cache(None)
def SP(): return lib('grs1915_split.py')
ledger = lib('nodrop.py')['ledger']
RED, THIN, KEV, HZ = 20.9, 2.75, 1.602e-12, {'infrared': 1.363e14, 'radio15': 1.5e10, 'radio8': 8.4e9, 'radio5': 4.9e9}
FOUR = ('infrared_50674', 'infrared_50675', 'infrared_52482', 'infrared_52483'); FIVE = FOUR + ('infrared_51004',)
def date(day): import datetime; u = datetime.date(1858, 11, 17) + datetime.timedelta(int(day)); return '%d %s' % (u.day, u.strftime('%b %Y'))
night = lambda n: date(n[-5:])
WAVE = {'infrared': '2.2 micron', 'radio15': '2 cm', 'radio8': '3.6 cm', 'radio5': '6 cm'}; BANDS = ('soft light', 'middle light', 'hard light')
@functools.lru_cache(None)
def record(): S = SP()['SI'](); return S['EV']()['every'](), S['LI']()['whole']()[1]
clock = lambda q: q['tt'] - (64.184 if q['tt'] > 51179 else 63.184) / 86400
@functools.lru_cache(None)
def energy(i):
    None
    Q, A = record(); q = Q[i]; k = slice(q['at'], q['at'] + q['b'] - q['a']); g = np.array([np.asarray(A[c][k], float) for c in ('b0', 'b1', 'b2')]); m = SP()['maps']()[int(np.searchsorted(SP()['GAIN'], q['tt']))]; return np.nan_to_num(m[:, :1] + m[:, 1:] @ g), np.nan_to_num(g.sum(0))
def strokes(f):
    None
    s = open(f, 'rb').read().decode('latin1').replace('\r', '\n'); s = '\n'.join(l for l in s.split('\n') if not l.startswith('%')); s = s[s.rfind('bdef') + 4:]; st, P, cur, path = [], [], None, []
    for w in s.split():
        if re.fullmatch(r'-?\d+(\.\d+)?', w): st.append(float(w)); continue
        if w == 'M' and len(st) > 1: P.append(path); cur = (st[-2], st[-1]); path = [cur]
        elif w in 'RP' and len(st) > 1 and cur: cur = (cur[0] + st[-2], cur[1] + st[-1]) if w == 'R' else (st[-2], st[-1]); path.append(cur)
        elif w == 'D': P.append(path); path = [cur] if cur else []
        elif w == 'F': P.append(path); path = []
        st = []
    return [np.array(p) for p in P + [path] if len(p) > 1]
def july98():
    None
    P = strokes(D + 'papers/n0001472/src_x/fig1.eps'); T = lambda x: 51004 + (15000 + (x - 2569) / (14437 - 2569) * 15000) / 86400; box = lambda a, b: np.unique(np.concatenate([p for p in P if p[:, 1].min() > a and p[:, 1].max() < b and len(p) > 40 and p[:, 0].min() > 1778]), axis=0); v, x = box(6990, 12570), box(1400, 6980)
    return np.c_[T(v[:, 0]), (2.2 + (v[:, 1] - 8382) / (11875 - 8382)) * RED], np.c_[T(x[:, 0]), 10 + (x[:, 1] - 2515) / (5867 - 2515) * 30]
@functools.lru_cache(None)
def curves(): C = dict(SP()['colors']()); C['infrared_51004'] = july98()[0]; return C
UNSEEN = {('50125-01-04-01G', 1504): 1, ('50125-01-05-00G', 1244): 44, ('30182-01-03-00', 2432): 134, ('30182-01-03-00', 13760): 1}
@functools.lru_cache(None)
def days():
    None
    Q, A = record(); D = {int(n[-5:]) + k for n in curves() for k in (-1, 0, 1)}; O = {}
    for q in Q:
        if int(q['tt']) in D: [O.setdefault(int(q['tt']), []).append((float(z['row']['end_pitch']) if z['end'] and z['length'] >= 100 else np.nan, begin(z), z['pitch'])) for z in q['stretch']]
    R = {}
    for u, v in sorted(O.items()): v = np.array(v, float); rel, st = np.nanmedian(v[:, 0]), np.nanmedian(v[:, 1]); low = v[:, 2]; deep = low < OWN * rel; R[u] = dict(release=rel, start=st, stretch=float(np.median(st / low[deep] - 1)) if deep.any() else np.nan)
    return R
def begin(z):
    None
    A = record()[1]; w = z['row']; nu = A['nu'][slice(*z['track'])] if z['bright'] else A['s_nu'][w['nu_at']:w['nu_at'] + w['sec']]; return float(np.median(nu[8:30])) if z['start'] and len(nu) > 40 else np.nan
OWN, UP, LONG = .69, 1.3, 100
@functools.lru_cache(None)
def ends(i):
    None
    Q, _ = record(); q = Q[i]; n = q['b'] - q['a']; u = days().get(int(q['tt'])); O, dip = [], {k: np.zeros(n, bool) for k in ('fixed', 'own')}
    for z in q['stretch']:
        s, e = begin(z), float(z['row']['end_pitch']); s = s if np.isfinite(s) else u['start']; sunk = dict(fixed=z['pitch'] < 5.5, own=z['pitch'] < OWN * u['release']); back = z['length'] >= LONG and np.isfinite(e) and e > UP * z['pitch']
        for k in dip:
            if sunk[k] and z['length'] >= LONG: dip[k][max(int(z['t0'] - q['a']), 0):int(z['t1'] - q['a'])] = True
        if z['end']: O.append(dict(at=min(int(z['t1'] - q['a']), n - 1), stretch=max(s / z['pitch'] - 1, 0.), fixed=sunk['fixed'] and back, own=sunk['own'] and back, z=z))
    if (q['obs'], q['a']) in UNSEEN: O.append(dict(at=UNSEEN[q['obs'], q['a']], stretch=u['stretch'], fixed=True, own=True, z=None))
    return sorted(O, key=lambda o: o['at']), dip
releases = lambda i, how='own': [o for o in ends(i)[0] if o[how]]
def zigzag(x, h):
    None
    y = np.log(np.convolve(np.pad(x, 1, 'edge'), np.ones(3) / 3, 'valid').clip(50)); hi = lo = d = 0; O = []
    for i, v in enumerate(y):
        if v > y[hi]: hi = i
        if v < y[lo]: lo = i
        if d >= 0 and y[hi] - v >= h: O.append((hi, 1)); d = -1; lo = i
        elif d <= 0 and v - y[lo] >= h: O.append((lo, -1)); d = 1; hi = i
    return O, y
@functools.lru_cache(None)
def swings(i, h=.3, join=15):
    None
    x = energy(i)[1]; o = []
    for k in [int(k) for k, w in zigzag(x, h)[0] if w == 1]:
        if o and k - o[-1] < join: o[-1] = o[-1] if x[o[-1]] >= x[k] else k
        else: o.append(k)
    return tuple(o)
FAR = 450
def train(i, j, h=.3):
    r = []
    for k in swings(i, h):
        if k < j - 10: continue
        if k - (r[-1] if r else j) > FAR: break
        r.append(k)
    return r
def points(n, step=20):
    None
    Q, _ = record(); v = curves()[n]; O = []; inside = np.zeros(len(v), bool); fine = np.median(np.diff(v[:, 0])) * 86400 < 15
    for i, q in enumerate(Q):
        a = clock(q); L = q['b'] - q['a']
        if a > v[-1, 0] or a + L / 86400 < v[0, 0]: continue
        t = (v[:, 0] - a) * 86400; k = (t >= 0) & (t < L); inside |= k
        if not k.any(): continue
        t, y = t[k], v[k, 1]
        if fine: b = (t // step).astype(int); u = np.unique(b); y = np.array([np.median(y[b == z]) for z in u]); t = np.array([t[b == z].mean() for z in u])
        O.append((i, t, y))
    return O, inside
CALL = ('middle light', 'soft light', 'all light', 'hard light', 'each swing alike', 'each swing by its fall', 'time spent swinging', 'each release alike', 'each release, 5.5 line', 'each release by its stretch', 'middle light, tap open'); LIT = CALL[:4]
@functools.lru_cache(None)
def callers(i):
    e, x = energy(i); n = len(x); Z, y = zigzag(x, .3); one, fall, on, let, let5, big, tap = (np.zeros(n) for _ in range(7)); o = swings(i)
    for k in o:
        b = next((u for u, w in Z if w == -1 and u > k), min(k + 30, n - 1)); one[k] += 1; fall[k] += y[k] - y[b]
    for k, m in zip(o, o[1:]):
        if m - k <= FAR: on[k:m] = 1
    E, dip = ends(i); shut = np.where(np.diff(np.r_[False, dip['own']].astype(int)) == 1)[0]
    for z in E:
        big[z['at']] += z['stretch']; let5[z['at']] += z['fixed']; let[z['at']] += z['own']
        if z['own']: tap[z['at']:min([k for k in shut if k > z['at']] + [n])] = 1
    return dict(zip(CALL, (e[1], e[0], e.sum(0), e[2], one, fall, on, let, let5, big, e[1] * tap)))
MEM = 1500

TANK = [('tank', R, T) for R in (0, 60, 120, 200, 300, 450) for T in (40, 60, 100, 150, 200, 300, 450, 700, 1000)]; BELL = [('bell', D_, W) for D_ in (0, 60, 100, 140, 180, 240, 320, 420, 560) for W in (30, 60, 100, 140, 180, 240, 320)]; BOX = [('box', D_, N) for D_ in (0, 60, 120, 200) for N in (60, 120, 200, 300, 400, 500, 700, 900)]; LONGTANK = [('tank', R, T, D_) for R in (0, 120, 240, 400) for T in (60, 100, 200, 300, 450, 700, 1000) for D_ in (0, 120, 240, 400, 600)]
def through(x, g, light):
    None
    if g[0] == 'tank':
        z = np.r_[np.full(g[3], x[:10].mean() if light else 0.), x][:len(x)] if len(g) > 3 and g[3] else x
        for s in g[1:3]: z = lfilter([1 - np.exp(-1 / s)], [1, -np.exp(-1 / s)], z) if s else z
        return z
    k = np.exp(-.5 * ((np.arange(MEM) - g[1]) / g[2]) ** 2) if g[0] == 'bell' else ((np.arange(MEM) >= g[1]) & (np.arange(MEM) < g[1] + g[2])).astype(float); return np.convolve(np.r_[np.full(MEM - 1, x[:10].mean() if light else 0.), x], k / k.sum(), 'valid')
back = lambda g: tuple(s for s in g[1:3] if s) if g[0] == 'tank' else (150, 450)
def rest(B, v): return v - B @ (B.T @ v)
def floor(P, g):
    None
    m = sum(len(t) for _, t, _ in P); B = [np.ones(m)]; k = 0
    for _, t, _ in P:
        for s in back(g): b = np.zeros(m); b[k:k + len(t)] = np.exp(-t / s); B.append(b)
        k += len(t)
    u, s, _ = np.linalg.svd(np.array(B).T, full_matrices=False); return u[:, s > 1e-9 * s[0]]
at = lambda z, t: z[np.clip(np.round(t).astype(int), 0, len(z) - 1)]
def column(P, name, g, swap=None): return np.concatenate([at(through(swap[i] if swap else callers(i)[name], g, name in LIT), t) for i, t, _ in P])
class Door:
    None
    def __init__(s, nights, grid, names=CALL): s.n, s.grid, s.names = tuple(nights), list(grid), names; s.P = {n: points(n)[0] for n in s.n}; s.Y = {n: np.concatenate([y for _, _, y in s.P[n]]) for n in s.n}; s.B = {(n, g): floor(s.P[n], g) for n in s.n for g in s.grid}; s.X = {(n, g, c): rest(s.B[n, g], column(s.P[n], c, g)) for n in s.n for g in s.grid for c in names}; s.set(s.Y)
    def set(s, Y): s.V = {n: float(((Y[n] - Y[n].mean()) ** 2).sum()) for n in s.n}; s.R = {(n, g): rest(s.B[n, g], Y[n]) for n in s.n for g in s.grid}; return s
    def price(s, c, g, ns): return sum(s.X[n, g, c] @ s.R[n, g] / s.V[n] for n in ns) / max(sum(s.X[n, g, c] @ s.X[n, g, c] / s.V[n] for n in ns), 1e-30)
    def left(s, c, g, n, p): return float(((s.R[n, g] - p * s.X[n, g, c]) ** 2).sum() / s.V[n])
    def best(s, c, ns=None):
        None
        ns = ns or s.n; return min(((np.mean([s.left(c, g, n, p) for n in ns]), g, p) for g in s.grid for p in [s.price(c, g, ns)] if p > 0), key=lambda z: z[0], default=(np.nan, s.grid[0], 0.))
tell = lambda g: {'tank': 'fills %d s, empties %d s', 'bell': 'centered %d s back, %d wide', 'box': 'from %d s back, %d long'}[g[0]] % g[1:3] + (', %d s late' % g[3] if len(g) > 3 and g[3] else '')
mean_age = lambda g: {'tank': lambda: g[1] + g[2] + (g[3] if len(g) > 3 else 0), 'bell': lambda: g[1], 'box': lambda: g[1] + g[2] / 2}[g[0]]()
joule = lambda p, band='infrared': p * 1e-29 * HZ[band] / KEV
def books(ns, what):
    None
    ids, used, away = [], [], {}
    for n in ns:
        v = curves()[n]; _, k = points(n); fine = np.median(np.diff(v[:, 0])) * 86400 < 15; b = ((v[:, 0] - v[0, 0]) * 86400 // 20).astype(int) if fine else np.arange(len(v))
        for u in np.unique(b):
            z = b == u; w = '%s %s %d' % (n, 'step' if fine else 'point', u); ids.append(w)
            if k[z].any(): used.append(w)
            else: away[w] = '%.1f mJy' % np.median(v[z, 1])
    ledger(what, ids, used, {'the satellite saw nothing at that moment, so there is no light to lay it on': away}, show=False)
@functools.lru_cache(None)
def deals(n, m=20000): return np.argsort(np.random.default_rng([6, n]).random((m, n)), axis=1)
def dealt(a, b):
    None
    z = lambda v: (v := rankdata(v) - (len(v) + 1) / 2) / max(np.sqrt((v * v).sum()), 1e-12); a, b = z(np.asarray(a, float)), z(np.asarray(b, float)); r = float(a @ b); return r, float(np.mean(np.abs(a[deals(len(a))] @ b) >= abs(r) - 1e-9))
views = lambda n: [i for i, q in enumerate(record()[0]) if clock(q) <= curves()[n][-1, 0] and clock(q) + (q['b'] - q['a']) / 86400 >= curves()[n][0, 0]]
def drawn():
    None
    O = []
    for p in strokes(D + 'papers/n0501624/src_x/f4.eps'):
        w = np.ptp(p, axis=0)
        if len(p) > 30 and 200 < w[0] < 240 and 200 < w[1] < 240: c = (p.min(0) + p.max(0)) / 2; O.append((int(round((c[0] - 1332) / 684.4)), float((c[1] - 1056) / 350.3)))
    return sorted(O)
def valley(t, y, a, b, w=90):
    None
    T = np.arange(a, b + 1, 15.); m = np.array([np.median(y[k]) if (k := np.abs(t - u) <= w / 2).sum() > 1 else np.nan for u in T]); return (float(T[np.nanargmin(m)]), float(np.nanmin(m))) if np.isfinite(m).any() else None
STILL = 300
def cycles(n, how='fixed'):
    None
    Q, _ = record(); v = curves()[n]; t = (v[:, 0] - v[0, 0]) * 86400; y = v[:, 1]; J = sorted((((clock(Q[i]) - v[0, 0]) * 86400 + r['at'], i, r) for i in views(n) for r in releases(i, how)), key=lambda z: z[0]); J = [z for z in J if z[0] <= t[-1]]; O = []
    for t0, i, r in J:
        e, x = energy(i); j, L = r['at'], len(x); nx = min([u[0] for u in J if u[0] > t0 + 200] + [t[-1]]); c = {h: train(i, j, h) for h in (.2, .3, .4)}; last = c[.3][-1] if c[.3] else j; end = min(last + 30, L); o = dict(id='%s %s@%d' % (n, Q[i]['obs'], Q[i]['a'] + j), night=n, view=i, at=j, stretch=r['stretch'], count={h: len(u) for h, u in c.items()}, seconds=end - j, whole=L - last > STILL or any(z['at'] > last + 60 and z['fixed'] for z in ends(i)[0]), light=e[:, j:end].sum(1), sum=np.nan)
        a = valley(t, y, t0 - 400, t0 + 90); top = valley(t, -y, t0 + 60, min(nx - 60, t0 + 1500)); b = valley(t, y, top[0] + 60, min(nx + 90, top[0] + 2600)) if top else None
        if a and top and b: k = (t >= a[0]) & (t <= b[0]); g = np.arange(a[0], b[0], 5.); f = np.interp(g, t[k], y[k]) - np.interp(g, [a[0], b[0]], [a[1], b[1]]); o.update(sum=float(f.sum() * 5 / 1000), top=-top[1], floor=(a[1], b[1]), span=(a[0] - t0, b[0] - t0), hole=float(np.max(np.diff(t[k]))))
        O.append(o)
    return O
JYS = 1e-26 * HZ['infrared']
def line_(x, y): p = np.polyfit(x, y, 1); s = (x * y).sum() / (x * x).sum(); return p[0], p[1], float((((y - np.polyval(p, x)) ** 2).sum() / (len(x) - 2)) ** .5), float(s), float((((y - s * x) ** 2).sum() / (len(x) - 1)) ** .5)
if mode == 'swings':
    P = drawn(); O = [o for n in FOUR for o in cycles(n)]; E = [o for o in O if o['night'] in FOUR[2:] and o['whole'] and o['count'][.3] > 3 and np.isfinite(o['sum']) and o['hole'] < 700]
    print('THE PAPER\'S EIGHT FLARES (astro-ph/0501624, figure 4, read off its own drawing): swings, Jy s:', ', '.join('%d %.1f' % p for p in P)); U = sorted(E, key=lambda o: (o['count'][.3], o['sum'])); print('Our releases of those two nights whose train and flare are both seen whole: %d; paired with theirs in order of count, then of size (the paper does not say which point is which flare)' % len(U))
    looked = 0; A = []
    for (k, s), o in zip(P, U):
        i = o['view']; e, x = energy(i); j = o['at']; stop = min(j + o['seconds'], len(x)); f = slice(j, min(stop + 300, len(x))); m = [np.quantile(np.convolve(u, np.ones(30) / 30, 'valid'), .02) for u in (e[1], e[0], e.sum(0))]; A.append((k, s, o['count'][.3], o['sum'], np.clip(x[j:stop] - 1800, 0, None).sum() / 1e3, *[(u[f] - w).sum() / 1e3 for u, w in zip((e[1], e[0], e.sum(0)), m)], o['seconds'] / 1e3)); print('   view %s@%-6d ours %2d swings (%d and %d by a lower and a higher step), theirs %2d | infrared ours %.1f, theirs %.1f Jy s' % (record()[0][i]['obs'], record()[0][i]['a'], o['count'][.3], o['count'][.2], o['count'][.4], k, o['sum'], s))
    A = np.array(A); print('   same count on %d of %d. Our sums run x%.2f theirs (middle): we take the lowest 90 s on each side as the floor, they drew it by eye' % ((A[:, 0] == A[:, 2]).sum(), len(A), np.median(A[:, 3] / A[:, 1])))
    print('   WHAT THE FLARE GOES WITH ON THEIR EIGHT POINTS, their sums | our sums: line, scatter left (Jy s), through zero, scatter left')
    for nm, c in (('their count', 0), ('our count', 2), ('counts over 1,800 (their own test of the light)', 4), ('middle light over the dip\'s level', 5), ('soft light, same', 6), ('all light, same', 7), ('seconds of the train', 8)): looked += 2; print('      %-48s ' % nm + ' | '.join('%.3g a unit + %.1f, %.2f; %.3g, %.2f' % line_(A[:, c], A[:, w]) for w in (1, 3)))
    print('\nEVERY RELEASE OF THE FOUR NIGHTS (a beat that sank under 5.5 a second, 100 s or more, and let go in view). + = the train ran on past the view: at least that many')
    ledger('releases of the four infrared nights', [o['id'] for o in O], [o['id'] for o in O if o['count'][.3] and np.isfinite(o['sum'])], {'no swing after it, or no valley in the infrared on both sides': {o['id']: '%d swings, %s Jy s' % (o['count'][.3], '%.1f' % o['sum'] if np.isfinite(o['sum']) else 'no') for o in O if not (o['count'][.3] and np.isfinite(o['sum']))}})
    for o in O:
        c = max(o['count'][.3], 1); print('   %-11s %-22s stretch %.2f | %2d%s swings (%d, %d) in %4d s | infrared %5.1f Jy s = %.2f a swing, longest hole %3.0f s | light of one swing, J/m2: soft %.1e middle %.1e hard %.1e | infrared for each middle light: %.1e' % (night(o['night']), o['id'].split()[1], o['stretch'], o['count'][.3], ' ' if o['whole'] else '+', o['count'][.2], o['count'][.4], o['seconds'], o['sum'], o['sum'] / c, o.get('hole', np.nan), *o['light'] * KEV / c, o['sum'] * JYS / (o['light'][1] * KEV)))
    print('\nIS THE PARCEL ONE NUMBER? releases with 4 swings or more, their train seen whole | every release with a swing'); looked += 12
    for nm, ns in (('August 1997', FOUR[:2]), ('July 2002', FOUR[2:])):
        for w in (True, False):
            Z = [o for o in O if o['night'] in ns and np.isfinite(o['sum']) and o['count'][.3] and (not w or o['whole'] and o['count'][.3] > 3)]
            if len(Z): f = lambda v: '%s [%s to %s]' % tuple('%.3g' % q for q in np.quantile(v, [.5, 0, 1])); k = np.array([o['count'][.3] for o in Z]); s = np.array([o['sum'] for o in Z]); m = np.array([o['light'][1] for o in Z]) * KEV; print('   %-12s %-11s %2d releases: infrared a swing %s Jy s = %s J/m2 (%s with less dust) | middle light a swing %s J/m2 | infrared over that light %s | seconds a swing %s' % (nm, 'whole' if w else 'every one', len(Z), f(s / k), f(s / k * JYS), f(s / k * JYS / THIN), f(m / k), f(s * JYS / m), f([o['seconds'] / o['count'][.3] for o in Z])))
    print('\nlooked at: %d lines' % looked)
SHAPES = (('a tank', TANK), ('a bell', BELL), ('a box', BOX))
def pair(d, a, b, g, ns, p=None):
    None
    X = {n: np.array([d.X[n, g, c] for c in (a, b)]).T for n in ns}; p = np.linalg.lstsq(np.concatenate([X[n] / d.V[n] ** .5 for n in ns]), np.concatenate([d.R[n, g] / d.V[n] ** .5 for n in ns]), rcond=None)[0] if p is None else p; return p, {n: float(((d.R[n, g] - X[n] @ p) ** 2).sum() / d.V[n]) for n in ns}
def borrowed(P, name, g, take):
    None
    s = {}
    for i, _, _ in P:
        x = callers(i)[name]; k = take[i]
        if k == i: s[i] = x; continue
        z = callers(k)[name]; a, b = (releases(v, 'fixed')[0]['at'] for v in (i, k)); s[i] = z[np.clip(np.arange(len(x)) - a + b, 0, len(z) - 1)]
    return column(P, name, g, s)
if mode == 'seconds':
    books(FOUR + ('infrared_51004',), 'infrared points of the five nights'); looked = 0
    print('SECOND BY SECOND: every infrared point inside an X-ray view (the 1997 curves in steps of 20 s; %s points a night). Share of the night\'s infrared left over by one price and one memory for all four nights; each night has its own floor, each view what it inherits' % ', '.join(str(sum(len(t) for _, t, _ in points(n)[0])) for n in FOUR)); DD = {}
    for nm, G in SHAPES:
        d = DD[nm] = Door(FOUR, G); base = [min(float((d.R[n, g] ** 2).sum() / d.V[n]) for g in G) for n in FOUR]; print('\n   memory: %s, %d tried. Floor and inheritance alone leave %s' % (nm, len(G), ' '.join('%.2f' % b for b in base)))
        for c in sorted(CALL, key=lambda c: d.best(c)[0]):
            l, g, p = d.best(c); looked += 1; print('      %-26s leaves %.3f = %s | price %.4g; each night\'s own %s | %s, mean age %d s' % (c, l, ' '.join('%.2f' % d.left(c, g, n, p) for n in FOUR), p, ' '.join('%.3g' % d.price(c, g, [n]) for n in FOUR), tell(g), mean_age(g)))
    d = DD['a tank']; print('\nHELD OUT: price and memory from the other nights, only the floor and the inheritance its own (tank)'); print('   %-26s %-30s %-30s %s' % ('', '1997 from 2002', '2002 from 1997', 'one night from the other three'))
    for c in CALL:
        o = []
        for out in (FOUR[:2], FOUR[2:]): tr = [n for n in FOUR if n not in out]; l, g, p = d.best(c, tr); o.append('%s at %.3g' % (' '.join('%.2f' % d.left(c, g, n, p) for n in out), p))
        w = []
        for n in FOUR: tr = [m for m in FOUR if m != n]; l, g, p = d.best(c, tr); w.append(d.left(c, g, n, p))
        looked += 6; print('   %-26s %-30s %-30s %s = %.3f' % (c, *o, ' '.join('%.2f' % v for v in w), np.mean(w)))
    print('\nTWO CALLERS AT ONCE (tank, one memory for both): what is left, prices; held out by year')
    for a, b in (('middle light', 'each release by its stretch'), ('middle light', 'each release alike'), ('middle light', 'each swing alike'), ('middle light', 'time spent swinging'), ('middle light', 'hard light'), ('each swing alike', 'each release by its stretch')):
        g = min(TANK, key=lambda g: np.mean(list(pair(d, a, b, g, FOUR)[1].values()))); p, l = pair(d, a, b, g, FOUR); o = []
        for out in (FOUR[:2], FOUR[2:]): tr = [n for n in FOUR if n not in out]; h = min(TANK, key=lambda g: np.mean(list(pair(d, a, b, g, tr)[1].values()))); o.append(' '.join('%.2f' % v for v in pair(d, a, b, h, out, pair(d, a, b, h, tr)[0])[1].values()))
        looked += 3; print('   %-56s leaves %.3f = %s | prices %.3g and %.3g | %s | 1997 from 2002 %s, 2002 from 1997 %s' % (a + ' + ' + b, np.mean(list(l.values())), ' '.join('%.2f' % v for v in l.values()), *p, tell(g), *o))
    print('\nITS OWN LIGHT, OR ANY CYCLE\'S LIGHT SET AT THE RELEASE? every view with a release borrows the light of another one, the two releases laid together; 400 deals'); rng = np.random.default_rng(21)
    for c in LIT[:3]:
        l, g, p = d.best(c)
        for nm, ns in (('all four nights', FOUR), ('2002', FOUR[2:]), ('1997', FOUR[:2])):
            V = [i for n in ns for i, _, _ in d.P[n] if releases(i, 'fixed')]; mine = np.mean([d.left(c, g, n, d.price(c, g, ns)) for n in ns]); o = []
            for _ in range(400):
                w = list(rng.permutation(V)); take = {i: i for n in ns for i, _, _ in d.P[n]}; take.update(zip(V, w)); X = {n: rest(d.B[n, g], borrowed(d.P[n], c, g, take)) for n in ns}; q = max(sum(X[n] @ d.R[n, g] / d.V[n] for n in ns) / sum(X[n] @ X[n] / d.V[n] for n in ns), 0); o.append(np.mean([((d.R[n, g] - q * X[n]) ** 2).sum() / d.V[n] for n in ns]))
            looked += 1; print('   %-13s %-16s its own leaves %.3f | borrowed, middle %.3f, best %.3f, as good as its own in %.4f of the deals (%d views)' % (c, nm, mine, np.median(o), min(o), np.mean(np.array(o) <= mine + 1e-12), len(V)))
    print('\nTHE PRICE BY THE AGE OF THE RELEASE (middle light, tank %s): light 0 to 300 s after a release, 300 to 600, 600 to 1,000, 1,000 to 1,500, later; in a sunk stretch; no release seen yet in the view' % tell(d.best('middle light')[1])); g = d.best('middle light')[1]; AGE = (0, 300, 600, 1000, 1500, 10 ** 9)
    def aged(i):
        m = callers(i)['middle light']; since = np.full(len(m), -1.); [since.__setitem__(slice(z['at'], None), np.arange(len(m) - z['at'])) for z in releases(i, 'fixed')]; dip = ends(i)[1]['fixed'] & ~((since >= 0) & (since < 200)); return [m * ((since >= a) & (since < b) & ~dip) for a, b in zip(AGE, AGE[1:])] + [m * dip, m * ((since < 0) & ~dip)]
    for nm, ns in (('2002', FOUR[2:]), ('1997', FOUR[:2]), *((night(n), (n,)) for n in FOUR)):
        X = {n: np.array([rest(d.B[n, g], np.concatenate([at(through(aged(i)[k], g, False), t) for i, t, _ in d.P[n]])) for k in range(7)]).T for n in ns}; use = [k for k in range(7) if sum(np.abs(X[n][:, k]).sum() for n in ns) > 1e-6]; M = np.concatenate([X[n][:, use] / d.V[n] ** .5 for n in ns]); z = np.concatenate([d.R[n, g] / d.V[n] ** .5 for n in ns]); p = np.linalg.lstsq(M, z, rcond=None)[0]; se = np.sqrt(np.diag(np.linalg.pinv(M.T @ M)) * ((z - M @ p) ** 2).sum() / (len(z) / 12)); q = dict(zip(use, zip(p, se))); looked += 1
        print('   %-11s one price %.2f leaves %.2f | ' % (nm, d.price('middle light', g, ns), np.mean([d.left('middle light', g, n, d.price('middle light', g, ns)) for n in ns])) + ' | '.join('%s %s' % (w, '%.1f +- %.1f' % q[k] if k in q else 'none') for k, w in enumerate(('0-300', '300-600', '600-1,000', '1,000-1,500', 'later', 'in a dip', 'no release yet'))) + ' | leaves %.2f' % (((z - M @ p) ** 2).sum() / len(ns)))
    l, g, p = d.best('middle light'); w = joule(p); ph = p * 1e-29 / 6.626e-34 / (1e4 / 8.); print('\nWHAT ONE PRICE MEANS: %.2f mJy at 2.2 micron for each keV a second a square cm of middle X-ray light = %.1e of its power (an e-fold of wavelength; %.1e with 2.2 mag of dust), about %.0f infrared photons for one X-ray photon of 8 keV (%.0f)' % (p, w, w / THIN, ph, ph / THIN))
    print('\nTHE FIFTH NIGHT, 10 July 1998 (three releases in view). Its two panels\' clocks cannot both be right, so its infrared is read as printed and moved: one price for five nights | its own price at the four nights\' memory'); v0 = curves()['infrared_51004'].copy(); K = ('middle light', 'each swing alike', 'each release alike', 'each release by its stretch', 'middle light, tap open')
    for s in (-400, -205, 0, 205, 400):
        curves()['infrared_51004'] = np.c_[v0[:, 0] + s / 86400, v0[:, 1]]; e = Door(FOUR + ('infrared_51004',), TANK, K); o = []
        for c in K: l, g, p = e.best(c); h, q = d.best(c)[1:]; o.append('%s %.2f (fifth %.2f), own price %.2f of the four\'s' % (c, l, e.left(c, g, 'infrared_51004', p), e.price(c, h, ['infrared_51004']) / q)); looked += 2
        print('   moved %+4d s: ' % s + ' | '.join(o))
    curves()['infrared_51004'] = v0; print('\nlooked at: %d lines' % looked)
def before(n, W, how):
    None
    Q, _ = record(); v = curves()[n]; T0 = np.floor(v[0, 0]) - 1; N = int((v[-1, 0] - T0) * 86400) + 4000; seen, mid, let, dip = (np.zeros(N) for _ in range(4))
    for i, q in enumerate(Q):
        s = int(round((clock(q) - T0) * 86400)); L = q['b'] - q['a']
        if clock(q) + L / 86400 < v[0, 0] - .03 or clock(q) > v[-1, 0]: continue
        a = max(s, 0); seen[a:s + L] = 1; mid[a:s + L] = energy(i)[0][1][a - s:]; dip[a:s + L] = ends(i)[1][how][a - s:]
        for r in releases(i, how): let[max(s + r['at'], 0)] = 1
    t = ((v[:, 0] - T0) * 86400).astype(int); w = lambda x: (c := np.r_[0, np.cumsum(x)])[t] - c[np.maximum(t - W, 0)]; s = w(seen); return s, w(let) > 0, w(mid) / np.maximum(s, 1), w(dip) / np.maximum(s, 1)
if mode == 'release':
    looked = 0; print('THE SAME LIGHT, WITH AND WITHOUT A RELEASE BEHIND IT. No model: every point of every curve by the seconds of X-ray before it (half of them seen or more). mJy over the curve\'s own floor (its lowest 5 in 100), middle point [10 to 90 in 100]; light = middle light in those seconds, keV a second a square cm\n'); T = {}
    for how, say in (('fixed', 'a release = the end of a dip whose beat sank under 5.5 a second'), ('own', 'a release = the end of a dip whose beat sank under x%.2f of its day\'s release beat' % OWN)):
        for W in (600, 1200, 2400):
            show = (how, W) == ('fixed', 1200); ids = []
            if show: print('%s; the %d s before each point' % (say, W))
            for n in sorted(curves(), key=lambda n: (n[-5:], n)):
                v = curves()[n]; s, let, lit, dip = before(n, W, how); ok = s >= W / 2; b = np.quantile(v[:, 1], .05); o = []; looked += 1; R = {}
                for nm, k in (('release', ok & let), ('none, in a dip', ok & ~let & (dip > .5)), ('none, no dip', ok & ~let & (dip <= .5))):
                    if k.any(): R[nm] = (float(np.median(v[k, 1] - b)), float(np.median(lit[k])), int(k.sum()))
                    o.append('%s %5d points %5.1f [%.0f to %.0f] at light %4.1f' % (nm, k.sum(), *np.quantile(v[k, 1] - b, [.5, .1, .9]), np.median(lit[k])) if k.any() else '%s: none' % nm)
                T[how, W, n] = R; ids.append(n); show and print('   %-9s %-11s ' % (WAVE[n.split('_')[0]], night(n)) + ' | '.join(o) + ' | light not known: %d points, middle %.1f' % ((~ok).sum(), np.median(v[~ok, 1] - b) if (~ok).any() else np.nan))
            Z = {}; [Z.setdefault(n[-5:], []).append([T[how, W, n]['release'][k] - T[how, W, n]['none, no dip'][k] for k in (0, 1)]) for n in ids if 'release' in T[how, W, n] and 'none, no dip' in T[how, W, n]]; Z = {u: np.median(v, 0) for u, v in Z.items()}; up = [u for u in Z if Z[u][0] > 0]; print('   %s, %4d s: nights with both kinds of moment %d; more with a release behind it than with none and no dip on %d; the light was the lower one on %d of those' % (say, W, len(Z), len(up), sum(Z[u][1] < 0 for u in up)))
    d = Door(FOUR, TANK, ('middle light',)); l, g, p = d.best('middle light'); P = points('infrared_51004')[0]; y = np.concatenate([v for _, _, v in P]); print('10 JULY 1998 AT THE FOUR NIGHTS\' PRICE (%.2f, %s). Three releases in view, after dips as deep as 2002\'s, but the light had climbed back before each of them, and fell some 200 s after' % (p, tell(g)))
    x = np.concatenate([at(through(callers(i)['middle light'], g, True), t) for i, t, _ in P]); q = lambda v: float(np.diff(np.quantile(v, [.05, .95]))[0]); print('   the infrared moves by %.1f mJy (5 to 95 in 100 of %d points in view); the light through that memory, at that price, by %.0f mJy: x%.1f. No clock enters this' % (q(y), len(y), p * q(x), p * q(x) / q(y)))
    for n in FOUR: P = points(n)[0]; y = np.concatenate([v for _, _, v in P]); x = np.concatenate([at(through(callers(i)['middle light'], g, True), t) for i, t, _ in P]); print('   the same on %-11s infrared %.0f mJy, light %.0f mJy: x%.1f' % (night(n), q(y), p * q(x), p * q(x) / q(y)))
    v0 = curves()['infrared_51004'].copy()
    for s in range(-600, 601, 100):
        curves()['infrared_51004'] = np.c_[v0[:, 0] + s / 86400, v0[:, 1]]; e = Door(('infrared_51004',), [g], ('middle light',)); print('   its infrared moved %+4d s: own price %+.2f, leaves %.2f' % (s, e.price('middle light', g, e.n), e.left('middle light', g, e.n[0], e.price('middle light', g, e.n)))); looked += 1
    curves()['infrared_51004'] = v0
    print('\nTHE FIGURES\' CLOCKS: the X-ray panel of each infrared paper laid on the satellite\'s own record, clock time'); f = july98()[1]; o = []
    for i in views('infrared_51004'):
        a = clock(record()[0][i]); x = energy(i)[1]; t = (f[:, 0] - a) * 86400; best = max(((np.corrcoef(f[k, 1], np.interp(t[k] - s, np.arange(len(x)), x))[0, 1], s) for s in range(-300, 301, 5) for k in [(t - s > 5) & (t - s < len(x) - 5)] if k.sum() > 20), default=None)
        if best: o.append('%+d s (r %.3f)' % (best[1], best[0]))
    print('   10 Jul 1998: the printed X-ray curve runs late by ' + ', '.join(o)); print('\nlooked at: %d lines' % looked)

STEP = 10; CURVES = FOUR + ('infrared_50700', 'infrared_51004', 'radio15_50381', 'radio15_50583', 'radio15_50698', 'radio15_50706', 'radio15_51343', 'radio8_50583', 'radio8_50700', 'radio5_50583')
WHO = ('each release by its stretch', 'each release, 5.5 line', 'middle light', 'soft light', 'hard light', 'each swing alike'); GRID = [('tank', R, T, D_) for R in (0, 60, 120, 240, 400) for T in (60, 100, 200, 300, 450, 700, 1000) for D_ in (0, 120, 240, 400, 600)]
class Night:
    def __init__(s, n, turns, seed=0, grid=GRID):
        s.n, s.grid = n, grid; s.P = points(n)[0]; s.y = np.concatenate([v for _, _, v in s.P]); V = [i for i, _, _ in s.P]; g = np.random.default_rng([seed, int(n[-5:])]); s.cut = np.cumsum([0] + [int(np.ceil(len(callers(i)['middle light']) / STEP)) for i in V]); J = np.array([np.concatenate([np.add.reduceat(callers(i)[c], np.arange(0, len(callers(i)[c]), STEP)) / (STEP if c in LIT else 1.) for i in V]) for c in WHO]); N = s.cut[-1]; far = min(60, N // 4)
        s.X = np.array([J] + [np.roll(J[:, ::-1] if k % 2 else J, int(g.integers(far, N - far)), axis=1) for k in range(turns)])
        s.V = float(((s.y - s.y.mean()) ** 2).sum()); s.B = {q: floor(s.P, q) for q in grid}; s.C = {}
    def columns(s, q):
        None
        O = []
        for (i, t, _), a, b in zip(s.P, s.cut, s.cut[1:]):
            z = s.X[:, :, a:b]; k = q[3] // STEP
            if k: z = np.concatenate([np.where(np.isin(WHO, LIT)[None, :, None], np.repeat(z[:, :, :1], k, 2), 0.), z], 2)[:, :, :b - a]
            for r in q[1:3]:
                if r: e = np.exp(-STEP / r); z = lfilter([1 - e], [1, -e], z, axis=2)
            z = z / np.where(np.isin(WHO, LIT), 1., STEP)[None, :, None]; x = t / STEP - 1; j = np.clip(np.floor(x).astype(int), 0, z.shape[2] - 1); m = np.minimum(j + 1, z.shape[2] - 1); f = np.clip(x - j, 0, 1); O.append(z[:, :, j] * (1 - f) + z[:, :, m] * f)
        return np.concatenate(O, 2)
    def alone(s, y=None):
        None
        y = s.y if y is None else y; V = float(((y - y.mean()) ** 2).sum()); L = np.full(s.X.shape[:2], np.inf); K = np.zeros(L.shape, int); p_ = np.zeros(L.shape); s.base = np.inf
        for k, q in enumerate(s.grid):
            B = s.B[q]; x = s.columns(q); x = x - (x @ B) @ B.T; r = rest(B, y); a = (x * x).sum(2); p = np.where(a > 1e-9, (x @ r) / np.maximum(a, 1e-9), 0.); l = np.where(p > 0, (r @ r - p * p * a) / V, np.inf); b = l < L; L[b], K[b], p_[b] = l[b], k, p[b]; s.base = min(s.base, float(r @ r) / V)
        return L, K, p_
    def added(s, first, k1, y=None):
        None
        y = s.y if y is None else y; V = float(((y - y.mean()) ** 2).sum()); f = WHO.index(first); q1 = s.grid[k1]; x1 = s.columns(q1)[0, f]; L = np.full(s.X.shape[:2], np.inf); K = np.zeros(L.shape, int); p_ = np.zeros(L.shape); one = np.inf
        for k, q in enumerate(s.grid):
            u, w, _ = np.linalg.svd(np.column_stack([s.B[q1], s.B[q]]), full_matrices=False); B = u[:, w > 1e-8 * w[0]]; r = rest(B, y); a1 = rest(B, x1); a1 = a1 / max(np.sqrt(a1 @ a1), 1e-12); r = r - a1 * max(a1 @ r, 0); x = s.columns(q); x = x - (x @ B) @ B.T; x = x - (x @ a1)[:, :, None] * a1; a = (x * x).sum(2); p = np.where(a > 1e-9, (x @ r) / np.maximum(a, 1e-9), 0.); gain = np.where(p > 0, p * p * a, 0.) / V; l = float(r @ r) / V - gain; b = l < L; L[b], K[b], p_[b] = l[b], k, p[b]; one = min(one, float(r @ r) / V)
        return L, K, p_, one
chance = lambda L: (L[1:] <= L[:1] + 1e-12).mean(0)
def onenight(a):
    n, turns, seed = a; s = Night(n, turns, seed); L, K, p = s.alone(); R, M = WHO.index(REL), WHO.index('middle light'); o = dict(n=n, m=len(s.y), base=s.base, left=L[0], chance=chance(L), mem=[s.grid[k] for k in K[0]], price=p[0], turnedprice=np.array([np.quantile(np.where(np.isfinite(L[1:, c]), p[1:, c], 0), [.1, .5, .9]) for c in range(len(WHO))]))
    for nm, c in (('on release', R), ('on light', M)):
        if np.isfinite(L[0, c]): l, k, q, one = s.added(WHO[c], K[0, c]); o[nm] = dict(left=l[0], chance=chance(l), one=one, price=q[0], mem=[s.grid[z] for z in k[0]])
    return o
REL = 'each release by its stretch'
f2 = lambda l: '%.2f' % l if np.isfinite(l) else 'all '
if mode == 'nights':
    books(CURVES, 'points of the fourteen curves'); looked = 0; TURNS = 400; print('EACH NIGHT BY ITSELF. Who pays for the shot, second by second? %d memories tried (the same list for every caller, night and wave). For each caller: share left by its best memory | how often the same caller TURNED round the night\'s own seconds leaves as little (%d turns, the whole search each time) | price | memory' % (len(GRID), TURNS))
    with mp.get_context('fork').Pool(CORES) as pool: T = {o['n']: o for o in pool.imap_unordered(onenight, [(n, TURNS, 3) for n in sorted(CURVES, key=lambda n: -len(points(n)[0]))])}
    let = lambda n: sum(len(releases(i, 'fixed')) for i, _, _ in points(n)[0]); M, R = WHO.index('middle light'), WHO.index(REL)
    for n in CURVES:
        o = T[n]; print('   %-10s %-11s %3d points, %d releases in view; floor and inheritance alone leave %.2f' % (WAVE[n.split('_')[0]], night(n), o['m'], let(n), o['base']))
        for c, w in enumerate(WHO): looked += 1; print('      %-28s ' % w + ('%s | %.4f | %.4g (turned: %s) | %s' % (f2(o['left'][c]), o['chance'][c], o['price'][c], ' '.join('%.3g' % q for q in o['turnedprice'][c]), tell(o['mem'][c])) if np.isfinite(o['left'][c]) else 'pays nothing at any memory'))
        for nm, w, c in (('on release', 'the light put on top of the release', M), ('on light', 'the release put on top of the light', R), ('on release', 'the swing count on top of the release', WHO.index('each swing alike'))):
            if nm in o: looked += 1; print('      %-38s %.2f to %.2f, a turned one adds as much in %.4f' % (w, o[nm]['one'], o[nm]['left'][c], o[nm]['chance'][c]))
    U = sorted([n for n in CURVES if let(n)], key=lambda n: days()[int(n[-5:])]['release']); print('\nTHE SAME, BY THE DAY\'S OWN BEAT (the beat it lets go at, middle of the day). Each cell: share left, chance'); print('   %-28s %-14s %-14s %-14s | %-22s %s' % ('', 'release', 'light', 'swing count', 'light on the release', 'release on the light'))
    c2 = lambda o, c: '%s (%.3f)' % (f2(o['left'][c]), o['chance'][c] if np.isfinite(o['left'][c]) else 1.)
    for n in U: o = T[n]; print('   %5.2f %-10s %-11s %-14s %-14s %-14s | %-22s %s' % (days()[int(n[-5:])]['release'], WAVE[n.split('_')[0]], night(n), c2(o, R), c2(o, M), c2(o, WHO.index('each swing alike')), '%.2f to %.2f (%.3f)' % (o['on release']['one'], o['on release']['left'][M], o['on release']['chance'][M]) if 'on release' in o else '', '%.2f to %.2f (%.3f)' % (o['on light']['one'], o['on light']['left'][R], o['on light']['chance'][R]) if 'on light' in o else 'the light pays nothing'))
    for nm, c in (('the release', R), ('the light', M), ('the swing count', WHO.index('each swing alike'))): k = [n for n in U if T[n]['chance'][c] <= .05 and np.isfinite(T[n]['left'][c])]; print('   %s stands (turned ones do as well in 5 of 100 or fewer) on %d of %d curves, %d of %d nights: %s' % (nm, len(k), len(U), len({n[-5:] for n in k}), len({n[-5:] for n in U}), ', '.join('%s %s' % (WAVE[n.split('_')[0]], night(n)) for n in k)))
    D_ = sorted({int(n[-5:]) for n in U}); f = lambda c, n: T[n]['price'][c] if np.isfinite(T[n]['left'][c]) else 0.
    for nm in ('start', 'release'): r = dealt([days()[u][nm] for u in D_], [np.median([f(M, n) for n in U if int(n[-5:]) == u]) for u in D_]); looked += 1; print('   the price of the light against the day\'s %s beat (defined after the data): rank %+.2f on %d nights, as strong in %.4f of 20,000 shuffles' % (nm, r[0], len(D_), r[1]))
    print('\nlooked at: %d lines' % looked)
if mode == 'color':
    CUT = (.12, .14, .16, .18, .20, .22, .24, .26, .30, 1.); smooth = lambda x: np.convolve(np.pad(x, 2, 'edge'), np.ones(5) / 5, 'valid'); C11 = [n for n in CURVES if sum(len(releases(i, 'fixed')) for i, _, _ in points(n)[0])]; G4 = {'infrared': [('tank', R, T) for R in (0, 60, 120, 200, 300) for T in (60, 100, 150, 200, 300, 450)]}; looked = 0
    @functools.lru_cache(None)
    def share(i): e = energy(i)[0]; h = smooth(e[2]).clip(0); return h / np.clip(smooth(e[0]) + smooth(e[1]) + h, 1e-6, None)
    def one(n, c):
        P = points(n)[0]; y = np.concatenate([v for _, _, v in P]); V = ((y - y.mean()) ** 2).sum(); best = (float('inf'), 0.)
        for g in G4.get(n.split('_')[0], LONGTANK):
            B = floor(P, g); r = rest(B, y); x = rest(B, np.concatenate([at(through(energy(i)[0][1] * (share(i) < c), g, False), t) for i, t, _ in P])); q = x @ x; p = x @ r / q if q > 1e-9 else 0.; best = min(best, (float(((r - p * x) ** 2).sum() / V), p) if p > 0 else best)
        return best
    print('IS IT THE COLOR? The middle light counted only while the hard share of the light (5 s smooth) is under a cut; each night by itself, its best memory: share left (price). Last column: every second counted. Defined after the data'); print('   hard share, middle second outside the dips | in them'); T = {}
    for n in C11: a = np.concatenate([share(i)[~ends(i)[1]['fixed']] for i in views(n)]); b = np.concatenate([share(i)[ends(i)[1]['fixed']] for i in views(n)]); print('   %-10s %-11s %.2f [%.2f, %.2f] | %.2f [%.2f, %.2f]' % (WAVE[n.split('_')[0]], night(n), *np.quantile(a, [.5, .1, .9]), *np.quantile(b, [.5, .1, .9])))
    print('   %-22s ' % 'cut' + ' '.join('%11s' % ('%.2f' % c if c < 1 else 'none') for c in CUT))
    for n in C11: T[n] = [one(n, c) for c in CUT]; looked += len(CUT); print('   %-10s %-11s ' % (WAVE[n.split('_')[0]], night(n)) + ' '.join('%4.2f (%4.1f)' % b if np.isfinite(b[0]) else '   nothing ' for b in T[n]))
    m = [np.mean([min(T[n][k][0], 1.) for n in C11]) for k in range(len(CUT))]; k = int(np.argmin(m)); print('   one cut for every night: the best is %.2f, share left on the middle of %d curves %.3f against %.3f with every second counted; each night at its own best cut %.3f. The best cut by night: %s' % (CUT[k], len(C11), m[k], m[-1], np.mean([min(min(b[0] for b in T[n]), 1.) for n in C11]), ', '.join('%s %.2f' % (night(n), CUT[int(np.argmin([b[0] for b in T[n]]))]) for n in C11 if np.isfinite(T[n][-1][0])))); print('\nlooked at: %d lines' % looked)
WIN = {'just before the release, 25 to 10 s': (-25, -10), '6 to 60 s after': (6, 60), '60 to 300 s after': (60, 300), '300 to 600 s after': (300, 600), '6 to 600 s after': (6, 600)}
@functools.lru_cache(None)
def shots():
    None
    Q, _ = record(); L = [l.rstrip('\n').split('\t') for l in open(H + '/grs1915_split_shots.tsv') if l[:1] != '#']; W = [dict(zip(L[0], l)) for l in L[1:]]; F = {}; [F.setdefault(q['obs'], []).append(i) for i, q in enumerate(Q)]; O = []; num = lambda v: float(v) if v not in ('', 'nan', 'None') else np.nan
    def light(i, j, a, b): e = energy(i)[0]; n = e.shape[1]; return e[:, max(j + a, 0):min(j + b, n)].mean(1) if min(j + b, n) - max(j + a, 0) >= .5 * min(b - a, 150) else np.full(3, np.nan)
    @functools.lru_cache(None)
    def outside(day): E = [energy(i)[0][:, ~ends(i)[1]['fixed'] if int(q['tt']) in days() else ~deep(i)] for i, q in enumerate(Q) if int(q['tt']) == day]; E = np.concatenate(E, 1); return E.mean(1) if E.shape[1] else np.full(3, np.nan)
    def deep(i):
        q = Q[i]; k = np.zeros(q['b'] - q['a'], bool); [k.__setitem__(slice(max(int(z['t0'] - q['a']), 0), int(z['t1'] - q['a'])), True) for z in q['stretch'] if z['pitch'] < 5.5 and z['length'] >= LONG]; return k
    for w in W:
        obs, s = w['pointing'].split('@'); i = next(i for i in F[obs] for z in Q[i]['stretch'] if z['t0'] == int(s)); q = Q[i]; z = next(z for z in q['stretch'] if z['t0'] == int(s)); j = int(z['t1'] - q['a']); d = int(w['day']); a0 = max(int(z['t0'] - q['a']), 0)
        O.append(dict(id=w['pointing'], day=d, band=w['band'], shot=num(w['shot_mJy']), start=num(w['start_beat']), low=num(w['lowest_beat']), rel=num(w['release_beat']), sec=num(w['seconds']), end=w['end_seen'] == '1', silence=num(w['silence_s']), out=outside(d), dip=np.median(energy(i)[0][:, a0:j], 1), win={k: light(i, j, *v) if w['end_seen'] == '1' else np.full(3, np.nan) for k, v in WIN.items()}))
    v = curves()['infrared_51004']; u = days()[51004]
    for (obs, a), j in ((('30182-01-03-00', 0), 447), (('30182-01-03-00', 2432), 134), (('30182-01-03-00', 13760), 1)):
        i = next(i for i in F[obs] if Q[i]['a'] == a); t0 = clock(Q[i]) + j / 86400; r = [SP()['rise'](np.c_[v[:, 0] + s / 86400, v[:, 1]], t0, 'infrared', 0) for s in (0, 205)]; O.append(dict(id='%s@%d' % (obs, a + j), day=51004, band='2.2 um', shot=max(x['size'] for x in r if x), start=u['start'], low=u['start'] / (1 + u['stretch']), rel=u['release'], sec=np.nan, end=True, silence=0., out=outside(51004), dip=np.median(np.concatenate([energy(k)[0][:, ends(k)[1]['fixed']] for k in views('infrared_51004')], 1), 1), win={k: light(i, j, *w) for k, w in WIN.items()}))
    return O
if mode == 'days':
    O = shots(); c = lambda k: np.array([o[k] for o in O]); d, y, st, low, rel, sec, sil = (c(k).astype(float) for k in ('day', 'shot', 'start', 'low', 'rel', 'sec', 'silence')); size = st / low - 1; W = {k: np.array([o['win'][k] for o in O]) for k in WIN}; out, dip = c('out'), c('dip'); after = W['6 to 600 s after']; looked = 0; ir = c('band') == '2.2 um'
    whole = c('end') & (size >= .6); ledger('measured shots', [o['id'] for o in O], [o['id'] for o in O], {}); print('   %d shots on %d days, %d at 2 cm, %d at 2.2 micron (three of them of 10 July 1998, the larger of its two clocks: %s mJy). Shots of 0 mJy stay in: %d. Release in view and a stretch of .6 or more: %d on %d days. No start beat seen that day: %d' % (len(O), len(set(d)), (~ir).sum(), ir.sum(), ', '.join('%.1f' % o['shot'] for o in O if o['day'] == 51004), (y <= 0).sum(), whole.sum(), len(set(d[whole])), (~np.isfinite(size)).sum()))
    C = {'the stretch (start over lowest, less one)': size, 'the lowest beat': low, 'the start beat': st, 'the release beat': rel, 'the dip\'s seconds': sec, 'the silence after it, seconds': sil}
    for k, nm in enumerate(('soft', 'middle', 'hard')): C.update({'%s light outside the dips, all day' % nm: out[:, k], '%s light in the dip' % nm: dip[:, k], **{'%s light %s' % (nm, w): W[w][:, k] for w in WIN}})
    C.update({'all light outside the dips': out.sum(1), 'hard share outside the dips': out[:, 2] / out.sum(1), 'middle light, after less in the dip': after[:, 1] - dip[:, 1], 'middle light held back x seconds': (out[:, 1] - dip[:, 1]) * sec, 'stretch x middle light after': size * after[:, 1], 'stretch x middle light outside': size * out[:, 1]})
    U = np.array(sorted(set(d))); cut = np.r_[0, np.cumsum(np.diff(U) > 30)]; V = lambda v, k: np.array([np.median(v[k & (d == u)]) if (k & (d == u)).any() else np.nan for u in U])
    def rank(x, k):
        k = k & np.isfinite(x) & np.isfinite(y); a, b = V(x, k), V(y, k); z = np.isfinite(a) & np.isfinite(b); a, b, m = a[z], b[z], cut[z]
        if len(a) < 6: return None
        r, p = dealt(a, b); q = (a > 0) & (b > 0); M = sorted(set(m)); am, bm = (np.array([np.median(v[m == u]) for u in M]) for v in (a, b)); return r, p, np.polyfit(np.log(a[q]), np.log(b[q]), 1)[0] if q.sum() > 5 else np.nan, len(a), np.corrcoef(rankdata(am), rankdata(bm))[0, 1] if len(M) > 4 else np.nan, len(M)
    S_ = (('all shots', np.ones(len(O), bool)), ('release seen, stretch .6 or more', whole), ('2 cm', ~ir), ('2.2 micron', ir)); T = {}; print('\nWHAT THE DAY\'S SHOT GOES WITH. One vote a day (its middle shot): rank (chance, days shuffled) power, days; then the rank over moods (runs of days within 30 of each other, one vote each)\n   %-46s ' % '' + ' | '.join('%-40s' % n for n, _ in S_))
    for nm, x in C.items():
        o = []
        for s, k in S_: looked += 1; r = T[nm, s] = rank(x, k); o.append('%-40s' % ('%+.2f (%.4f) power %+.2f, %2d days; %+.2f on %d' % r if r else 'under 6 days'))
        print('   %-46s ' % nm + ' | '.join(o))
    print('\nEACH WITH THE OTHER HELD STILL (partial ranks; one vote a day, then one vote a mood = a run of days within 30 of each other; chance: the caller dealt round, 20,000 times)')
    for s, k in (('all shots', np.ones(len(O), bool)), ('release seen, stretch .6 or more', whole)):
        for w, x2 in (('middle light 6 to 600 s after', after[:, 1]), ('soft light 6 to 600 s after', after[:, 0])):
            q = k & np.isfinite(size) & np.isfinite(x2); z = lambda v: (v := rankdata(v) - (len(v) + 1) / 2) / np.sqrt((v * v).sum()); W3 = [V(size, q), V(x2, q), V(y, q)]; have = np.isfinite(W3[0]); per_mood = [np.array([np.median(v[have & (cut == m)]) for m in sorted(set(cut[have]))]) for v in W3]
            for unit, (a, b, t) in (('days', [z(v[have]) for v in W3]), ('moods', [z(v) for v in per_mood])):
                o = []
                for nm, u, v in (('stretch, that light held', a, b), ('that light, stretch held', b, a)): f = lambda u: ((r := u @ t) - (h := u @ v) * (v @ t)) / np.sqrt(np.maximum((1 - h * h) * (1 - (v @ t) ** 2), 1e-12)); r = float(f(u)); looked += 1; o.append('%s %+.2f (%.4f)' % (nm, r, np.mean(np.abs(f(u[deals(len(u))])) >= abs(r) - 1e-9)))
                print('   %-34s %-30s %2d %-6s ' % (s, w, len(a), unit) + ' | '.join(o))
    print('\nTWO CALLERS TOGETHER, logs, the day\'s middle shot foretold from the other days (each day left out in turn): how far off, times'); K = np.isfinite(size) & np.isfinite(after[:, 1]) & (size > 0) & (y > 0)
    for s, k in (('all shots', K), ('release seen, stretch .6 or more', K & whole), ('all shots but 10 July 1998', K & (d != 51004))):
        a = np.log(V(y, k)); z = np.isfinite(a); D2 = {'the stretch': [V(size, k)], 'middle light after': [V(after[:, 1], k)], 'soft light after': [V(after[:, 0], k)], 'middle light outside': [V(out[:, 1], k)], 'stretch and middle light after': [V(size, k), V(after[:, 1], k)], 'stretch and middle light outside': [V(size, k), V(out[:, 1], k)], 'nothing (the middle day)': []}; o = []
        for nm, xs in D2.items():
            X = np.column_stack([np.ones(z.sum())] + [np.log(x[z]) for x in xs]); w = a[z]; e = []; looked += 1
            for i in range(len(w)): q = np.arange(len(w)) != i; e.append(w[i] - X[i] @ np.linalg.lstsq(X[q], w[q], rcond=None)[0])
            p = np.linalg.lstsq(X, w, rcond=None)[0]; o.append('%s x%.2f%s' % (nm, np.exp(np.sqrt(np.mean(np.square(e)))), ' (powers %s)' % ', '.join('%+.2f' % v for v in p[1:]) if xs else ''))
        print('   %-34s %2d days: ' % (s, z.sum()) + ' | '.join(o))
    print('\nINSIDE A DAY (mJy against the day\'s own middle, so a shot of 0 stays in): share the shot gains for each share the caller gains, 1 = in step; days with two shots or more');
    for s, k in (('all shots', np.ones(len(O), bool)), ('release seen, stretch .6 or more', whole)):
        o = []
        for nm, x in (('stretch', size), ('middle light 6 to 600 s after', after[:, 1]), ('soft light 6 to 600 s after', after[:, 0]), ('the dip\'s seconds', sec), ('the lowest beat', low)):
            q = k & np.isfinite(x); D3 = [u for u in U if (q & (d == u)).sum() > 1 and np.ptp(x[q & (d == u)]) > 0]; a = np.concatenate([(x[q & (d == u)] - np.mean(x[q & (d == u)])) / np.mean(x[q & (d == u)]) for u in D3]); b = np.concatenate([(y[q & (d == u)] - np.mean(y[q & (d == u)])) / max(np.mean(y[q & (d == u)]), 1) for u in D3]); m = (a * b).sum() / (a * a).sum(); e = np.sqrt(((b - m * a) ** 2).sum() / max(len(a) - len(D3) - 1, 1) / (a * a).sum()); looked += 1; o.append('%s %+.2f +- %.2f (%d shots, %d days)' % (nm, m, e, len(a), len(D3)))
        print('   %-34s ' % s + ' | '.join(o))
    print('\nEVERY DAY\n   day    color     shots  mJy   stretch  start  release  silence | middle light: outside, in the dip, before, 6 to 600 s after')
    for u in U: k = d == u; print('   %s %-11s %-7s %2d %6.1f   %5.2f   %5.2f   %5.2f   %5.0f s | %5.1f %5.1f %5.1f %5.1f' % (int(u), date(u), '2.2 um' if ir[k].any() else '2 cm', k.sum(), np.median(y[k]), *(np.nanmedian(v[k]) if np.isfinite(v[k]).any() else np.nan for v in (size, st, rel, sil)), np.median(out[k, 1]), np.median(dip[k, 1]), *(np.nanmedian(v[k, 1]) if np.isfinite(v[k, 1]).any() else np.nan for v in (W['just before the release, 25 to 10 s'], after))))
    print('\nlooked at: %d lines' % looked)

KIND = {'release': ('each release by its stretch', 'each release, 5.5 line'), 'light': ('middle light', 'soft light', 'hard light'), 'swings': ('each swing alike',)}
USUAL = {'infrared': {'release': ('tank', 240, 450, 120), 'light': ('tank', 120, 100, 0), 'swings': ('tank', 60, 200, 0)}, 'radio': {'release': ('tank', 400, 1000, 600), 'light': ('tank', 240, 300, 400), 'swings': ('tank', 120, 200, 400)}}
def many(s, Y):
    None
    V = ((Y - Y.mean(0)) ** 2).sum(0); L = np.full(s.X.shape[:2] + (Y.shape[1],), np.inf); p_ = np.zeros(L.shape); base = np.full(Y.shape[1], np.inf)
    for q in s.grid: B = s.B[q]; x = s.columns(q); x = x - (x @ B) @ B.T; R = Y - B @ (B.T @ Y); a = (x * x).sum(2)[:, :, None]; p = np.where(a > 1e-9, (x @ R) / np.maximum(a, 1e-9), 0.); l = np.where(p > 0, ((R * R).sum(0) - p * p * a) / V, np.inf); b = l < L; L[b] = l[b]; p_[b] = p[b]; base = np.minimum(base, (R * R).sum(0) / V)
    return L, p_, base
def planted(a):
    n, turns, worlds = a; s = Night(n, turns, 11); L, K, p = s.alone(); g = np.random.default_rng([77, int(n[-5:])]); m = len(s.y); c = int(np.argmin(L[0])); q = s.grid[K[0, c]]; B = s.B[q]; x = s.columns(q)[0, c] * p[0, c]; left = rest(B, s.y - x); ground = s.y - x - left; loud = np.std(rest(B, x)); k0 = min(s.grid, key=lambda z: float((rest(s.B[z], s.y) ** 2).sum())); bare = rest(s.B[k0], s.y)
    def moved(r): k = int(g.integers(max(m // 8, 2), m - max(m // 8, 2))); return np.roll(r[::-1] if g.random() < .5 else r, k)
    Y, T = [], []
    for kind, names in KIND.items():
        j = WHO.index(names[0]); own = np.isfinite(L[0, j]) and L[0, j] < s.base - .02; z = s.grid[K[0, j]] if own else USUAL[n.split('_')[0][:5].replace('infra', 'infrared')][kind]; x = s.columns(z)[0, j]; d = np.std(rest(B, x))
        if d < 1e-9: T.append((kind, 0, 0., z)); continue
        T.append((kind, len(Y), loud / d, z)); Y += [ground + x * loud / d + moved(left) for _ in range(worlds)]
    T.append(('nothing', len(Y), 0., None)); Y += [s.y - bare + moved(bare) for _ in range(worlds)]; M, P, base = many(s, np.array(Y).T); first = lambda l, b: {k: np.minimum(l[WHO.index(v[0])], b) for k, v in KIND.items()}; o = dict(n=n, best=WHO[c], left=float(L[0, c]), rows=[], hole={k: float(v) for k, v in first(L[0], s.base).items()}, made={})
    for kind, at_, price, z in T:
        if not price and kind != 'nothing': o['rows'].append((kind, None)); continue
        w = slice(at_, at_ + worlds); l = M[:, :, w]; o['made'][kind] = first(l[0], base[w]); ch = (l[1:] <= l[:1] + 1e-12).mean(0); r = {}
        for k2, names in KIND.items(): j = [WHO.index(v) for v in names]; r[k2] = (float((ch[j[0]] <= .05).mean()), float((l[0, j[0]] <= np.min([l[0, WHO.index(v[0])] for v in KIND.values()], 0) + 1e-12).mean()))
        o['rows'].append((kind, r, np.quantile(P[0, WHO.index(KIND[kind][0]), w] / price, [.1, .5, .9]) if price else None, z))
    return o
if mode == 'plant':
    TURNS, WORLDS = 100, 100; looked = 0; print('PLANTS, NIGHT BY NIGHT: %d worlds a caller, %d turns each. For each caller planted: how often each kind STANDS (turned ones do as well in 5 of 100 or fewer) / how often it LEAVES THE LEAST, in 100; and the price that comes back over the one planted, middle [10, 90]' % (WORLDS, TURNS)); C = {}
    with mp.get_context('fork').Pool(CORES) as pool: R_ = {o['n']: o for o in pool.imap_unordered(planted, [(n, TURNS, WORLDS) for n in sorted(CURVES, key=lambda n: -len(points(n)[0]))])}
    for n in CURVES:
        o = R_[n]; print('   %-10s %-11s (as loud as %s, which leaves %.2f)' % (WAVE[n.split('_')[0]], night(n), o['best'], o['left']))
        for row in o['rows']:
            if row[1] is None: print('      planted %-8s none in view that night' % row[0]); continue
            looked += 1; C.setdefault(row[0], []).append((n, row[1])); print('      planted %-8s ' % row[0] + ' | '.join('%s %3.0f / %3.0f' % (k, 100 * v[0], 100 * v[1]) for k, v in row[1].items()) + ('  | price x%.2f [%.2f, %.2f], %s' % (row[2][1], row[2][0], row[2][2], tell(row[3])) if row[2] is not None else ''))
    print('\nALL NIGHTS WITH A RELEASE IN VIEW, one vote a curve: stands / leaves the least, in 100')
    for k, v in C.items(): v = [r for n, r in v if sum(len(releases(i, 'fixed')) for i, _, _ in points(n)[0])]; print('   planted %-8s (%2d curves) ' % (k, len(v)) + ' | '.join('%s %3.0f / %3.0f' % (z, 100 * np.mean([r[z][0] for r in v]), 100 * np.mean([r[z][1] for r in v])) for z in KIND))
    print('\nWHO MADE IT, NIGHT BY NIGHT. Gap = share left by one caller less share left by the other (over 0: the second one leads). Beside it, how often a night made by the losing caller shows a gap that wide, and how often one made by the leading caller shows no more than that, in 100. A maker is named when the first is 5 or less and the second is not; both 5 or less = neither alone; else cannot tell')
    pair_ = (('release', 'light'), ('light', 'swings'), ('release', 'swings')); say = {}; O = shots(); mid = lambda u, f: float(np.nanmedian([f(o) for o in O if o['day'] == u])); FEAT = {'the silence after it, s': lambda o: o['silence'], 'stretch': lambda o: o['start'] / o['low'] - 1, 'dip seconds': lambda o: o['sec'], 'release beat': lambda o: o['rel'], 'start beat': lambda o: o['start'], 'hard light 6 to 60 s after over in the dip': lambda o: o['win']['6 to 60 s after'][2] / o['dip'][2], 'soft light 60 to 300 s after': lambda o: o['win']['60 to 300 s after'][0], 'hard share outside the dips': lambda o: o['out'][2] / o['out'].sum(), 'middle light outside the dips': lambda o: o['out'][1]}
    for n in CURVES:
        o = R_[n]; h, m = o['hole'], o['made']; t = []
        for a, b in pair_:
            if a not in m or b not in m: t.append('%-44s' % 'no release in view'); continue
            G = h[b] - h[a]; pb, pa = float(np.mean(m[b][b] - m[b][a] >= G - 1e-12)), float(np.mean(m[a][b] - m[a][a] <= G + 1e-12)); w = a if pb <= .05 < pa else b if pa <= .05 < pb else 'neither alone' if max(pa, pb) <= .05 else 'cannot tell'; say[n, a, b] = (G, w); looked += 1; t.append('%-44s' % ('%s-%s %+.2f (%s-made %3.0f, %s-made %3.0f) %s' % (b[:5], a[:5], G, b[:5], 100 * pb, a[:5], 100 * pa, w.upper())))
        print('   %-10s %-11s ' % (WAVE[n.split('_')[0]], night(n)) + ' | '.join(t))
    print('\nWHAT SETS THE MAKER? (defined after the data.) The gap light less release, one vote a night (middle of its curves), against nine things of the night\'s own'); Z = sorted({int(n[-5:]) for n, a, b in say if (a, b) == pair_[0]}); G = [float(np.median([v[0] for (n, a, b), v in say.items() if int(n[-5:]) == u and (a, b) == pair_[0]])) for u in Z]
    print('   %-46s ' % 'night, by the gap' + ' '.join('%11s' % date(u) for _, u in sorted(zip(G, Z)))); print('   %-46s ' % 'gap, light less release' + ' '.join('%+11.2f' % v for v, _ in sorted(zip(G, Z)))); print('   %-46s ' % 'maker, by the plants' + ' '.join('%11s' % '/'.join(sorted({v[1] for (n, a, b), v in say.items() if int(n[-5:]) == u and (a, b) == pair_[0]}))[:11] for _, u in sorted(zip(G, Z))))
    for k, f in FEAT.items(): x = [mid(u, f) for u in Z]; q = [i for i in range(len(Z)) if np.isfinite(x[i])]; r = dealt([x[i] for i in q], [G[i] for i in q]); looked += 1; print('   %-46s ' % k + ' '.join('%11.3g' % mid(u, f) for _, u in sorted(zip(G, Z))) + ' | rank %+.2f (%.4f)' % r)
    O = shots(); d = np.array([o['day'] for o in O]); y, st, low = (np.array([o[k] for o in O], float) for k in ('shot', 'start', 'low')); size = st / low - 1; aft = np.array([o['win']['6 to 600 s after'][1] for o in O]); g = np.random.default_rng(12); print('\nPLANTS, DAY TO DAY: shots made from one caller with the hole\'s own power and scatter, %d worlds; how often each has the higher rank, and how often each reads firm (5 in 100)' % 4000)
    for nm, k in (('all shots', np.ones(len(O), bool)), ('release seen, stretch .6 or more', np.array([o['end'] for o in O]) & (size >= .6))):
        k = k & np.isfinite(size) & np.isfinite(aft) & (size > 0) & (y > 0); U = sorted(set(d[k])); A, B, Y = (np.log([np.median(v[k & (d == u)]) for u in U]) for v in (size, aft, y)); N = len(U); r2 = lambda x, Z: np.array([np.corrcoef(rankdata(x), rankdata(z))[0, 1] for z in Z]); f0 = np.quantile(np.abs(r2(A, [g.permutation(Y) for _ in range(4000)])), .95); looked += 1
        print('   %-34s %d days; stretch and light after go together at rank %+.2f; the hole: stretch %+.2f, light %+.2f; firm from %.2f' % (nm, N, r2(A, [B])[0], r2(A, [Y])[0], r2(B, [Y])[0], f0))
        for what, X in (('the stretch', [A]), ('the light after', [B]), ('both', [A, B]), ('neither', [])):
            M = np.column_stack([np.ones(N)] + X); p = np.linalg.lstsq(M, Y, rcond=None)[0]; e = Y - M @ p; e = e * np.sqrt(N / max(N - M.shape[1], 1)); W = [M @ p + g.choice(e, N) for _ in range(4000)]; a, b = r2(A, W), r2(B, W); looked += 1; ha, hb = r2(A, [Y])[0], r2(B, [Y])[0]; print('      planted %-16s stretch higher %3.0f, light higher %3.0f | firm: stretch %3.0f, light %3.0f, BOTH %3.0f | the weaker of the two as strong as the hole\'s weaker one (%+.2f) %5.1f' % (what, 100 * np.mean(a > b), 100 * np.mean(b > a), 100 * np.mean(a >= f0), 100 * np.mean(b >= f0), 100 * np.mean((a >= f0) & (b >= f0)), min(ha, hb), 100 * np.mean(np.minimum(a, b) >= min(ha, hb))))
    print('\nlooked at: %d lines' % looked)
