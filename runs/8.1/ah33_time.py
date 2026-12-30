# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

None
import os, sys
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS', 'MKL_NUM_THREADS'): os.environ[_k] = '4'
import hashlib, json, re
import numpy as np
from scipy.signal import lfilter
H = os.path.dirname(os.path.abspath(__file__)); RAW = H + '/raw/ah33_time/'
for _n in ('/AH33_TIME_RULE', '/AH33_TIME_RULE_2'): assert hashlib.sha256(open(H + _n + '.md', 'rb').read()).hexdigest() in open(H + _n + '.sha256').read(), 'rule does not match its seal'
COV = {'__file__': H + '/h2/coverage.py', '__name__': 'x'}; exec(open(H + '/h2/coverage.py').read(), COV)
SELF = [H + '/ah33_time.py', H + '/ah33_time_widen.json', RAW + 'bat/MAXIJ1820p070.lc.txt', RAW + 'j1820_points.tsv', RAW + 'ami_epochs.txt']
FLIP, END, ZERO = 58303.5, 58380.0, 58188.0
ERR = .0217
LAG = np.arange(-20, 20.01, .5); G0, DT = 58100., .25; GRID = np.arange(G0, 58560, DT)

def curve(t, r):
    m = np.array([r[np.abs(t - a) <= 1.5].mean() for a in t]); return np.concatenate([[G0 - 100, ZERO], t]), np.concatenate([[0, 0], m])
def bat():
    D = np.array([[float(v) for v in l.split()[:8]] for l in open(RAW + 'bat/MAXIJ1820p070.lc.txt') if l.strip() and l[0] != '#']); k = (D[:, 7] == 0) & (D[:, 0] < 58540)
    return D[k, 0] + .5, D[k, 1], D[k, 2]
def points(*sets):
    P = [l.split('\t') for l in open(RAW + 'j1820_points.tsv').read().split('\n')[1:] if l]; P = sorted((float(b), 10 ** float(c)) for a, b, c in P if a in sets); return np.array(P).T
def xray(name):
    if name == 'BAT': t, r, e = bat()
    else: t, r = points('XRT_WT', 'XRT_PC'); k = t < 58540; t, r = t[k], r[k]; e = .03 * r
    return t, r, e
def last_day():
    t, r, e = bat(); ok = [a for a in t if END <= a <= 58460 and r[np.abs(t - a) <= 2.1].mean() > 5 * np.sqrt((e[np.abs(t - a) <= 2.1] ** 2).sum()) / (np.abs(t - a) <= 2.1).sum()]; return max(ok)
EP = np.loadtxt(RAW + 'ami_epochs.txt')
def window(name):
    a, b = (EP[0], FLIP) if 'RISE' in name else (EP[EP >= END][0], last_day())
    if 'late' in name: a += 15 if 'RISE' in name else 5
    return (EP >= a) & (EP < b)
def smear(X, s):
    if s == 0: return X, 0.
    q = np.exp(-DT / s); return lfilter([1 - q], [1, -q], X, axis=-1), DT * q / (1 - q)
def at(X, t):
    u = np.clip((t - G0) / DT, 0, len(GRID) - 1.001); i = u.astype(int); f = u - i
    return X[i] * (1 - f) + X[i + 1] * f if X.ndim == 1 else np.take_along_axis(X, i, 1) * (1 - f) + np.take_along_axis(X, i + 1, 1) * f

class Track:
    P, F, S = (.4, .7, 1., 1.4), (.01, .1, .4), (0, 3, 8)
    def __init__(o, te, xt, xr):
        o.te = te; X = np.interp(GRID, xt, xr); M = []; o.par = []
        for L in LAG:
            for s in o.S:
                Y, d = smear(X, s); v = np.clip(at(Y, te - (L - d)), 0, None)
                for p in o.P:
                    m = np.median(np.clip(at(X, te), 0, None) ** p)
                    for f in o.F: M.append(np.log10(v ** p + f * m)); o.par.append((L, s, p, f))
        o.M = np.array(M); D = np.abs(te[:, None] - te); o.K = []; N = len(te)
        for sg in (.03, .07, .15, .3):
            for tau in (2, 8, 30, 100):
                for j in (0, .05):
                    C = np.linalg.cholesky(sg ** 2 * np.exp(-D / tau) + np.eye(N) * (ERR ** 2 + j ** 2)); W = np.linalg.inv(C); u = W.sum(1); n = np.sqrt(u @ u); u = u / n; A = W - np.outer(u, u @ W); AM = o.M @ A.T
                    o.K.append((A, AM, (AM ** 2).sum(1), 2 * np.log(np.diag(C)).sum() + 2 * np.log(n), (sg, tau, j)))
    def post(o, y, best=False):
        y = np.atleast_2d(y); T = np.full((len(y), len(LAG)), -np.inf); B = [(-np.inf, None, None)] * len(y)
        for A, AM, a2, c, k in o.K:
            z = y @ A.T; l = -.5 * (c + (z ** 2).sum(1)[:, None] + a2 - 2 * z @ AM.T)
            if best:
                for i in range(len(y)):
                    j = l[i].argmax()
                    if l[i, j] > B[i][0]: B[i] = (l[i, j], j, k)
            l = l.reshape(len(y), len(LAG), -1); h = l.max(2, keepdims=True); T = np.logaddexp(T, h[..., 0] + np.log(np.exp(l - h).sum(2)))
        return (T, B) if best else T
def quant(T, w=1., q=(.5, .025, .975)):
    p = np.exp((T - T.max(-1, keepdims=True)) / w); c = np.concatenate([np.zeros(p.shape[:-1] + (1,)), np.cumsum((p[..., 1:] + p[..., :-1]) / 2, -1)], -1); c /= c[..., -1:]
    return np.array([[np.interp(a, ci, LAG) for a in q] for ci in np.atleast_2d(c)])

def centroid(r):
    i = r.argmax(1); n = r.shape[1]; low = r < .8 * r.max(1)[:, None]; J = np.arange(n)
    a = np.where(low & (J < i[:, None]), J, -1).max(1) + 1; b = np.where(low & (J > i[:, None]), J, n).min(1) - 1; k = (J >= a[:, None]) & (J <= b[:, None]) & (r.max(1)[:, None] > 0)
    s = (k * r).sum(1); return np.where(s > 0, (k * r * LAG).sum(1) / np.where(s > 0, s, 1), np.nan), r.max(1)
def corr(Y, X, w):
    n = w.sum(); sx, sy = X @ w, Y @ w; c = (Y * w) @ X.T / n - np.outer(sy, sx) / n ** 2; vx = (X ** 2) @ w / n - (sx / n) ** 2; vy = (Y ** 2) @ w / n - (sy / n) ** 2; return c / np.sqrt(np.clip(vx, 1e-300, None) * np.clip(vy, 1e-300, None)[:, None])
class Iccf:
    def __init__(o, te, x, draws=300, seed=0):
        o.te = te; t, r, e = x; o.g = np.random.default_rng([seed, 77]); T = te - LAG[:, None]; o.X = at(np.interp(GRID, *curve(t, r)), T); o.D = []
        for _ in range(draws): w = (np.bincount(o.g.integers(0, len(te), len(te)), minlength=len(te)) > 0).astype(float); o.D.append((w, at(np.interp(GRID, *curve(t, r + e * o.g.normal(size=len(r)))), T)))
    def peak(o, R): return centroid(corr(np.atleast_2d(R), o.X, np.ones(len(o.te))))
    def draws(o, R): R = np.atleast_2d(R); return np.array([centroid(corr(R * (1 + .05 * o.g.normal(size=R.shape)), X, w))[0] for w, X in o.D]).T
def quant2(D, w=1.):
    q = np.nanpercentile(D, [50, 2.5, 97.5], axis=1).T; return np.stack([q[:, 0], q[:, 0] - w * (q[:, 0] - q[:, 1]), q[:, 0] + w * (q[:, 2] - q[:, 0])], 1)

def plant(te, x, fam, n, g, lag=None):
    t, r, e = x; k = t < 58500; t, r, e = t[k], r[k], e[k]; Z = np.eye(len(t)); c0 = curve(t, r); B = np.array([np.interp(GRID, c0[0], np.concatenate([[0, 0], z])) for z in Z])
    m = np.interp(t, *c0); X = np.clip((m + e * g.normal(size=(n, len(t)))) @ B, 0, None); L = g.uniform(-12, 12, n) if lag is None else np.full(n, float(lag)); S = np.empty((n, len(te))); w = g.integers(0, 4, n)
    for j, s in enumerate((1, 2, 4, 8)):
        i = np.ones(n, bool) if fam != 'smeared' and j == 0 else w == j if fam == 'smeared' else np.zeros(n, bool)
        if i.any(): Y, d = smear(X[i], s if fam == 'smeared' else 0); S[i] = at(Y, te - (L[i] - d)[:, None])
    S = np.clip(S, 0, None) ** g.uniform(.4, 1.4, n)[:, None]; m = np.median(S, 1)[:, None]; m = np.where(m > 0, m, S.max(1)[:, None] + 1e-30); S = S / m + (g.uniform(.01, .3, n)[:, None] if fam == 'flares' else .01)
    if fam == 'flares':
        for j in range(3):
            on = g.random(n) < .5; t0 = g.uniform(te[0] - 3, te[-1], n)[:, None]; u = te - t0; S = S + on[:, None] * g.uniform(.3, 2, n)[:, None] * np.where(u >= 0, np.exp(-np.clip(u, 0, None) / g.uniform(1, 6, n)[:, None]), 0)
    return 10 ** (np.log10(S) + drift(te, g.uniform(.03, .15, n), np.exp(g.uniform(np.log(2), np.log(40), n)), g) + ERR * g.normal(size=S.shape)), L
def drift(te, sg, tau, g):
    n = len(sg); Y = np.empty((n, len(te))); Y[:, 0] = sg * g.normal(size=n)
    for i in range(1, len(te)): f = np.exp(-(te[i] - te[i - 1]) / tau); Y[:, i] = Y[:, i - 1] * f + sg * np.sqrt(1 - f * f) * g.normal(size=n)
    return Y

READERS = [(w, x, r) for w in ('RISE', 'RETURN') for w, x, r in ((w, 'BAT', 'track'), (w, 'BAT', 'iccf'), (w, 'XRT', 'track'), (w + ' late', 'BAT', 'track'))]
name = lambda R: 'ah33time-%s-%s-%s' % (R[0].replace(' ', '-'), R[1], R[2])
def build(R): x = xray(R[1]); te = EP[window(R[0])]; return (Track(te, *curve(x[0], x[1])) if R[2] == 'track' else Iccf(te, x)), x, te
def measure(o, R, x, te, fam, n, seed, lag=None):
    g = np.random.default_rng([seed, READERS.index(R), ('shift', 'smeared', 'flares').index(fam), 0 if lag is None else 1 + int(lag)]); Y, L = plant(te, x, fam, n, g, lag)
    return (o.post(np.log10(Y)) if R[2] == 'track' else o.draws(Y)), L
ask = lambda R, Z, w: quant(Z, w) if R[2] == 'track' else quant2(Z, w)
WIDE = (1, 1.5, 2, 3, 4); FAM = ('shift', 'smeared', 'flares'); N = 2000
def practice(sel):
    J = json.load(open(SELF[1])) if os.path.exists(SELF[1]) else {}
    for R in sel:
        o, x, te = build(R); Z = [(f, s, *measure(o, R, x, te, f, N, s)) for f in FAM for s in (21, 22)]; J[name(R)] = None; row = []
        for w in WIDE:
            c = [((ask(R, z, w)[:, 1] <= L) & (L <= ask(R, z, w)[:, 2])).sum() for _, _, z, L in Z]; row.append('x%g %.3f' % (w, min(c) / N))
            if all(COV['verdict'](k, N, .95) == 'PASS' for k in c): J[name(R)] = w; break
        print('%-28s epochs %2d | lowest practice coverage by widening: %s -> %s' % (name(R), len(te), ', '.join(row), J[name(R)] or 'NONE PASSES'), flush=True)
    J0 = json.load(open(SELF[1])) if os.path.exists(SELF[1]) else {}; J0.update({name(R): J[name(R)] for R in sel}); json.dump(J0, open(SELF[1], 'w'), indent=1, sort_keys=True)
def cover(sel):
    J = json.load(open(SELF[1]))
    for R in sel:
        w = J[name(R)]
        if w is None: print('%-28s no widening passed practice: not scored' % name(R)); continue
        o, x, te = build(R); low = []; width = []; label = '%s plants, lags -12 to 12 d, %d epochs, widening x%g'
        COV['plan'](name(R), SELF, [(label % (f, len(te), w), s) for f in FAM for s in (3, 4)], 'ah33_time_cover_out.txt')
        for f in FAM:
            for s in (3, 4):
                z, L = measure(o, R, x, te, f, N, s); q = ask(R, z, w); ok = (q[:, 1] <= L) & (L <= q[:, 2]); k = int(ok.sum()); width.append(np.median(q[:, 2] - q[:, 1])); low.append((k / N, f, s))
                COV['record'](name(R), SELF, .95, label % (f, len(te), w), k, N, s, 'ah33_time_cover_out.txt')
                for a, b in ((-12, -4), (-4, 4), (4, 12)):
                    i = (L >= a) & (L < b); kb = int(ok[i].sum())
                    if COV['wilson'](kb, int(i.sum()))[1] < .90: COV['record'](name(R), SELF, .95, '%s plants, true lag %d to %d d' % (f, a, b), kb, int(i.sum()), s, 'ah33_time_cover_out.txt', cell='lag %d to %d' % (a, b)); low.append((kb / i.sum(), f + ' lag %d..%d' % (a, b), s))
        say = []
        for lag in (0, 3, 8):
            c = [ask(R, measure(o, R, x, te, f, 300, 5, lag)[0], w) for f in FAM]; c = np.concatenate(c); say.append('true %d d: AFTER %.2f, BEFORE %.2f' % (lag, (c[:, 1] > 0).mean(), (c[:, 2] < 0).mean()))
        print('%-28s widening x%g | lowest coverage %.3f (%s, seed %d) | proven %s | middle width %.1f d | %s' % (name(R), w, *min(low), COV['proven'](name(R), SELF), np.median(width), '; '.join(say)), flush=True)

side = lambda m, l, h: 'AFTER' if l > 0 else 'BEFORE' if h < 0 else 'CONSISTENT' if l >= -1 and h <= 1 else 'CANNOT_TELL'
def read(radio, tag=''):
    J = json.load(open(SELF[1])); lr = dict(zip(np.round(radio[0], 4), radio[1])); R_ = np.array([lr[a] for a in np.round(EP, 4)]); POST = {}
    for W in ('RISE', 'RETURN'):
        V = []; print('== %s%s: %d radio epochs, MJD %.1f to %.1f' % (tag, W, window(W).sum(), EP[window(W)][0], EP[window(W)][-1]))
        for R in [r for r in READERS if r[0].split()[0] == W]:
            w = J.get(name(R)); o, x, te = build(R); y = R_[window(R[0])]; ok = w is not None and COV['proven'](name(R), SELF)
            if R[2] == 'track': T, B = o.post(np.log10(y), best=True); q = quant(T, w or 1)[0]; edge = np.exp(T[0] - T.max())[[0, 1, 2, -3, -2, -1]].sum() / np.exp(T[0] - T.max()).sum() > .05; extra = 'best track: power %.1f, floor %.2f, smear %d d' % tuple(o.par[B[0][1]][i] for i in (2, 3, 1))
            else: D = Iccf(te, x, 2000, 1).draws(y); q = quant2(D, w or 1)[0]; c, rm = o.peak(y); edge = abs(c[0]) > 18; extra = 'peak correlation %.2f' % rm[0]
            v = 'unreadable, runs off the lag range' if edge else side(*q); V.append(v if ok else 'unproven')
            print('  %-28s lag %+5.1f d %s -> %s | %s' % (' '.join(R), q[0], '[%+.1f, %+.1f]' % (q[1], q[2]) if ok else 'interval not proven', v if ok else 'no call', extra))
            if R == (W, 'BAT', 'track'): POST[W] = (T[0], w or 1, ok); main = (o, B[0], y, te)
            if R[2] == 'iccf':
                for s in (1, 2):
                    g = np.random.default_rng([s, 9]); z = np.log10(y); best = max((-np.log(np.diag(C)).sum() - .5 * (np.linalg.solve(C, z - z.mean()) ** 2).sum(), sg, tau) for sg in (.1, .2, .4, .8) for tau in (5, 15, 50, 150) for C in [np.linalg.cholesky(sg ** 2 * np.exp(-np.abs(te[:, None] - te) / tau) + ERR ** 2 * np.eye(len(te)))])
                    c = o.peak(10 ** (drift(te, np.full(2000, best[1]), np.full(2000, float(best[2])), g) + ERR * g.normal(size=(2000, len(te)))))[1]; print('      chance: unlinked drifting curves (width %.1f, time %d d) reach that correlation in %.3f of 2,000 draws, seed %d' % (best[1], best[2], (c >= rm[0]).mean(), s))
        good = [v for v in V if not v.startswith('un')]; print('  CALL %s: %s' % (W, 'none, main ruler ' + V[0] if V[0].startswith('un') else good[0] if len(set(good)) == 1 else 'CANNOT_TELL (choices disagree: %s)' % ', '.join(V)), '| choices voting: %d of 4' % len(good))
        o, (l, j, k), y, te = main; d = np.log10(y) - o.M[j]; d -= np.median(d); s = 1.4826 * np.median(np.abs(d)); far = np.abs(d) > 3 * s
        print('  width of the track x%.2f | off the track by more than 3 widths, kept: %s' % (10 ** s, ', '.join('MJD %.2f x%.2f' % (a, 10 ** b) for a, b in zip(te[far], d[far])) or 'none'))
        if far.any(): x = xray('BAT'); q = quant(Track(te[~far], *curve(x[0], x[1])).post(np.log10(y[~far])), J.get(name((W, 'BAT', 'track'))) or 1)[0]; print('  without those %d: lag %+.1f d (middle value only, this set of epochs has no coverage run)' % (far.sum(), q[0]))
    g = np.random.default_rng(1); S = [np.interp(g.random(400000), np.linspace(0, 1, 2001), quant(T, w, np.linspace(0, 1, 2001))[0]) for T, w, _ in (POST['RISE'], POST['RETURN'])]; D = S[1] - S[0]; q = np.percentile(D, [50, 2.5, 97.5])
    print('ONE DELAY OR TWO: RETURN minus RISE %+.1f d %s' % (q[0], '[%+.1f, %+.1f] -> %s' % (q[1], q[2], 'DIFFERENT' if q[1] > 0 or q[2] < 0 else 'CANNOT_TELL') if POST['RISE'][2] and POST['RETURN'][2] else 'interval not proven'))
    t, r, e = bat(); m = (EP >= FLIP) & (EP < END); i = np.argmax(R_[m]); h = np.interp(FLIP, t, r) / 2; k = (t > FLIP) & (r < h)
    print('BETWEEN THE STRETCHES, described: brightest radio day MJD %.2f, x%.1f the epoch before; the X-ray fell through half its height on MJD %.1f' % (EP[m][i], R_[m][i] / R_[np.where(m)[0][i] - 1], t[k][0]))
    t, v = points('AMI_LIMIT'); print('UPPER LIMITS kept apart: %s' % ', '.join('MJD %.1f' % a for a in t[t < 58460]))
def printed():
    s = open(RAW + '2507.11303/src/J1820_full_outburst.tex', encoding='latin-1').read(); i = s.index('Arcminute Microkelvin Imager Large Array observations of'); b = s[i:s.index('\\end{tabular}', i)]; out = []
    for l in b.split('\\\\'):
        c = [z.strip() for z in l.split('&')]; m = [re.search(r'\b5[89]\d{3}\.\d+', z) for z in c]
        if any(m): out.append((float([z for z in m if z][0][0]), c[-1]))
    return out
if __name__ == '__main__':
    A = sys.argv[1:]; mode = A[0] if A else 'read'; sel = [READERS[int(i)] for i in A[1:]] or READERS
    if mode == 'practice': practice(sel)
    if mode == 'cover': cover(sel)
    if mode == 'dry':
        x = xray('BAT'); g = np.random.default_rng(99); Y = np.ones(len(EP));
        for W, L in (('RISE', 2), ('RETURN', 6)): k = window(W); Y[k] = plant(EP[k], x, 'shift', 1, g, L)[0][0]
        print('DRY RUN on planted radio, true lags 2 and 6 days'); read((EP, Y), 'planted ')
    if mode == 'known':
        d = RAW + 'mad/'; X = np.loadtxt(d + 'corona_58380_1sigma.txt', usecols=(0, 1, 2)); R = np.loadtxt(d + 'radio_58380_296.txt', usecols=(0, 1, 2)); J = json.load(open(SELF[1])); x = (X[:, 0], X[:, 1], X[:, 2]); te, y = R[:, 0], R[:, 1]
        print('their files: %d X-ray days MJD %.1f to %.1f, %d radio epochs MJD %.1f to %.1f' % (len(X), X[0, 0], X[-1, 0], len(R), te[0], te[-1]))
        q = quant(Track(te, *curve(x[0], x[1])).post(np.log10(y)), J[name(READERS[4])] or 1)[0]; print('track fit: lag %+.1f d [%+.1f, %+.1f]' % tuple(q)); q = quant2(Iccf(te, x, 2000, 1).draws(y), J[name(READERS[5])] or 1)[0]; print('cross-correlation: lag %+.1f d [%+.1f, %+.1f]' % tuple(q))
    if mode == 'read':
        t, v = points('AMI'); P = printed(); c = []
        for a, f in P:
            i = np.abs(t - a).argmin(); m = re.search(r'[\d.]+', f); c.append(v[i] / float(m[0])) if m and abs(t[i] - a) < .02 else None
        print('figure against the paper\'s printed AMI rows: %d rows matched, value over flux constant to x%.3f' % (len(c), max(c) / min(c)) if c else 'no printed rows matched'); read((t, v))
