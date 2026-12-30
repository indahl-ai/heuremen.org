# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

None
import os, sys
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS', 'MKL_NUM_THREADS'): os.environ[_k] = '1'
import csv, gzip, json
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from astropy.io import fits
from scipy.interpolate import CubicSpline
H = os.path.dirname(os.path.abspath(__file__)); mode = (sys.argv[1:] or ['read'])[0]; COV = {'__file__': H + '/h2/coverage.py', '__name__': 'x'}; exec(open(H + '/h2/coverage.py').read(), COV)
LC = H + '/raw/ah35/xte/mllc_GX339-4.fits.gz'; SET = H + '/ah37_gxwait2_set.json'; BT = H + '/raw/ah37/more/beat.tsv'; SELF = [H + '/ah37_gxwait2.py', SET, LC, H + '/ah33.py', BT, H + '/raw/ah33/1211.1600.src']; OUT = 'ah37_gxwait2_cover_out.txt'
_s = open(H + '/ah33.py').read(); _T = {'__file__': H + '/ah33.py', '__name__': 'x'}; exec(_s[:_s.index("if 'cover' in sys.argv:")], _T); use = _T['use']
h = fits.open(gzip.open(LC))['RXTEDATA']; _t = np.array(h.data['TIME'], float) + h.header['MJDREFI'] + h.header['MJDREFF']; _r = np.array(h.data['P49RATE'], float); _k = np.isfinite(_r) & (_r > 0); _o = np.argsort(_t[_k]); LT, LV = _t[_k][_o], np.log10(_r[_k][_o])
D0 = np.array([u['day'] for u in use]); P0 = np.array([u['ph'] for u in use]); O0 = np.array([u['ob'] for u in use]); Y0 = np.log10([u['hi'][0] for u in use]); E0 = np.array([u['hi'][1] / u['hi'][0] / np.log(10) for u in use]); UP = P0 == 'rise'
PH = {'rise': 'rise', 'decay': 'fall'}; _B = [r for r in csv.DictReader(open(BT), delimiter='\t') if r['readable'] == '1' and r['arm'] in ('rise', 'fall')]; _B.sort(key=lambda r: float(r['mjd'])); PT, PV, PE = np.array([(float(r['mjd']), float(r['pitch']), max(float(r['pitch_hi']) - float(r['pitch_lo']), .04) / 3.92) for r in _B]).T; PA = np.array([r['outburst'] + r['arm'] for r in _B])
def light(d, lt=LT, lv=LV):
    j = np.clip(np.searchsorted(lt, d), 1, len(lt) - 1); w = (d - lt[j - 1]) / (lt[j] - lt[j - 1]); return np.where((lt[j] - lt[j - 1] <= 10) & (d > lt[0]) & (d < lt[-1]), lv[j - 1] * (1 - w) + lv[j] * w, np.nan)
CLOCK = ('days', 'light', 'beats'); SAY = {'days': 'our days', 'light': 'light shone out', 'beats': 'own beats'}; GRID = {'days': np.round(np.arange(-12, 15.01, .25), 2), 'light': np.round(np.arange(-4, 10.01, .1), 2), 'beats': np.round(np.arange(-4, 10.01, .25), 2)}; WP = {'days': np.round(np.arange(-4, 10.01, .25), 2), 'light': GRID['light'], 'beats': GRID['beats']};
TRUE = {'days': (-9, 12), 'light': (-2, 8), 'beats': (-2, 8)}
FT = np.arange(LT[0], LT[-1], .05); _j = np.clip(np.searchsorted(LT, FT), 1, len(LT) - 1); HOLE = LT[_j] - LT[_j - 1] > 10
LEG = []
for _a in dict.fromkeys(PA): _k = np.where(PA == _a)[0]; LEG.append((_a, _k, *np.searchsorted(FT, (PT[_k[0]] - 45, PT[_k[-1]] + 45))))
def path(v=PV, held=None):
    p = np.full(len(FT), np.nan)
    for n, (a, k, u, w) in enumerate(LEG): q = np.interp(FT[u:w], PT[k], v[k]); q = q if held is None else q + held[n] * (FT[u:w] < PT[k[0]]); p[u:w] = np.where(np.isfinite(p[u:w]) & (FT[u:w] < PT[k[0]]), p[u:w], q)
    return p
PATH = path(); PIT = np.array([np.interp(d, PT[k], PV[k]) if len(k := np.where(PA == o + PH.get(p, ''))[0]) and np.abs(PT[k] - d).min() <= 6 else np.nan for d, o, p in zip(D0, O0, P0)])
LMID, PMID = [float(np.nanmedian(v[np.isin(P0, ('rise', 'decay'))])) for v in (light(D0), PIT)]
def look(c, i, w, g=1., lv=LV, pit=PATH):
    w = np.atleast_1d(w)[:, None]
    if c == 'days': return light(D0[i] - w, LT, lv), w + 0 * D0[i]
    f = np.interp(FT, LT, lv); r = np.maximum(f - LMID, -2) if c == 'light' else np.nan_to_num(np.clip(pit - PMID, -2, 2)); s = np.concatenate([[0], np.cumsum(10 ** (r[1:] * g) * .05)]); t = np.interp(np.interp(D0[i], FT, s) - w, s, FT); k = np.clip(np.searchsorted(FT, t), 0, len(FT) - 1); return np.where(HOLE[k], np.nan, f[k]), D0[i] - t
def pick(c, drop=None):
    k = np.isin(P0, ('rise', 'decay')) & (O0 != drop)
    if c in ('beats', 'all'): k &= np.isfinite(PIT)
    i = np.where(k)[0]; ok = np.ones(len(i), bool)
    for q in CLOCK if c == 'all' else (c,):
        for g in (1.,) if q == 'days' else (0, 1 / 3, 2 / 3, 1.): ok &= np.isfinite(look(q, i, WP[q] if c == 'all' else GRID[q], g)[0]).all(0)
    return i[ok]
SO, SS, TAU, STEP = (.02, .1, .2), (.04, .07, .11, .17), (0, 5, 20), .3
def kernels(i, step=False):
    d, ob, e, a = D0[i], O0[i], E0[i], np.where(UP[i], -.5, .5); same = ob[:, None] == ob; dt = np.abs(d[:, None] - d); K = []
    for so in SO:
        for ss in SS:
            for tau in TAU: C = np.diag(e ** 2) + same * so ** 2 + ss ** 2 * (np.eye(len(d)) if tau == 0 else same * np.exp(-dt / tau)) + step * STEP ** 2 * np.outer(a, a); L = np.linalg.cholesky(C); K.append((np.linalg.inv(L), np.log(np.diag(L)).sum()))
    return K
def one(X, i, y, step=False):
    bad = ~np.isfinite(X).all(1); X = np.where(np.isfinite(X), X, 0); y = np.atleast_2d(y); out = np.full((len(y), len(X)), -np.inf)
    for Li, ld in kernels(i, step): a = Li @ np.ones(len(i)); na = a @ a; a = a / np.sqrt(na); A = X @ Li.T; A = A - np.outer(A @ a, a); xx = np.maximum((A * A).sum(1), 1e-9); z = y @ Li.T; z = z - np.outer(z @ a, a); out = np.logaddexp(out, -ld - .5 * np.log(na) - .5 * np.log(xx) - .5 * ((z * z).sum(1)[:, None] - (z @ A.T) ** 2 / xx))
    out[:, bad] = -np.inf; return out
def two(X, i, y):
    assert np.isfinite(X).all(), 'a wait on the grid has no light on file'; y = np.atleast_2d(y); out = np.full((len(y), len(X), len(X)), -np.inf); u = UP[i]
    for Li, ld in kernels(i): a = Li @ np.ones(len(i)); na = a @ a; a = a / np.sqrt(na); A = (X * u) @ Li.T; B = (X * ~u) @ Li.T; A = A - np.outer(A @ a, a); B = B - np.outer(B @ a, a); xx = (A * A).sum(1)[:, None] + (B * B).sum(1)[None] + 2 * A @ B.T; z = y @ Li.T; z = z - np.outer(z @ a, a); xy = (z @ A.T)[:, :, None] + (z @ B.T)[:, None, :]; out = np.logaddexp(out, -ld - .5 * np.log(na) - .5 * np.log(xx) - .5 * ((z * z).sum(1)[:, None, None] - xy ** 2 / xx))
    return out
def q3(m, x): return np.array([np.interp((.5, .025, .975), (np.cumsum(a) - a / 2) / a.sum(), x) for a in m])
def soft(L, w=1.): return np.exp((L - L.max(1, keepdims=True)) / w)
PART = ('rise', 'fall', 'fall less rise', 'one wait', 'one wait, levels free')
def marg(c, part, P, w=1.):
    x = GRID[c]; n = len(x)
    if part in PART[3:]: return q3(soft(P, w), x)
    p = np.exp((P - P.max((1, 2), keepdims=True)) / w)
    if part != 'fall less rise': return q3(p.sum(2 if part == 'rise' else 1), x)
    k = np.arange(-n + 1, n); return q3(np.stack([np.trace(p, offset=a, axis1=1, axis2=2) for a in k], 1) / (n - np.abs(k)), k * (x[1] - x[0]))
POW = np.round(np.arange(-3, 7) / 3, 4); FINE = np.linspace(-1, 2, 301)
def stack(c, i): return np.concatenate([look(c, i, WP[c], g)[0] for g in POW])
def mean(L): h_ = L.max(-1, keepdims=True); return h_[..., 0] + np.log(np.exp(L - h_).sum(-1)) - np.log(np.isfinite(L).sum(-1))
def power(P, w=1.): Z = mean(P.reshape(len(P), len(POW), -1)); return q3(soft(CubicSpline(POW, Z, axis=1)(FINE), w), FINE), Z
FAM = ('steps', 'drift', 'bent'); N = 400
def dress(x, i, fam, g, arm=0.):
    b = g.uniform(.4, .8); y = b * x if fam != 'bent' else -np.log10(10 ** (-g.uniform(.7, 1.1) * x) + 10 ** (-g.uniform(.7, 1.1) * g.uniform(1.8, 2.8))); ss = g.uniform(.05, .13); ob = np.unique(O0[i], return_inverse=True)[1]; same = ob[:, None] == ob; dt = np.abs(D0[i][:, None] - D0[i])
    C = ss ** 2 * (np.eye(len(i)) if fam == 'steps' else same * np.exp(-dt / g.uniform(3, 25))) + 1e-9 * np.eye(len(i)); return y + g.normal(0, g.uniform(.02, .15), ob.max() + 1)[ob] + np.linalg.cholesky(C) @ g.normal(size=len(i)) + E0[i] * g.normal(size=len(i)) + arm * np.where(UP[i], -.5, .5)
def seen(c, i, w, g_, g=1.):
    x = look(c, i, w, g, LV + .01 * g_.normal(size=len(LV)), path(PV + PE * g_.normal(size=len(PV)), g_.uniform(-.5, .5, len(LEG))) if c == 'beats' else PATH)[0][0]; return np.where(np.isfinite(x), x, np.interp(D0[i] - 20, LT, LV))
def cell(a):
    kind, c, fam, s = a; g = np.random.default_rng([s, ('two', 'one', 'free', 'power').index(kind), CLOCK.index(c), FAM.index(fam), 73]); i = pick(c); lo, hi = TRUE[c]; Y = np.empty((N, len(i))); u = UP[i]; X = look(c, i, GRID[c])[0]
    if kind == 'two':
        r, f = g.uniform(lo, hi, (2, N))
        for k in range(N): Y[k] = dress(np.where(u, seen(c, i, r[k], g), seen(c, i, f[k], g)), i, fam, g)
        return a, {'rise': r, 'fall': f, 'fall less rise': f - r}, two(X, i, Y)
    if kind == 'power':
        G, w = g.uniform(-.5, 1.5, N), g.uniform(2, 8, N)
        for k in range(N): Y[k] = dress(seen(c, i, w[k], g, G[k]), i, fam, g)
        return a, {'power': G}, one(stack(c, i), i, Y)
    w = g.uniform(lo, hi, N)
    for k in range(N): Y[k] = dress(seen(c, i, w[k], g), i, fam, g, g.normal(0, .25) if kind == 'free' else 0.)
    return a, {PART[3 + (kind == 'free')]: w}, one(X, i, Y, kind == 'free')
KIND = {'rise': 'two', 'fall': 'two', 'fall less rise': 'two', 'one wait': 'one', 'one wait, levels free': 'free', 'power': 'power'}; TODO = [(c, p) for c in CLOCK for p in PART] + [(c, 'power') for c in CLOCK[1:]]; NAME = lambda c, p: 'ah37-gxwait2-%s-%s' % (c, p.replace(',', '').replace(' ', '-')); KEY = lambda c, p: c + ', ' + p
JOBS = lambda seeds: [(k, c, f, s) for k in ('two', 'one', 'free', 'power') for c in CLOCK if (k, c) != ('power', 'days') for f in FAM for s in seeds]; WIDE = (1, 1.5, 2, 3, 4)
held = lambda q, t: int(((q[:, 1] <= t) & (t <= q[:, 2])).sum()); band = lambda c, p, P, w: power(P, w)[0] if p == 'power' else marg(c, p, P, w)
MODEL = ('no wait', 'no wait, levels free') + tuple(m for c in CLOCK for m in ('one wait in ' + SAY[c], 'one wait in ' + SAY[c] + ', levels free'))
def models(i, y):
    X0 = look('days', i, 0.)[0]; out = [one(X0, i, y)[:, 0], one(X0, i, y, True)[:, 0]]
    for c in CLOCK: X = look(c, i, WP[c])[0]; out += [mean(one(X, i, y)), mean(one(X, i, y, True))]
    return np.stack(out, 1)
WORLD = ('no wait', 'no wait, the way down x1.3 to x3 brighter') + tuple('one wait in ' + SAY[c] for c in CLOCK)
def world(a):
    w, fam = a; g = np.random.default_rng([5, WORLD.index(w), FAM.index(fam), 73]); i = pick('all'); c = CLOCK[max(WORLD.index(w) - 2, 0)]; Y = np.empty((N, len(i)))
    for k in range(N): Y[k] = dress(seen(c, i, g.uniform(3, 8) if WORLD.index(w) > 1 else 0., g), i, fam, g, g.uniform(.11, .48) if WORLD.index(w) == 1 else 0.)
    return w, models(i, Y)
def head():
    for c in CLOCK + ('all',): i = pick(c); u = UP[i]; print('%-15s %d radio days with light on file across the grid: %d rising, %d falling | outbursts, rising/falling: %s' % (SAY.get(c, 'all three'), len(i), u.sum(), (~u).sum(), ', '.join('%s %d/%d' % (o, (u & (O0[i] == o)).sum(), (~u & (O0[i] == o)).sum()) for o in np.unique(O0[i]))))
def rms(i, dr, df, x=None): x = light(D0[i] - np.where(UP[i], dr, df)) if x is None else x; c = np.polyfit(x, Y0[i], 1); r = Y0[i] - np.polyval(c, x); z = np.linalg.lstsq(np.column_stack([np.ones(len(i)), x, ~UP[i]]), Y0[i], rcond=None)[0]; return np.sqrt((r ** 2).mean()), c[0], 10 ** z[2], r
def main():
    head()
    if mode == 'practice':
        with ProcessPoolExecutor(4) as ex: A = list(ex.map(cell, JOBS((21, 22))))
        S = {}
        for c, p in TODO:
            row = []; S[KEY(c, p)] = None
            for w in WIDE:
                k = [held(band(c, p, P, w), t[p]) for a, t, P in A if a[:2] == (KIND[p], c)]; row.append('x%g %.3f' % (w, min(k) / N))
                if all(COV['verdict'](a, N, .95) == 'PASS' for a in k): S[KEY(c, p)] = w; break
            print('  %-15s %-22s lowest practice coverage by widening: %s -> %s' % (SAY[c], p, ', '.join(row), 'x%g' % S[KEY(c, p)] if S[KEY(c, p)] else 'NONE PASSES'))
        json.dump(S, open(SET, 'w'), indent=1, sort_keys=True)
    if mode == 'cover':
        S = json.load(open(SET))
        with ProcessPoolExecutor(4) as ex: A = list(ex.map(cell, JOBS((3, 4)))); B = list(ex.map(world, [(w, f) for w in WORLD for f in FAM]))
        for c, p in TODO:
            w = S[KEY(c, p)]
            if w is None: print('  %-15s %-22s no widening passed practice: middle value only' % (SAY[c], p)); continue
            lab = '%s plants, ' + ('one wait of 2 to 8 own days on a clock that goes as the rate to a power -0.5 to 1.5' if p == 'power' else 'waits %g to %g own days, ' % TRUE[c] + {'two': 'one an arm', 'one': 'one for both arms', 'free': 'one for both arms, arms at levels 0.25 apart in the log'}[KIND[p]]) + ', widening x%g' % w; cs = [(a[2], a[3], t[p], band(c, p, P, w)) for a, t, P in A if a[:2] == (KIND[p], c)]; COV['plan'](NAME(c, p), SELF, [(lab % f, s) for f, s, _, _ in cs], OUT); low = []
            for f, s, t, q in cs: k = held(q, t); low.append(k / N); COV['record'](NAME(c, p), SELF, .95, lab % f, k, N, s, OUT)
            Q = np.concatenate([q for *_, q in cs]); print('  %-15s %-22s x%g lowest %.3f of 0.95, %s, middle width %.2f' % (SAY[c], p, w, min(low), 'proven' if COV['proven'](NAME(c, p), SELF) else 'NOT PROVEN', np.median(Q[:, 2] - Q[:, 1])))
        print('planted worlds on the same %d days: how often each account leads, and evidence for the best wait over levels alone, 5/50/95%%' % len(pick('all')))
        for w in WORLD: M = np.concatenate([m for v, m in B if v == w]); print('  %-45s %s | %+.1f %+.1f %+.1f' % (w, ', '.join('%s %.2f' % (n, v) for n, v in zip(('no wait', 'levels') + CLOCK, np.bincount(M[:, [0, 1, 2, 4, 6]].argmax(1), minlength=5) / len(M))), *np.quantile(M[:, [2, 4, 6]].max(1) - M[:, 1], (.05, .5, .95))))
        np.savez(H + '/raw/ah37/gx_worlds2.npz', **{str(k): np.concatenate([m for v, m in B if v == w]) for k, w in enumerate(WORLD)})
    if mode == 'read': read()
def read():
    S = json.load(open(SET)); say = lambda c, p, q: '%+.2f %s' % (q[0], '[%+.2f, %+.2f]' % tuple(q[1:]) if S[KEY(c, p)] and COV['proven'](NAME(c, p), SELF) else '(interval not proven)')
    for c in CLOCK:
        i = pick(c); X = look(c, i, GRID[c])[0]; P2, P1, PF = two(X, i, Y0[i]), one(X, i, Y0[i]), one(X, i, Y0[i], True); u = UP[i]; print('\n%s, %d days, waits in own days' % (SAY[c].upper(), len(i)))
        for p in PART: q = marg(c, p, P2 if KIND[p] == 'two' else PF if KIND[p] == 'free' else P1, S[KEY(c, p)] or 1)[0]; d = look(c, i, q[0])[1][0] if p in PART[3:] and c != 'days' else None; print('  %-22s %s%s' % (p, say(c, p, q), '' if d is None else ' | in our days, middle: %.1f rising (%.1f to %.1f), %.1f falling (%.1f to %.1f)' % (np.median(d[u]), d[u].min(), d[u].max(), np.median(d[~u]), d[~u].min(), d[~u].max())))
        z = np.where(GRID[c] == 0)[0][0]; print('  log evidence over no wait: one wait %+.1f, two waits %+.1f, levels alone %+.1f, one wait with levels free %+.1f' % (mean(P1)[0] - P1[0, z], mean(P2.reshape(1, -1))[0] - P1[0, z], PF[0, z] - P1[0, z], mean(PF)[0] - P1[0, z])); b = np.unravel_index(P2[0].argmax(), P2[0].shape); b1 = P1[0].argmax()
        for tag, r_, f_ in (('no wait', z, z), ('one wait, best', b1, b1), ('two waits, best', b[0], b[1])): r = rms(i, 0, 0, np.where(u, X[r_], X[f_])); print('  %-16s rise %+.1f, fall %+.1f: leftover %.3f in the log, slope %.2f, falling over rising at the same light x%.2f' % (tag, GRID[c][r_], GRID[c][f_], *r[:3]))
        r = rms(i, 0, 0, X[b1])[3]; far = np.abs(r) > 3 * 1.4826 * np.median(np.abs(r - np.median(r))); print('  days more than 3 widths off at the best one wait: ' + (', '.join('MJD %.1f %s x%.2f' % (D0[i][k], P0[i][k], 10 ** r[k]) for k in np.where(far)[0]) or 'none'))
        for o in np.unique(O0[i]):
            for tag, j in (('without', i[O0[i] != o]), ('only', i[O0[i] == o])):
                if UP[j].sum() < 2 or (~UP[j]).sum() < 2 or len(j) < 8: continue
                Xj = X[:, np.isin(i, j)]; m = marg(c, 'one wait', one(Xj, j, Y0[j]))[0, 0]; P = two(Xj, j, Y0[j]); k = np.abs(GRID[c] - m).argmin(); print('    %-7s %-8s %2d days, middle values: rise %+.1f, fall %+.1f, one wait %+.1f | leftover with no wait %.3f, at that one wait %.3f' % (tag, o, len(j), marg(c, 'rise', P)[0, 0], marg(c, 'fall', P)[0, 0], m, rms(j, 0, 0, Xj[z])[0], rms(j, 0, 0, Xj[k])[0]))
    print()
    for c in CLOCK[1:]: i = pick(c); q, Z = power(one(stack(c, i), i, Y0[i]), S[KEY(c, 'power')] or 1); print('THE POWER THE WAIT FOLLOWS, %s (0: the same wait in our days; 1: the same %s): %s, %d days\n  log evidence at each power, over days: %s' % ('light' if c == 'light' else 'pitch', SAY[c], say(c, 'power', q[0]), len(i), ' '.join('%g:%+.1f' % (round(a, 2), b) for a, b in zip(POW, Z[0] - Z[0][POW == 0]))))
    i = pick('all'); M = models(i, Y0[i])[0]; print('\nTHE SAME %d DAYS UNDER EVERY ACCOUNT, log evidence over no wait: ' % len(i) + ', '.join('%s %+.1f' % (n, v - M[0]) for n, v in zip(MODEL, M))); d = M[[2, 4, 6]].max() - M[1]; w_ = np.load(H + '/raw/ah37/gx_worlds2.npz'); print('  best wait over levels alone %+.1f; planted worlds reach that much: %s' % (d, ', '.join('%s %.3f' % (w, ((v := w_[str(k)])[:, [2, 4, 6]].max(1) - v[:, 1] >= d).mean()) for k, w in enumerate(WORLD))))
    for a, b in (('light', 'days'), ('beats', 'days')): x, y = 2 + 2 * CLOCK.index(a), 2 + 2 * CLOCK.index(b); d = M[x] - M[y]; print('  one wait in %s over one in %s %+.1f; as far that way in planted worlds: %s' % (SAY[a], SAY[b], d, ', '.join('%s %.3f' % (w, ((v := w_[str(k)])[:, x] - v[:, y] <= d if d < 0 else v[:, x] - v[:, y] >= d).mean()) for k, w in enumerate(WORLD))))
if __name__ == '__main__': main()
