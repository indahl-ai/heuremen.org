# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

None
import functools, glob, os, sys, warnings; warnings.filterwarnings('ignore')
os.environ.setdefault('OMP_NUM_THREADS', '1')
from concurrent.futures import ProcessPoolExecutor
import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); D2 = H + '/raw/grs1915/xte/std2/'; mode = sys.argv[1] if __name__ == '__main__' and len(sys.argv) > 1 else ''; CORES = int(sys.argv[2]) if __name__ == '__main__' and len(sys.argv) > 2 else 4
def lib(f): a = sys.argv; sys.argv = ['x', 'none', '']; N = {'__file__': H + '/' + f, '__name__': 'x'}; exec(compile(open(H + '/' + f).read(), f, 'exec'), N); sys.argv = a; return N
@functools.lru_cache(None)
def SI(): return lib('grs1915_silent.py')
ledger = lib('nodrop.py')['ledger']
GAIN = (50163, 50188, 51259, 51677); BAND = ('soft', 'middle', 'hard'); EDGE = (2.5, 5., 13., 60.); KNOT = np.log([2.5, 3.5, 5., 7.5, 12., 20., 35., 60.]); ERG = 1.602e-9
CUT = (0, 10, 32, 128)
def spline(x):
    None
    from scipy.interpolate import CubicSpline
    return np.column_stack([CubicSpline(KNOT, e, bc_type='natural')(x) for e in np.eye(len(KNOT))])
def spectra(o):
    None
    from astropy.io import fits
    f = D2 + o + '/'; r = fits.open(glob.glob(f + '*.rsp.gz')[0]); m = r['SPECRESP MATRIX'].data; eb = r['EBOUNDS'].data; R = np.zeros((len(m), 129))
    for i, x in enumerate(m):
        p = 0
        for a, n in zip(np.atleast_1d(x['F_CHAN']), np.atleast_1d(x['N_CHAN'])): R[i, a:a + n] = x['MATRIX'][p:p + n]; p += n
    lo, hi = m['ENERG_LO'].astype(float), m['ENERG_HI'].astype(float); E, dE = (lo + hi) / 2, hi - lo; bg = fits.open(glob.glob(f + '*_b2.pha.gz')[0])[1]; sp = fits.open(glob.glob(f + '*_s2.pha.gz')[0])[1]; col = [v for k, v in sp.header.items() if str(k).startswith('ROWID')]; det = sorted({c[-1] for c in col}); N = len(det); back = bg.data.field(1).astype(float) / bg.header['EXPOSURE'] / N; R = R / N
    o_ = np.isfinite(E) & (E > 2.) & (E < 80); B = spline(np.log(np.clip(E[o_], 2.2, 65))); J = R[o_] * dE[o_, None]; ch = np.flatnonzero((eb['E_MIN'] > 2.4) & (eb['E_MAX'] < 60));  mid, wid = (eb['E_MIN'] + eb['E_MAX']) / 2., eb['E_MAX'] - eb['E_MIN']; area = (R * dE[:, None]).sum(0) / wid; W = [(E[o_] >= a) & (E[o_] < b) for a, b in zip(EDGE, EDGE[1:])]; out = []; t0 = None
    for g in sorted(glob.glob(f + 'FS4a*.gz')):
        h = fits.open(g)[1]; d = h.data; C = sum(np.array(d[c], float) for c in col); on = [np.array(d['X1LSpecPcu' + k], float).sum(1) > 100 for k in det]; t = np.array(d['Time'], float)
        for i in range(len(t)):
            whole = all(k[i] for k in on) and C[i].sum() >= 16 * N * 200
            if not whole: out.append([49353.000696574074 + t[i] / 86400, np.nan] + [C[i][a:b].sum() / 16 / max(sum(k[i] for k in on), 1) for a, b in zip(CUT, CUT[1:])] + [np.nan] * 13); continue
            c = C[i] / 16 / N; y = c - back; s = np.sqrt(np.maximum(C[i], 4) / (16 * N) ** 2 + (.01 * c) ** 2 + (.05 * back) ** 2); flat = y * mid * wid / np.maximum((R * dE[:, None]).sum(0), 1e-9)
            q = np.interp(np.exp(KNOT), mid[ch], np.log(np.maximum(y[ch], .02) / np.maximum(area[ch] * wid[ch], 1e-6)));
            for _ in range(25):
                n = np.exp(np.clip(B @ q, -40, 10)); p = n @ J; Z = (J * n[:, None]).T @ B; w = 1 / s[ch]; z = np.linalg.lstsq(np.vstack([Z[ch] * w[:, None], .02 * np.eye(len(q))]), np.r_[(y[ch] - p[ch]) * w, np.zeros(len(q))], rcond=None)[0]; z = np.clip(z, -1, 1); q = q + z
                if abs(z).max() < 1e-4: break
            n = np.exp(np.clip(B @ q, -40, 10)); t0 = t[i] if t0 is None else t0; chi = float((((n @ J - y)[ch] / s[ch]) ** 2).mean())
            out.append([49353.000696574074 + t[i] / 86400, t[i] - t0] + [c[a:b].sum() for a, b in zip(CUT, CUT[1:])] + [float((n * E[o_] * dE[o_])[k].sum()) for k in W] + [float(flat[(mid >= a) & (mid < b)].sum()) for a, b in zip(EDGE, EDGE[1:])] + [chi] + [back[a:b].sum() for a, b in zip(CUT, CUT[1:])] + [float((n * dE[o_])[k].sum()) for k in W])
    return o, np.array(out)
@functools.lru_cache(None)
def ruled():
    None
    import hashlib
    src = open(os.path.abspath(__file__) if '__file__' in globals() else H + '/grs1915_split.py').read(); key = hashlib.sha256((src[src.index('GAIN = '):src.index('@functools.lru_cache(None)\ndef ruled')] + open(D2 + 'SHA256SUMS').read()).encode()).hexdigest()[:16]; f = D2 + 'energy.npz'
    if os.path.exists(f):
        z = np.load(f)
        if str(z['key']) == key and z['row'].shape[1] == 18: return list(z['names']), z['row'], z['at']
    O = sorted(d for d in os.listdir(D2) if os.path.isdir(D2 + d))
    with ProcessPoolExecutor(CORES) as p: X = list(p.map(spectra, O))
    row = np.concatenate([x for _, x in X]); at = np.concatenate([np.full(len(x), i) for i, (_, x) in enumerate(X)]); np.savez(f, key=key, names=np.array(O), row=row, at=at); return O, row, at
def read(): O, X, at = ruled(); k = np.isfinite(X[:, 5]); return O, X[k], at[k]
@functools.lru_cache(None)
def maps(what=5):
    None
    O, X, at = read(); ep = np.searchsorted(GAIN, X[:, 0]); M = {}
    for e in sorted(set(ep)):
        k = ep == e; A = np.column_stack([np.ones(k.sum()), X[k, 2:5]]); w0 = 1 / np.sqrt(np.array([(at[k] == j).sum() for j in at[k]])); m = []
        for b in range(3): y = X[k, what + b]; w = w0 / np.maximum(y, .02 * np.median(y)); m.append(np.linalg.lstsq(A * w[:, None], y * w, rcond=None)[0])
        M[int(e)] = np.array(m)
    return M
if mode == 'ruler':
    O, X, at = ruled(); k = np.isfinite(X[:, 5]); ids = ['%s@%.5f' % (O[j], x[0]) for j, x in zip(at, X)]; ledger('16 s spectra', ids, [i for i, z in zip(ids, k) if z], {'a detector off or the hole not in view, no response fits': {i: 'soft %.0f, middle %.0f, hard %.0f counts a second a detector' % tuple(x[2:5]) for i, x, z in zip(ids, X, k) if not z}}, show=False)
    O, X, at = read(); ep = np.searchsorted(GAIN, X[:, 0]); M = maps(); print('THE RULER: %d spectra of 16 s in %d pointings, counts through the detector\'s response with a curve of %d knots and no source model. Misfit a channel, middle %.2f, 9 in 10 under %.2f (1 = as good as the counting allows with 1 in 100 for the response)' % (len(X), len(O), len(KNOT), np.median(X[:, 11]), np.quantile(X[:, 11], .9)))
    for e, m in M.items():
        k = ep == e; A = np.column_stack([np.ones(k.sum()), X[k, 2:5]]); print('\nsetting %d, %d spectra, %d pointings. Background, counts a second a detector: %s' % (e, k.sum(), len(set(at[k])), ', '.join('%s %.1f' % (n, np.median(X[k, 12 + b])) for b, n in enumerate(BAND))))
        for b, n in enumerate(BAND):
            y = X[k, 5 + b]; p = A @ m[b]; r = np.log(np.maximum(p, 1e-4) / y); left = []
            for j in sorted(set(at[k])):
                u = at[k] == j; w = 1 / np.maximum(y[~u], .02 * np.median(y)); q = np.linalg.lstsq(A[~u] * w[:, None], y[~u] * w, rcond=None)[0]; left.append(np.median(abs(np.log(np.maximum(A[u] @ q, 1e-4) / y[u]))))
            print('   %-6s energy = %+.4f %+.5f soft %+.5f middle %+.5f hard | off by x%.3f in the middle, 9 in 10 within x%.3f | a pointing told from the others: x%.3f in the middle, x%.3f at worst | second way over this one x%.3f, half within x%.3f of that' % (n, *m[b], np.exp(np.median(abs(r))), np.exp(np.quantile(abs(r), .9)), np.exp(np.median(left)), np.exp(max(left)), np.exp(np.median(np.log(np.maximum(X[k, 8 + b], 1e-4) / y))), np.exp(np.median(abs(np.log(np.maximum(X[k, 8 + b], 1e-4) / y) - np.median(np.log(np.maximum(X[k, 8 + b], 1e-4) / y)))))))
    print('\nthings looked at: %d' % (4 * 3 * len(M)))
@functools.lru_cache(None)
def second():
    None
    O, X, at = read(); ep = np.searchsorted(GAIN, X[:, 0]); r = lambda a, b: np.exp(np.median(np.log(np.maximum(a, 1e-4) / b))); z = np.array([[r(X[ep == e, 8 + b], X[ep == e, 5 + b]) for b in range(3)] + [r(X[ep == e, 8:11].sum(1), X[ep == e, 5:8].sum(1))] for e in sorted({t['ep'] for t in turns()})]); return z.min(0), z.max(0)
def photons(E, ep):
    None
    m, q = maps()[int(ep)], maps(15)[int(ep)]; return q[:, 0] + np.linalg.solve(m[:, 1:], (np.asarray(E, float) - m[:, 0]).T).T @ q[:, 1:].T
LO, HI = -120, 400
@functools.lru_cache(None)
def turns(shift=None):
    None
    S = SI(); P, A, _ = S['LI']()['whole'](); Q = S['EV']()['every'](); M = maps(); O = []; g = np.random.default_rng(shift) if shift is not None else None
    for o in S['pairs_']():
        t = o['t']; q = Q[t['run']]; a0, b0 = q['at'], q['at'] + q['b'] - q['a']; x = q['at'] + t['b'] - q['a']; m = M[t['ep']]
        if g is not None:
            if t['n'] < 120: continue
            x = int(x - g.integers(60, t['n'] - 30))
        i = np.arange(LO, HI) + x; ok = (i >= a0) & (i < b0); E = np.full((3, HI - LO), np.nan); C = np.array([A[k][i[ok]] for k in ('b0', 'b1', 'b2')], float); E[:, ok] = m[:, :1] + m[:, 1:] @ C; w = t['s']['row']; nu = A['nu'][slice(*t['s']['track'])] if t['bright'] else A['s_nu'][w['nu_at']:w['nu_at'] + w['sec']]
        d0 = q['at'] + t['a'] - q['a']; dip = m[:, :1] + m[:, 1:] @ np.array([A[k][d0:x] for k in ('b0', 'b1', 'b2')], float) if x > d0 else np.zeros((3, 0)); la = int(np.clip(w['low_at'], 0, max(dip.shape[1] - 1, 0)))
        sil = o['tock']; s = None
        if sil: s0, s1 = q['at'] + t['b'] - q['a'] + 6, q['at'] + sil['b'] - q['a']; s = m[:, :1] + m[:, 1:] @ np.array([A[k][s0:max(s1, s0 + 1)] for k in ('b0', 'b1', 'b2')], float)
        nx = o['nx']; wild = None
        if nx is not None: w0, w1 = q['at'] + (sil['b'] if sil else t['b'] + 6) - q['a'], q['at'] + nx['a'] - q['a']; wild = m[:, :1] + m[:, 1:] @ np.array([A[k][w0:w1] for k in ('b0', 'b1', 'b2')], float) if w1 > w0 else np.zeros((3, 0))
        O.append(dict(o=o, id='%s@%d' % (t['obs'], t['b']), day=o['day'], ep=t['ep'], new=o['new'], E=E, dip=dip, la=la, sil=s, wild=wild, nx=nx, beats=float(np.nansum(nu)), nu=nu, low=o['low'], start=o['start'], rel=o['rel'], n=t['n'], left=o['left'], tock=sil))
    return O
def win(T, a, b): return np.array([np.nanmean(t['E'][:, a - LO:b - LO], 1) if np.isfinite(t['E'][:, a - LO:b - LO]).any() else np.full(3, np.nan) for t in T])
SOFT, DIMMER = .6, 1.
def exits(T, soft=SOFT):
    None
    a, b = win(T, -25, -10), win(T, 6, 20); sh = (b[:, 2] / b.sum(1)) / (a[:, 2] / a.sum(1)); L = b.sum(1) / a.sum(1); return np.where(~np.isfinite(sh), 'none', np.where(sh >= soft, 'hard', np.where(L < DIMMER, 'dark', 'lit'))), sh, L
V = lambda x, d: SI()['V'](x, d)
def mid(x, d): v = V(x, d); v = v[np.isfinite(v)]; return (np.median(v), *np.quantile(v, [.25, .75]), len(v)) if len(v) else (np.nan, np.nan, np.nan, 0)
def flash(T):
    None
    r = win(T, -25, -10); return np.array([np.nansum(np.clip(t['E'][:, -10 - LO:6 - LO] - b[:, None], 0, None), 1) for t, b in zip(T, r)])
def lost(T, upto=None):
    None
    r = win(T, -25, -10); O = np.full((len(T), 3), np.nan); n = np.full(len(T), np.nan)
    for i, t in enumerate(T):
        if upto is None:
            if t['sil'] is None: continue
            O[i] = r[i] * t['sil'].shape[1] - np.nansum(t['sil'], 1); n[i] = t['sil'].shape[1]
        else: e = t['E'][:, 6 - LO:6 + upto - LO]; O[i] = np.nansum(r[i][:, None] - e, 1); n[i] = np.isfinite(e[0]).sum()
    return O, n
def whole_turn(T, k):
    None
    K = [i for i in np.flatnonzero(k) if T[i]['nx'] is not None and np.isfinite(T[i]['n']) and T[i]['wild'] is not None and T[i]['wild'].shape[1] > 0]; sec, en = [], []
    for i in K: t = T[i]; dip, z, w = t['dip'], t['sil'] if t['sil'] is not None else np.zeros((3, 0)), t['wild']; parts = [dip[:, :-10], np.hstack([dip[:, -10:], t['E'][:, -LO:6 - LO]]), z, w]; sec.append([p.shape[1] for p in parts]); en.append([np.nansum(p, 1) for p in parts])
    return K, np.array(sec, float), np.array(en)
def paid(U, D, a, b):
    None
    z = win(U, a, b) - win(U, -25, -10); up, hard = z[:, 0] + z[:, 1], z[:, 2]; k = np.isfinite(up); m = lambda v: float(np.mean([np.mean(v[k & (D == u)]) for u in sorted(set(D[k]))])); return up, hard, m(up), m(hard)
def pays(U, D):
    None
    print('   does the hard light pay for the rise? hard change for each unit soft and middle rise, mean day: ' + ', '.join('%d to %d s %+.3f' % (a, b, (lambda q: q[3] / q[2])(paid(U, D, a, b))) for a, b in ((2, 6), (6, 20), (20, 40), (40, 60), (60, 120)))); up, hard, mu, mh = paid(U, D, 6, 20); r = win(U, -25, -10); L = 1 + (up + hard) / r.sum(1); q = SI()['rank'](up, hard, D, np.random.default_rng(5)); f = hard < 0
    print('      6 to 20 s, mean day: soft and middle %+.1f, hard %+.2f keV a second a square cm, %.0f to 1. Day to day, the hard change goes with the rise: rank %+.2f (%.4f) on %d days, so the more comes up the less hard light is lost. The light rises x%.2f where the hard light falls (%d dips) and x%.2f where it rises (%d)' % (mu, mh, abs(mu / mh), *q, mid(L[f], D[f])[0], f.sum(), mid(L[~f], D[~f])[0], (~f).sum())); return 7
if mode == 'steps':
    T = turns(); X, sh, L = exits(T); d = np.array([t['day'] for t in T]); tk = np.array([t['tock'] is not None for t in T]); cut = np.array([t['tock'] is not None and not t['tock']['end'] for t in T]); looked = 0
    ledger('deep dips that fired, by what the light does after the jump', [t['id'] for t in T], [t['id'] for t, x in zip(T, X) if x != 'none'], {'the view ends under 6 s after the jump': {t['id']: 'sank to %.2f, %.0f s of view left' % (t['low'], t['left']) for t, x in zip(T, X) if x == 'none'}}, show=False)
    h, e = np.histogram(sh, np.r_[-1, np.arange(.1, 1.45, .1), 9]); print('\nTHREE EXITS. Hard light\'s share of the energy 6 to 20 s after the jump over its share at the release, dips (silent by the marks): ' + ', '.join('%.1f %d (%d)' % (max(a, 0), b, ((sh >= a) & (sh < c) & tk).sum()) for a, b, c in zip(e, h, e[1:])))
    for s in (.5, .6, .7): Y = exits(T, s)[0]; print('   soft = share under x%.1f: %s' % (s, ' | '.join('%s %d on %d days, silent %d' % (x, (Y == x).sum(), len(set(d[Y == x])), (tk & (Y == x)).sum()) for x in ('hard', 'dark', 'lit'))))
    W = ((-120, -90), (-60, -40), (-25, -10), (-6, -3), (-3, 0), (0, 2), (2, 4), (4, 6), (6, 10), (10, 20), (20, 40), (40, 60), (60, 90), (90, 120), (120, 180), (180, 240), (240, 400)); say = {'hard': 'KEEPS ITS HARD LIGHT, the beat runs on', 'dark': 'GOES SOFT AND DARK', 'lit': 'GOES SOFT AND BRIGHT'}
    for x in ('dark', 'lit', 'hard'):
        k = np.flatnonzero(X == x); U = [T[i] for i in k]; D = d[k]; r = win(U, -25, -10); f = flash(U); a = win(U, 6, 20); m = mid(r.sum(1), D); print('\n%s: %d dips on %d days. At the release %.1f keV a second a square cm (%.1e erg), half between %.1f and %.1f' % (say[x], len(k), len(set(D)), m[0], m[0] * ERG, m[1], m[2])); print('   seconds from the jump     ' + ' '.join('%5d' % p for p, _ in W)); w = [win(U, p, q) for p, q in W]
        print('   all, over the release     ' + ' '.join('%5.2f' % mid(z.sum(1) / r.sum(1), D)[0] for z in w)); [print('   %-25s ' % (n + ', over the release') + ' '.join('%5.2f' % mid(z[:, j] / r[:, j], D)[0] for z in w)) for j, n in enumerate(BAND)]; [print('   %-25s ' % (n + ', share of 100') + ' '.join('%5.1f' % (100 * mid(z[:, j] / z.sum(1), D)[0]) for z in w)) for j, n in enumerate(BAND)]; looked += 7
        g = a - r; print('   6 to 20 s after against the release, keV a second a square cm: ' + ', '.join('%s %+.2f' % (n, mid(g[:, j], D)[0]) for j, n in enumerate(BAND)) + '. Dips where it falls: ' + ', '.join('%s %d of %d' % (n, (g[:, j] < 0).sum(), len(g)) for j, n in enumerate(BAND))); print('   the flash over the release level: %.0f keV a square cm in the middle day, shares soft %.0f, middle %.0f, hard %.0f' % (mid(f.sum(1), D)[0], *[100 * mid(f[:, j] / f.sum(1), D)[0] for j in range(3)])); looked += 2
        if x == 'lit': looked += pays(U, D)
        z, n = lost(U); s = np.isfinite(n)
        if s.any(): v = z[s]; print('   the silence, %d of them (%d cut by the end of the view): %.0f s; energy under the release level over all of it %.0f keV a square cm = %.0f s of the release\'s light; the flash of the same dips %.0f' % (s.sum(), cut[k][s].sum(), mid(n[s], D[s])[0], mid(v.sum(1), D[s])[0], mid(v.sum(1) / r[s].sum(1), D[s])[0], mid(f[s].sum(1), D[s])[0])); looked += 3
    print('\nEACH STEP IN OUR SECONDS AND ITS OWN BEATS, middle day (half between)'); q = lambda v, k, p='%.2f': '%s (%s to %s)' % tuple(p % z for z in mid(v[k], d[k])[:3]); col = lambda f: np.array([f(t) for t in T], float); n, b, st, lo, re = (col(lambda t: t[c]) for c in ('n', 'beats', 'start', 'low', 'rel')); sl = col(lambda t: t['tock']['n'] if t['tock'] else np.nan)
    for x in ('dark', 'lit', 'hard'): k = X == x; print('   %-5s the tick %s s, %s beats | starts at %s a second, sinks to %s, lets go at %s | the silence %s s = %s of its release beats that never came' % (x, q(n, k, '%.0f'), q(np.where(np.isfinite(n), b, np.nan), k, '%.0f'), q(st, k), q(lo, k), q(re, k), q(sl, k & tk, '%.0f'), q(sl * re, k & tk, '%.0f'))); looked += 7
    print('\nTHE WHOLE TURN, one dip\'s start to the next dip\'s start in one unbroken view: where the time goes and where the energy goes');
    for nm, k in (('silent after the jump', tk), ('not silent', ~tk)):
        K, sec, en = whole_turn(T, k)
        if not K: continue
        D = d[K]; tot = en.sum((1, 2)); print('   %s: %d turns on %d days, %.0f s on the middle day' % (nm, len(K), len(set(D)), mid(sec.sum(1), D)[0]))
        for j, p in enumerate(('the tick', 'the flash, 16 s', 'the silence', 'the wild light')):
            if sec[:, j].any(): print('      %-16s %5.1f of 100 of the time, %5.1f of the energy; shares of its own energy: soft %.0f, middle %.0f, hard %.0f' % (p, 100 * mid(sec[:, j] / sec.sum(1), D)[0], 100 * mid(en[:, j].sum(1) / tot, D)[0], *[100 * mid(en[:, j, b_] / en[:, j].sum(1), D)[0] for b_ in range(3)])); looked += 5
    print('\nthings looked at: %d' % looked)

FIRM = .8
@functools.lru_cache(None)
def jumps():
    None
    S = SI(); A = S['LI']()['whole']()[1]; Q = S['EV']()['every'](); M = maps(); O = []
    for t in S['table']():
        q = Q[t['run']]; o = dict(id='%s@%d' % (t['obs'], t['b']), t=t, day=t['day'], ep=t['ep'], low=t['low'], rel=float(t['s']['row']['end_pitch']), kind=t['kind'], firm=t['share'] >= FIRM, why='no beat stands in it' if t['kind'] == 'silent' else 'its end not seen' if not t['end'] else 'shorter than 100 s' if not t['fired'] else ''); O.append(o)
        if o['why']: continue
        w = t['s']['row']; nu = A['nu'][slice(*t['s']['track'])] if t['bright'] else A['s_nu'][w['nu_at']:w['nu_at'] + w['sec']]; o['start'] = float(np.median(nu[8:30])) if t['start'] and len(nu) > 40 else np.nan
        a0, b0, x = q['at'], q['at'] + q['b'] - q['a'], q['at'] + t['b'] - q['a']; i = np.arange(LO, HI) + x; ok = (i >= a0) & (i < b0); o['E'] = np.full((3, HI - LO), np.nan); m = M[t['ep']]; o['E'][:, ok] = m[:, :1] + m[:, 1:] @ np.array([A[k][i[ok]] for k in ('b0', 'b1', 'b2')], float)
        if not np.isfinite(o['E'][0, 6 - LO:20 - LO]).any(): o['why'] = 'the view ends under 6 s after the jump'
    return O
def share_of(y, d, seed=0, n=4000):
    None
    v = np.array([np.mean(y[d == u]) for u in sorted(set(d))]); g = np.random.default_rng(seed); b = v[g.integers(0, len(v), (n, len(v)))].mean(1); return float(v.mean()), *map(float, np.quantile(b, [.025, .975])), len(v)
def step_at(low, soft, d, X=np.arange(3, 9.01, .1)):
    None
    w = 1 / np.array([(d == u).sum() for u in d]); L = lambda k: (lambda p: 0. if p <= 0 or p >= 1 else (w[k] * np.where(soft[k], np.log(p), np.log(1 - p))).sum())((w[k] * soft[k]).sum() / w[k].sum()) if k.any() else 0.; return float(X[int(np.argmax([L(low < x) + L(low >= x) for x in X]))])
if mode == 'jumps':
    J = jumps(); why = {}; [why.setdefault(o['why'], {}).__setitem__(o['id'], 'lowest %.2f, stood %.2f, %d s' % (o['low'], o['t']['share'], o['t']['n'])) for o in J if o['why']]; ledger('stretches', [o['id'] for o in J], [o['id'] for o in J if not o['why']], why, show=False); J = [o for o in J if not o['why']]; looked = 0
    X, sh, L = exits(J); d = np.array([o['day'] for o in J]); low = np.array([o['low'] for o in J]); deep = np.array([o['kind'] == 'deep' for o in J]); firm = np.array([o['firm'] for o in J]); soft = np.isin(X, ('dark', 'lit')); r, a = win(J, -25, -10), win(J, 6, 20); top = np.array([np.nanmax(np.convolve(o['E'].sum(0)[-10 - LO:6 - LO], [.5, .5], 'valid')) for o in J]) / r.sum(1); md = lambda v, k: np.exp(mid(np.log(np.maximum(v[k], 1e-3)), d[k])[0]); say = lambda k: '%d of %d soft; one vote a day %.0f in 100 [%.0f, %.0f] (not proven) on %d days' % (soft[k].sum(), k.sum(), *[100 * v for v in share_of(soft[k], d[k])[:3]], share_of(soft[k], d[k])[3])
    print('LIKE FOR LIKE: every jump that ends a stretch of 100 s or more whose beat stood. Soft = the hard share of the energy 6 to 20 s after under x%.1f of what it was at the release' % SOFT)
    for nm, k in (('after a deep dip (sank under 5.5 a second)', deep), ('after a stretch that never sank', ~deep)):
        print('   %-44s %s' % (nm, say(k))); print('      where the beat stood in %d of 10 seconds or more: %s' % (10 * FIRM, say(k & firm))); print('      where the light at the jump topped twice the release: %s' % say(k & (top >= 2))); print('      with the mark at x.5: %d; at x.7: %d' % ((sh[k] < .5).sum(), (sh[k] < .7).sum())); looked += 5
    print('\nBY HOW FAR THE BEAT SANK, one vote a day: soft exits | hard share after over before | light after over before | soft, middle, hard light after over before')
    for lo, hi in ((0, 2.5), (2.5, 3.5), (3.5, 4.75), (4.75, 5.5), (5.5, 6), (6, 6.5), (6.5, 7.5), (7.5, 9), (9, 13)): k = (low >= lo) & (low < hi); looked += 6; print('   %4.2f to %5.2f a second: %3d jumps | %2.0f in 100 [%2.0f, %2.0f] on %3d days | x%.2f | x%.2f | x%.2f, x%.2f, x%.2f' % (lo, hi, k.sum(), *[100 * v for v in share_of(soft[k], d[k])[:3]], share_of(soft[k], d[k])[3], md(sh, k), md(L, k), *[md(a[:, j] / r[:, j], k) for j in range(3)]))
    x0 = step_at(low, soft, d); g = np.random.default_rng(4); U = np.array(sorted(set(d))); I = {u: np.flatnonzero(d == u) for u in U}; B = []
    for _ in range(400): i = [I[u] for u in U[g.integers(0, len(U), len(U))]]; e = np.concatenate([np.full(len(v), n) for n, v in enumerate(i)]); i = np.concatenate(i); B.append(step_at(low[i], soft[i], e))
    print('   as one step it sits at %.1f a second (days drawn again: half between %.1f and %.1f, 95 of 100 between %.1f and %.1f, not proven): under it %s; over it %s' % (x0, *np.quantile(B, [.25, .75, .025, .975]), say(low < x0), say(low >= x0))); looked += 3; k = low < 2.5; print('   the deepest, under 2.5 a second, go soft less often than the ones above them: %s; where the beat stood 8 seconds in 10: %s. Mode age shows why: most that stay hard sit on days whose whole beat is that slow, so nothing sank' % (say(k), say(k & firm))); looked += 1
    D = {u: (np.log(low[I[u]][soft[I[u]]]), np.log(low[I[u]][~soft[I[u]]])) for u in U}; z = np.array([np.median(p) - np.median(q) for p, q in D.values() if len(p) and len(q)]); print('   inside a day: the soft exits had sunk lower on %d of the %d days that hold both, to x%.2f of the others\' lowest beat' % ((z < 0).sum(), len(z), np.exp(np.median(z)))); looked += 1
    k = ~deep; print('\nTHE OTHER WAY ROUND: a jump that ends a stretch that never sank dims the soft light and leaves the hard light. Hard share x%.2f, light x%.2f; soft x%.2f, middle x%.2f, hard x%.2f (%d jumps, %d days); without its %d soft exits: hard share x%.2f, light x%.2f' % (md(sh, k), md(L, k), *[md(a[:, j] / r[:, j], k) for j in range(3)], k.sum(), len(set(d[k])), (k & soft).sum(), md(sh, k & ~soft), md(L, k & ~soft))); W = ((-60, -40), (-25, -10), (-3, 0), (0, 2), (2, 6), (6, 20), (20, 40), (40, 60), (60, 120), (120, 240)); K = [o for o, v in zip(J, k) if v]; looked += 5
    print('      seconds from the jump  ' + ' '.join('%5d' % p for p, _ in W)); [print('      %-22s ' % (n + ' over release') + ' '.join('%5.2f' % mid(win(K, p, q)[:, j] / r[k][:, j], d[k])[0] for p, q in W)) for j, n in enumerate(BAND)]; looked += 3 * len(W)
    c = [(int(u), int((soft & k & (d == u)).sum()), int((k & (d == u)).sum())) for u in sorted(set(d[k & soft]))]; print('   the %d soft exits that never sank sit on %d days (soft of that day\'s jumps that never sank): %s' % ((k & soft).sum(), len(c), ', '.join('%d %d of %d' % v for v in sorted(c, key=lambda v: -v[1])))); print('\nthings looked at: %d' % looked)
def odds(X, y, d):
    None
    from scipy.optimize import minimize; from scipy.stats import chi2
    G = [i for i in (np.flatnonzero(d == u) for u in sorted(set(d))) if 0 < y[i].sum() < len(i)]; n = max(map(len, G)); P = np.zeros((len(G), n), int); on = np.zeros((len(G), n), bool)
    for r, i in enumerate(G): P[r, :len(i)] = i; on[r, :len(i)] = True
    m = np.array([y[i].sum() for i in G]); Y = y[P] & on; X = X - X.mean(0)
    def cost(b, J):
        e = X[P][:, :, J] @ b; e = np.where(on, e - (e * on).sum(1, keepdims=True) / on.sum(1, keepdims=True), 0); w = np.where(on, np.exp(np.clip(e, -30, 30)), 0); E = np.zeros((len(G), m.max() + 1)); E[:, 0] = 1
        for k in range(n): E[:, 1:] = E[:, 1:] + E[:, :-1] * w[:, k:k + 1]
        return -((e * Y).sum(1) - np.log(E[np.arange(len(G)), m])).sum()
    fit = lambda J: minimize(cost, np.zeros(len(J)), args=(J,), method='BFGS') if J else None; J = list(range(X.shape[1])); f = fit(J); o = [fit([k for k in J if k != j]) for j in J]; none = cost(np.zeros(0), [])
    return [(float(f.x[j]), float(chi2.sf(max(2 * ((o[j].fun if o[j] else none) - f.fun), 0), 1))) for j in J], len(G), int(on.sum())
LINE = 5.6
def sorted_by(x, y, d):
    None
    E, P = [], []
    for u in np.unique(d): i = np.flatnonzero(d == u); i = i[np.argsort(x[i], kind='stable')]; v, s = x[i], y[i]; c = np.r_[0, np.flatnonzero(np.diff(v) > 0) + 1, len(v)]; e = np.array([(~s[:k]).sum() + s[k:].sum() for k in c]); k = c[np.flatnonzero(e == e.min())]; E.append(e.min()); P.append(np.median([v[0] - .1 if j == 0 else v[-1] + .1 if j == len(v) else (v[j - 1] + v[j]) / 2 for j in k]))
    return np.array(E), np.array(P)
def handed(y, d, g):
    z = y.copy()
    for u in np.unique(d): i = np.flatnonzero(d == u); z[i] = y[g.permutation(i)]
    return z
def ageworld(a):
    None
    kind, seed, low, n, d = a; g = np.random.default_rng(seed); U, i = np.unique(d, return_inverse=True); day = g.normal(0, 1, len(U))[i]; under = (low < LINE).astype(float); age = np.log(n); z = (age - np.average(age)) / age.std(); e = {'depth': -2. + 2.4 * under, 'age': -1. + 1.2 * z, 'both': -2. + 2.4 * under + .6 * z}[kind] + day; return kind, odds(np.column_stack([under, z]), g.random(len(d)) < 1 / (1 + np.exp(-e)), d)[0]
def moves(x, r, y, d):
    None
    from scipy.optimize import minimize
    U, i = np.unique(d, return_inverse=True); w = 1 / np.bincount(i)[i]; r = np.reshape(r, (len(x), -1)); Z = np.column_stack([np.ones(len(x)), x - np.log(LINE), r - np.median(r, 0)]); s = np.where(y, 1., -1.); f = minimize(lambda b: ((w * np.logaddexp(0, -s * (Z @ b))).sum() + 1e-3 * (b[1:] ** 2).sum(), Z.T @ (-w * s / (1 + np.exp(s * (Z @ b)))) + 2e-3 * np.r_[0, b[1:]]), np.r_[0, -3., np.zeros(r.shape[1])], jac=True, method='BFGS'); b = f.x; return float(-b[2] / b[1]), float(-b[1]), float(-2 * f.fun)
def ownworld(a):
    None
    kind, seed, x, r, d, b = a; g = np.random.default_rng(seed); U, i = np.unique(d, return_inverse=True); l = np.log(LINE) + kind * (r - np.median(r)) + g.normal(0, .15, len(U))[i]; y = g.random(len(x)) < 1 / (1 + np.exp(b * (x - l))); return kind, moves(x, r, y, d)[0], (y != (x < np.log(LINE))).sum()
if mode == 'age':
    J = [o for o in jumps() if not o['why']]; X, sh, L = exits(J); soft = np.isin(X, ('dark', 'lit')); d = np.array([o['day'] for o in J]); low = np.array([o['low'] for o in J]); n = np.array([o['t']['n'] for o in J], float); whole = np.array([bool(o['t']['start']) for o in J]); bt = n * np.array([o['rel'] for o in J]); looked = 0
    print('DEPTH OR AGE: what tips a jump over, how far the beat had sunk or how long it had been going? Every jump that ends a stretch of 100 s or more whose beat stood; soft = the hard light goes'); ledger('jumps', [o['id'] for o in J], [o['id'] for o, w in zip(J, whole) if w], {'under way when the view opened: at least that old, read beside': {o['id']: 'lowest %.2f, at least %d s' % (o['low'], o['t']['n']) for o, w in zip(J, whole) if not w}}, show=False)
    A = ((100, 200), (200, 400), (400, 800), (800, 1e5)); print('\nSOFT IN 100, one vote a day (jumps, days): the beat sank to | gone on for ' + ' | '.join('%d to %d s' % v if v[1] < 1e4 else '%d s or more' % v[0] for v in A))
    for nm, w in (('whole ones', whole), ('under way when the view opened', ~whole)):
        print('   ' + nm)
        for lo, hi in ((0, 2.5), (2.5, 3.5), (3.5, 4.75), (4.75, LINE), (LINE, 6.5), (6.5, 13)): c = [w & (low >= lo) & (low < hi) & (n >= p) & (n < q) for p, q in A]; looked += len(A); print('      %4.2f to %5.2f a second: ' % (lo, hi) + ' | '.join('%3.0f (%d, %d)' % (100 * share_of(soft[k], d[k], n=10)[0], k.sum(), len(set(d[k]))) if k.any() else '  none' for k in c))
    st = np.array([o['start'] for o in J]); under = (low < LINE).astype(float); C = {'under the line of %.1f a second' % LINE: under, 'lowest beat, an e-fold lower': -np.log(low), 'seconds, an e-fold more': np.log(n), 'its own beats, an e-fold more': np.log(bt)}; k1 = list(C)
    print('\nINSIDE A DAY, whole ones, every day at its own level: log odds of a soft exit (chance)')
    for nm, w in (('all whole jumps', whole), ('whole deep dips alone, under %.1f' % LINE, whole & (low < LINE)), ('whole, never under %.1f' % LINE, whole & (low >= LINE)), ('every jump, the ones under way too (their age is a least)', whole | True)):
        r = {}; two = w.sum() > 0 and len(set(under[w])) > 1
        for q in ([[k] for k in k1] + [[k1[0], k1[2]], [k1[1], k1[2]], [k1[1], k1[3]], [k1[0], k1[1], k1[2]]]):
            if k1[0] in q and not two: continue
            r[tuple(q)] = odds(np.column_stack([C[k][w] for k in q]), soft[w], d[w]); looked += len(q)
        print('   %s: %d jumps on the %d days that hold both exits' % (nm, list(r.values())[0][2], list(r.values())[0][1])); [print('      %-10s %s' % ('alone' if len(q) == 1 else 'together', ' | '.join('%s %+.2f (%.4f)' % (k, *v) for k, v in zip(q, x[0])))) for q, x in r.items()]
    print('\nDOES EVERY DAY HAVE ITS OWN LINE? jumps on the wrong side of the best line, days that hold both exits; the soft exits handed round inside each day 2000 times'); g = np.random.default_rng(5); both_ = lambda w: np.array([w[i] and 0 < soft[w & (d == d[i])].sum() < (w & (d == d[i])).sum() for i in range(len(d))]); own = {}; rel = np.log([o['rel'] for o in J])
    for nm, w in (('whole jumps', whole), ('every jump', whole | True)):
        k = both_(w); print('   %s: %d on %d days, %d of them soft; one line of %.1f for every day leaves %d on the wrong side' % (nm, k.sum(), len(set(d[k])), soft[k].sum(), LINE, (soft[k] != (low[k] < LINE)).sum())); Z = [handed(soft[k], d[k], g) for _ in range(2000)]
        for c, x in (('lowest beat', np.log(low)), ('stretch, start over lowest', np.log(low) - np.log(st)), ('climb, release over lowest', np.log(low) - rel), ('seconds', -np.log(n)), ('own beats', -np.log(bt))):
            f = k & np.isfinite(x)
            if (soft[f] & np.isfinite(x[f])).sum() < 5 or (c.startswith('stretch') and nm == 'every jump'): continue
            q = f & both_(f); E, P = sorted_by(x[q], soft[q], d[q]); z = np.array([sorted_by(x[q], v[q[k]], d[q])[0].sum() for v in Z[:400 if nm == 'every jump' else 2000]]); looked += 1; print('      a line a day on the %-28s %3d of %3d on the wrong side on %d days (handed round: %.0f in the middle, %d at least; as few in %.4f)' % (c, E.sum(), q.sum(), len(E), np.median(z), z.min(), np.mean(z <= E.sum())))
            if c == 'lowest beat': own[nm] = (np.unique(d[q]), P, np.array([np.median(rel[q & (d == u)]) for u in np.unique(d[q])]), np.array([np.nanmedian(np.log(st[q & (d == u)])) if np.isfinite(st[q & (d == u)]).any() else np.nan for u in np.unique(d[q])]), q)
    U, P, R, S0, q = own['whole jumps']; print('   the line of a day lies at %.2f a second on the middle day (half between %.2f and %.2f), x%.2f of the day\'s release beat' % (np.exp(np.median(P)), *np.exp(np.quantile(P, [.25, .75])), np.exp(np.median(P - R)))); looked += 2
    print('\nDOES THE LINE MOVE WITH THE DAY\'S OWN BEAT? every whole jump of every day, one vote a day; 0 = one line for all days, 1 = the line keeps its place under the day\'s beat [days drawn again, not proven]; and what worlds of each kind give (400 each, 95 of 100 between)'); f = whole & np.isfinite(st); du = np.unique(d[f]); dr = {u: np.median(rel[f & (d == u)]) for u in du}; ds = {u: np.median(np.log(st[f & (d == u)])) for u in du}; b0 = odds(-np.log(low[f])[:, None], soft[f], d[f])[0][0][0]; I = {u: np.flatnonzero(f & (d == u)) for u in du}
    for nm, v in (('release beat', dr), ('start beat', ds)):
        r = np.array([v.get(u, np.nan) for u in d]); p = moves(np.log(low[f]), r[f], soft[f], d[f])[0]; B = []
        for _ in range(400): c = [I[u] for u in du[g.integers(0, len(du), len(du))]]; e = np.concatenate([np.full(len(z), k) for k, z in enumerate(c)]); c = np.concatenate(c); B.append(moves(np.log(low[c]), r[c], soft[c], e)[0])
        with ProcessPoolExecutor(CORES) as q_: W = list(q_.map(ownworld, [(k, 900 + i, np.log(low[f]), r[f], d[f], b0) for k in (0, 1) for i in range(400)], chunksize=40))
        w0, w1 = [np.array([z[1] for z in W if z[0] == k]) for k in (0, 1)]; looked += 1; print('   the day\'s %-13s %+.2f [%+.2f, %+.2f] on %d jumps, %d days | one line: %+.2f (%+.2f to %+.2f), as high in %.3f | a line that goes with it: %+.2f (%+.2f to %+.2f), as low in %.3f' % (nm, p, *np.quantile(B, [.025, .975]), f.sum(), len(du), np.median(w0), *np.quantile(w0, [.025, .975]), np.mean(w0 >= p), np.median(w1), *np.quantile(w1, [.025, .975]), np.mean(w1 <= p)))
    r0, a0 = win(J, -25, -10), win(J, 6, 20); LX = np.log(low[f]); day_ = lambda v: np.array([{u: np.nanmedian(v[f & (d == u)]) for u in du}.get(u, np.nan) for u in d])[f]; base = moves(LX, 0 * LX, soft[f], d[f])[2]; print('\nWHAT ELSE COULD SET THE DAY\'S LINE? each caller beside the lowest beat: how far the line moves with it, and what it adds (2 x log likelihood, one vote a day; the same caller handed round among the days, 200 times)')
    for nm, v, own_ in (('the day\'s release beat', rel, 0), ('the day\'s start beat', np.log(st), 0), ('the day\'s light at the release', np.log(r0.sum(1)), 0), ('the day\'s hard share at the release', np.log(r0[:, 2] / r0.sum(1)), 0), ('the day\'s soft light at the release', np.log(r0[:, 0]), 0), ('its own release beat', rel, 1), ('its own start beat', np.log(st), 1), ('its own hard share at the release', np.log(r0[:, 2] / r0.sum(1)), 1), ('its own seconds', np.log(n), 1)):
        x = v[f] if own_ else day_(v); q = np.isfinite(x); m = moves(LX[q], x[q], soft[f][q], d[f][q]); b_ = moves(LX[q], 0 * x[q], soft[f][q], d[f][q])[2]; z = []; looked += 1
        for _ in range(200):
            if own_: y = x[q].copy(); [y.__setitem__(np.flatnonzero(d[f][q] == u), y[g.permutation(np.flatnonzero(d[f][q] == u))]) for u in np.unique(d[f][q])]
            else: pm = dict(zip(du, g.permutation(np.array([x[d[f] == u][0] for u in du])))); y = np.array([pm[u] for u in d[f][q]])
            z.append(moves(LX[q], y, soft[f][q], d[f][q])[2] - b_)
        print('   %-38s the line moves %+.2f of the way, adds %5.1f (handed round %s: %.1f in the middle, %.1f at most)' % (nm, m[0], m[2] - b_, 'inside the days' if own_ else 'among the days', np.median(z), max(z)))
    x, y = day_(rel), day_(np.log(r0[:, 2] / r0.sum(1))); a, b, c = [moves(LX, v, soft[f], d[f])[2] for v in (x, y, np.column_stack([x, y]))]; looked += 2; print('   the two best together: the release beat adds %.1f beside the hard share, the hard share adds %.1f beside the release beat' % (c - b, c - a))
    print('\nTHE SAME JUMPS IN THE DAY\'S OWN UNITS: the lowest beat over the day\'s release beat | soft in 100, one vote a day [days drawn again, not proven] | the same by the bare lowest beat'); rr = np.exp(np.log(low) - np.array([np.median(rel[d == u]) for u in d])); al = whole | True
    for (p, q), (lo, hi) in zip(((0, .3), (.3, .4), (.4, .5), (.5, .6), (.6, .7), (.7, .8), (.8, .9), (.9, 9)), ((0, 2), (2, 2.5), (2.5, 3.5), (3.5, 4.75), (4.75, 5.5), (5.5, 6), (6, 7), (7, 13))): k, k2 = (rr >= p) & (rr < q), (low >= lo) & (low < hi); looked += 2; print('   x%.1f to x%.1f: %3d jumps, %3.0f [%.0f, %.0f] on %3d days | %.2f to %.2f a second: %3d jumps, %3.0f [%.0f, %.0f] on %3d days' % (p, min(q, 1.5), k.sum(), *[100 * v for v in share_of(soft[k], d[k])[:3]], len(set(d[k])), lo, hi, k2.sum(), *[100 * v for v in share_of(soft[k2], d[k2])[:3]], len(set(d[k2]))))
    k = low < 2.5; m = np.array([np.median(rel[d == u]) for u in d]); print('   the %d deepest, under 2.5 a second: their days release at %.1f a second where they stay hard, %.1f where they go soft; their lowest beat is x%.2f and x%.2f of it' % (k.sum(), *[np.exp(mid(m[k & s], d[k & s])[0]) for s in (~soft, soft)], *[np.exp(mid(np.log(rr[k & s]), d[k & s])[0]) for s in (~soft, soft)])); looked += 4
    X_ = np.arange(.3, 1.2, .01); x1 = step_at(rr, soft, d, X_); I2 = {u: np.flatnonzero(d == u) for u in np.unique(d)}; U2 = np.array(sorted(I2)); B = []
    for _ in range(300): i = [I2[u] for u in U2[g.integers(0, len(U2), len(U2))]]; e = np.concatenate([np.full(len(v), k) for k, v in enumerate(i)]); i = np.concatenate(i); B.append(step_at(rr[i], soft[i], e, X_))
    say = lambda k: '%d of %d soft, one vote a day %.0f in 100 [%.0f, %.0f] on %d days' % (soft[k].sum(), k.sum(), *[100 * v for v in share_of(soft[k], d[k])[:3]], len(set(d[k]))); print('   as one step it sits at x%.2f of the day\'s release beat (days drawn again: half between x%.2f and x%.2f, 95 of 100 between x%.2f and x%.2f, not proven): under it %s; over it %s' % (x1, *np.quantile(B, [.25, .75, .025, .975]), say(rr < x1), say(rr >= x1))); looked += 3
    dp = np.array([o['kind'] == 'deep' for o in J]); print('\nWHAT THE FIXED LINE OF 5.5 A SECOND MIXED UP (every F522 to F534 count of "deep dips" uses it):\n   filed as deep, and sunk in the day\'s own units too: %s\n   filed as deep, but not sunk: the whole day beats that slowly: %s; their days release at %.1f a second\n   filed as never sank, and not sunk: %s\n   filed as never sank, but sunk in the day\'s own units: %s; their days release at %.1f a second' % (say(dp & (rr < x1)), say(dp & (rr >= x1)), np.exp(mid(m[dp & (rr >= x1)], d[dp & (rr >= x1)])[0]), say(~dp & (rr >= x1)), say(~dp & (rr < x1)), np.exp(mid(m[~dp & (rr < x1)], d[~dp & (rr < x1)])[0]))); looked += 4
    jobs = [(k, 500 + i, low[whole], n[whole], d[whole]) for k in ('depth', 'age', 'both') for i in range(200)]
    with ProcessPoolExecutor(CORES) as p: W = list(p.map(ageworld, jobs, chunksize=20))
    print('\nPLANTS, the same whole jumps and days, 200 worlds each, the line and the seconds read together: how often each is called (chance under 5 in 100)')
    for k, nm in (('depth', 'only the line decides'), ('age', 'only the seconds decide'), ('both', 'the line decides, the seconds help half as much')): v = [r for q, r in W if q == k]; print('   %-50s the line in %3.0f of 100, log odds %+.2f | the seconds in %3.0f of 100, log odds %+.2f' % (nm, 100 * np.mean([x[0][1] < .05 for x in v]), np.median([x[0][0] for x in v]), 100 * np.mean([x[1][1] < .05 for x in v]), np.median([x[1][0] for x in v])))
    print('\nthings looked at: %d' % looked)
def setting(v, T, d):
    None
    v = np.array(v, float); e = np.array([t['ep'] for t in T])
    for k in sorted(set(e)): m = e == k; v[m] -= np.nanmedian(V(v[m], d[m]))
    return v
def both(y, x, d, g):
    None
    k = np.isfinite(x) & np.isfinite(y); a = SI()['rank'](x[k], y[k], d[k], g, 2000); b = SI()['RE']()['shuffledin'](y[k], x[k][:, None], 0, d[k], g, 1000); return (*a, b[0][0], b[1], b[2], int(k.sum()))
def measures(T, d):
    None
    r, a, f = win(T, -25, -10), win(T, 6, 20), flash(T); z, n = lost(T); lg = lambda v: np.log(np.maximum(v, 1e-3)); L = lambda v: setting(lg(v), T, d); low = np.log([t['low'] for t in T]); st = np.log([t['start'] for t in T])
    return dict(X={'lowest beat': low, 'stretch, start over lowest': st - low, 'release beat': np.log([t['rel'] for t in T])},
                Y={'all light at the release': L(r.sum(1)), 'hard light at the release': L(r[:, 2]), 'all light it falls or rises to': L(a.sum(1)), 'soft it falls or rises to': L(a[:, 0]), 'middle it falls or rises to': L(a[:, 1]), 'hard it falls to': L(a[:, 2]), 'hard light gone, a second': L(np.maximum(r[:, 2] - a[:, 2], .05)), 'part of the hard light gone': 1 - a[:, 2] / r[:, 2], 'hard light gone in the whole silence': L(np.where(np.isfinite(n), np.maximum(z[:, 2], 1), np.nan)), 'all light in the whole silence': L([np.nansum(t['sil']) if t['sil'] is not None else np.nan for t in T]), 'the flash over the release level': L(np.maximum(f.sum(1), .5))})
if mode == 'deeper':
    g = np.random.default_rng(11); T = turns(); X = exits(T)[0]; d = np.array([t['day'] for t in T]); M = measures(T, d); looked = 0; sil = np.array([t['tock'] is not None for t in T])
    print('DOES A DEEPER SINK TURN MORE LIGHT OVER? Rank from day to day (chance, moods handed round whole) | power inside a day (chance, handed round inside the days), days with two or more. Light by detector setting, each on its own middle')
    for nm, k in (('SOFT EXITS, dark and lit', (X == 'dark') | (X == 'lit')), ('dark ones alone', X == 'dark'), ('lit ones alone', X == 'lit'), ('EXITS THAT KEEP THEIR HARD LIGHT', X == 'hard')):
        print('\n%s: %d dips, %d days' % (nm, k.sum(), len(set(d[k]))))
        for y, v in M['Y'].items():
            o = []
            for x, u in M['X'].items():
                q = both(v[k], u[k], d[k], g) if (np.isfinite(v[k]) & np.isfinite(u[k])).sum() > 20 else None; looked += 2; o.append('%s %+.2f (%.4f) | %+.2f (%.4f)' % (x, *q[:2], *q[3:5]) if q else x + ' too few')
            print('   %-38s ' % y + ' || '.join(o))
    y = M['Y']['all light it falls or rises to']; k = X == 'dark'; x = M['X']['lowest beat']; res = y[k] - np.array([np.median(y[k][d[k] == u]) for u in d[k]]); dy = {u: np.median(y[k][d[k] == u]) for u in sorted(set(d[k]))}; print('\nHOW SMALL A LAW WOULD SHOW: the dark exits with the light they fall to made to follow the lowest beat to a power, their own scatter handed round, 60 worlds each')
    for p in (0., .1, .2, .3, .5):
        R = []
        for w in range(60):
            h = np.random.default_rng(1000 + w); U = np.array(sorted(dy)); lev = dict(zip(U, h.permutation([dy[u] for u in U]))); yy = np.array([lev[u] for u in d[k]]) + h.permutation(res) + p * (x[k] - x[k].mean()); q = SI()['rank'](x[k], yy, d[k], h, 200); b = SI()['RE']()['shuffledin'](yy, x[k][:, None], 0, d[k], h, 200); R.append((q[1] < .05, b[1] < .05, b[0][0]))
        R = np.array(R, float); print('   to the %+.1f: called from day to day in %.0f of 100, inside a day in %.0f of 100 (reads %+.2f)' % (p, *(100 * R[:, :2].mean(0)), np.median(R[:, 2])))
    print('\nthings looked at: %d' % looked)
if mode == 'plant':
    T = turns(); X, sh, L = exits(T); d = np.array([t['day'] for t in T]); print('THE SAME READ ON JUMPS PUT AT RANDOM MOMENTS inside the same dips (60 s after the start to 30 s before the end), 20 sets'); q = lambda T, sh, L: (np.mean(sh < SOFT), np.mean((sh < SOFT) & (L < DIMMER)), np.nanmedian(sh), np.nanmedian(L)); h = q(T, sh, L); R = []
    for w in range(20): U = turns(w); x, a, b = exits(U); R.append(q(U, a, b))
    R = 100 * np.array(R); print('   exits read as soft: %.1f of 100 (never over %.1f); as soft and dark %.1f; hard share after over before x%.2f, light x%.2f | the hole at its own jumps: %.0f, %.0f, x%.2f, x%.2f' % (np.median(R[:, 0]), R[:, 0].max(), np.median(R[:, 1]), np.median(R[:, 2]) / 100, np.median(R[:, 3]) / 100, 100 * h[0], 100 * h[1], h[2], h[3]))
    print('\nTHE RULER ON KNOWN LIGHT: the 16 s spectra of each exit\'s two sides, the counts of one side handed the energy map, against the energy the full curve gives'); O, Z, at = read(); ep = np.searchsorted(GAIN, Z[:, 0]); M = maps(); P = np.array([M[e][:, 0] + M[e][:, 1:] @ c for e, c in zip(ep, Z[:, 2:5])]); s_true, s_map = Z[:, 7] / Z[:, 5:8].sum(1), P[:, 2] / P.sum(1);
    for a, b in ((0, .06), (.06, .1), (.1, .15), (.15, .2), (.2, .25), (.25, .3), (.3, .6)): k = (s_true >= a) & (s_true < b); print('   true hard share %.2f to %.2f: the map gives %.3f where the curve gives %.3f, 9 in 10 within %.3f, %d spectra' % (a, b, np.median(s_map[k]), np.median(s_true[k]), np.quantile(abs(s_map[k] - s_true[k]), .9), k.sum()) if k.any() else '   %.2f to %.2f: none' % (a, b))
    print('\nthings looked at: 2')

@functools.lru_cache(None)
def shots():
    None
    S = SI(); BA = S['RE']()['BA'](); Q = S['EV']()['every'](); P, A, _ = S['LI']()['whole'](); M = maps(); T = {(t['o']['t']['obs'], t['o']['t']['b']): t for t in turns()}; F = [l.rstrip('\n').split('\t') for l in open(H + '/grs1915_fired.tsv') if l[:1] != '#']; h = F[0]; O = []; own = {}
    for t in turns():
        if np.isfinite(t['start']): own.setdefault(t['day'], []).append(t['start'])
    for r in F[1:]:
        f = dict(zip(h, r)); y = BA['mjy'](f)
        if not np.isfinite(y): continue
        C = [(abs(s['length'] - float(f['length_s'])) + 100 * abs(s['pitch'] / float(f['lowest_pitch']) - 1), i, j) for i, q in enumerate(Q) if q['obs'] == f['pointing'] for j, s in enumerate(q['stretch'])]; c, i, j = min(C); assert c < 6, (f['pointing'], c); q = Q[i]; s = q['stretch'][j]; w = s['row']; nu = A['nu'][slice(*s['track'])] if s['bright'] else A['s_nu'][w['nu_at']:w['nu_at'] + w['sec']]; m = M[int(np.searchsorted(GAIN, q['tt']))]
        a0, b0, x = q['at'], q['at'] + q['b'] - q['a'], q['at'] + s['t1'] - q['a']; g = lambda u, v: (m[:, :1] + m[:, 1:] @ np.array([A[k][max(u, a0):min(v, b0)] for k in ('b0', 'b1', 'b2')], float)).mean(1) if min(v, b0) - max(u, a0) > 3 else np.full(3, np.nan); before, after = g(x - 25, x - 10), g(x + 6, x + 20) if s['end'] else np.full(3, np.nan); sh = (after[2] / after.sum()) / (before[2] / before.sum()); st = float(np.median(nu[8:30])) if s['start'] and len(nu) > 40 else np.nan
        t = T.get((q['obs'], s['t1'])); O.append(dict(id='%s@%d' % (q['obs'], s['t0']), obs=q['obs'], day=q['day'], y=y, band='2.2 um' if f['flareK_mJy'] else '15 GHz', n=float(s['length']), start=st, ownstart=st if np.isfinite(st) else float(np.median(own[q['day']])) if q['day'] in own else np.nan, low=float(s['pitch']), rel=float(w['end_pitch']), end=bool(s['end']), begun=bool(s['start']), deep=bool(s['deep']), x='cut' if not s['end'] else 'none' if not np.isfinite(sh) else 'hard' if sh >= SOFT else 'dark' if after.sum() < before.sum() else 'lit', sh=sh, gone=before[2] - after[2], before=before, after=after, t=t, silence=(t['tock']['n'] if t['tock'] else 0.) if t else np.nan))
    return O
def handed(x, y, d, g, n=4000):
    None
    from scipy.stats import rankdata
    k = np.isfinite(x) & np.isfinite(y); a, b = V(x[k], d[k]), V(y[k], d[k]); c = lambda u: float(np.corrcoef(rankdata(u), rankdata(b))[0, 1]); r = c(a) if len(a) > 4 and np.ptp(a) > 0 else np.nan; return (r, np.mean([abs(c(g.permutation(a))) >= abs(r) - 1e-9 for _ in range(n)]) if np.isfinite(r) else np.nan, len(a))
if mode == 'shot':
    from scipy.stats import rankdata
    O = shots(); g = np.random.default_rng(12); c = lambda k: np.array([o[k] for o in O]); d, y, x, low, rel = (c(k) for k in ('day', 'y', 'x', 'low', 'rel')); st, own = c('start').astype(float), c('ownstart').astype(float); soft = np.isin(x, ('dark', 'lit')); whole = c('end') & c('begun') & c('deep'); looked = 0
    read_ = lambda o: '%.0f mJy at %s, start %s, lowest %s%.2f, %.0f s, exit %s' % (o['y'], o['band'], '%.2f' % o['start'] if np.isfinite(o['start']) else 'not seen', '' if o['end'] else 'at most ', o['low'], o['n'], o['x']); why = lambda o: 'never sank under 5.5' if not o['deep'] else 'start not seen' if o['end'] else 'end not seen'
    A = {}; [A.setdefault(why(o), {}).__setitem__(o['id'], read_(o)) for o, w in zip(O, whole) if not w]; ledger('measured shots', [o['id'] for o in O], [o['id'] for o, w in zip(O, whole) if w], A, show=False)
    with open(H + '/grs1915_split_shots.tsv', 'w') as f:
        f.write('# GRS 1915+105: every measured radio or infrared shot beside its own dip, by grs1915_split.py shot. shot in mJy on the 15 GHz peak scale (infrared: 2.2 micron, dust off); start from the day\'s other dips where the dip\'s own was not seen; hard light in keV a second a square cm, 13 to 60 keV\n' + '\t'.join(('pointing', 'day', 'band', 'shot_mJy', 'seconds', 'start_beat', 'start_own', 'lowest_beat', 'release_beat', 'end_seen', 'exit', 'hard_before', 'hard_after', 'silence_s')) + '\n')
        for o in O: f.write('\t'.join(map(str, (o['id'], o['day'], o['band'], '%.1f' % o['y'], '%.0f' % o['n'], '%.2f' % o['ownstart'], int(np.isfinite(o['start'])), '%.2f' % o['low'], '%.2f' % o['rel'], int(o['end']), o['x'], '%.2f' % o['before'][2], '%.2f' % o['after'][2], '%.0f' % o['silence']))) + '\n')
    print('written: grs1915_split_shots.tsv, %d shots on %d days: ' % (len(O), len(set(d))) + ', '.join('%s %d on %d' % (k, (x == k).sum(), len(set(d[x == k]))) for k in ('dark', 'lit', 'hard', 'none', 'cut')))
    sz = own / low - 1; add = 1 / low - 1 / own; gone = c('gone').astype(float); sil = c('silence').astype(float); tt = c('t'); fl = np.array([flash([t])[0].sum() if t else np.nan for t in tt]); miss = np.array([lost([t], 60)[0][0].sum() if t else np.nan for t in tt]); hs = gone * np.where(sil > 0, sil, np.nan); C = {'the stretch, start over lowest': sz, 'the lowest beat': low, 'the start beat': own, 'the release beat': rel, 'hard light at the release': np.array([o['before'][2] for o in O]), 'hard light gone, a second': gone, 'the hard share, after over before': c('sh').astype(float), 'all light missing in the first minute': miss, 'the flash over the release level': fl, 'the silence, seconds (0 = the beat ran on)': sil, 'hard light gone x the silence': hs, 'the dip\'s seconds': c('n')}
    print('\nWHAT THE SHOT GOES WITH, rank from day to day (chance, days handed round): every row | dips seen whole | whole ones whose hard light goes')
    for n, v in C.items(): q = [handed(np.where(k, v, np.nan), y, d, g) for k in (np.ones(len(O), bool), whole, whole & soft)]; looked += 3; print('   %-44s ' % n + ' | '.join('%+.2f (%.4f) on %d' % z for z in q))
    print('\nTHE SHOT FOR EACH UNIT OF STRETCH (AH53), mJy, middle day, half between; spread = times, day to day'); sp = lambda v, k: (lambda z: (np.exp(np.median(z)), *np.exp(np.quantile(z, [.25, .75])), np.exp(np.std(z, ddof=1)), len(z)))(np.log(V(np.maximum(v[k], .1), d[k])))
    for n, k in (('hard light goes, seen whole', whole & soft), ('hard light goes, every row, start from the day where not seen', soft & c('deep') & np.isfinite(sz)), ('hard light stays, seen whole', whole & (x == 'hard')), ('hard light stays, every row', (x == 'hard') & c('deep') & np.isfinite(sz)), ('all, seen whole', whole), ('cut by the end of the view: at most', (x == 'cut') & c('deep') & np.isfinite(sz) & (sz > .1))): q = sp(y / sz, k); r = sp(y / add, k); e = sp(y, k); looked += 3; print('   %-62s %5.1f (%.1f to %.1f), spread x%.2f, %d days | for each second a beat grew by %4.0f, x%.2f | no ruler %4.0f, x%.2f' % (n, *q, r[0], r[3], e[0], e[3]))
    k = whole & soft; f = lambda yy: np.std(np.log(V(yy / sz[k], d[k])), ddof=1); s0 = f(y[k]); U = np.array(sorted(set(d[k]))); my = {u: np.median(y[k][d[k] == u]) for u in U}; R = []
    for _ in range(4000): h = dict(zip(U, g.permutation([my[u] for u in U]))); R.append(f(np.array([h[u] * a / my[u] for u, a in zip(d[k], y[k])])))
    print('   the shots handed round among those days: as steady as x%.2f in %.4f of 4,000 (middle x%.2f)' % (np.exp(s0), np.mean(np.array(R) <= s0 + 1e-9), np.exp(np.median(R))))
    k = whole & np.isin(x, ('dark', 'lit', 'hard')); r = np.log(np.maximum(y / sz, .1)); G = {}; [G.setdefault((u, v), []).append(w) for u, v, w in zip(d[k], soft[k], r[k])]; key = list(G); val = np.array([np.median(G[q]) for q in key]); lab = np.array([q[1] for q in key]); gap = np.median(val[lab]) - np.median(val[~lab]); R = [abs(np.median(val[p]) - np.median(val[~p])) >= abs(gap) - 1e-9 for p in (g.permutation(lab) for _ in range(4000))]; looked += 2
    print('   when the hard light goes the shot is x%.2f of what the same stretch gives when it stays: %d days against %d, chance %.4f (which days are which, handed round)' % (np.exp(gap), lab.sum(), (~lab).sum(), np.mean(R))); print('   the same with one band only: ' + ' | '.join('%s: goes %s, stays %s' % (b, *['%.0f mJy a unit on %d days' % (np.exp(np.median(V(r[k & m & (c('band') == b)], d[k & m & (c('band') == b)]))), len(set(d[k & m & (c('band') == b)]))) if (k & m & (c('band') == b)).any() else 'none' for m in (soft, ~soft)]) for b in ('2.2 um', '15 GHz')) + ' | the infrared ones have 3.3 mag of dust taken off; with 2.2, the figure astro-ph/0501624 calls better, they fall by x%.2f' % (10 ** (.4 * 1.1)))
    print('\nONE RATIO, OR DOES IT MOVE WITH THE DAY\'S OWN BEAT? rank of the ratio against the day\'s beats: whole dips whose hard light goes')
    for n, v in (('for each unit of stretch', y / sz), ('for each second a beat grew by', y / add)): k = whole & soft; q = [handed(np.where(k, z, np.nan), v, d, g) for z in (own, rel, low)]; looked += 3; print('   %-32s start %+.2f (%.4f) | release %+.2f (%.4f) | lowest %+.2f (%.4f), %d days' % (n, *q[0][:2], *q[1][:2], *q[2]))
    print('\nTHE ROWS THAT NEVER SANK, as data: ' + '; '.join('%s: %.0f s, lowest %.2f, stretch %.2f, %.0f mJy, exit %s' % (o['id'], o['n'], o['low'], a, o['y'], o['x']) for o, a in zip(O, sz) if not o['deep']))
    F = [l.rstrip('\n').split('\t') for l in open(H + '/grs1915_fired.tsv') if l[:1] != '#']; h = F[0]; W = {q[0]: (float(dict(zip(h, q))['day_swing_mJy']), dict(zip(h, q))['class_kw'], dict(zip(h, q))['radio_words']) for q in F[1:] if dict(zip(h, q))['day_swing_mJy']}; T = turns(); X = exits(T)[0]; print('\nTHE PUBLISHED RADIO DAYS (astro-ph/0112044\'s table: the day\'s own radio swing at 15 GHz), every pointing there with a deep dip that fired'); K = {}
    [K.setdefault(t['o']['t']['obs'], []).append(i) for i, t in enumerate(T) if t['o']['t']['obs'] in W]
    for o, v in sorted(K.items(), key=lambda q: T[q[1][0]]['day']): z = np.array([T[i]['start'] / T[i]['low'] - 1 for i in v]); looked += 1; print('   %d %-16s swing %3.0f mJy (%s, their class %s) | %d dips: %s | lowest %.2f, stretch %s' % (T[v[0]]['day'], o, W[o][0], W[o][2], W[o][1], len(v), ', '.join('%s %d' % (e, (X[v] == e).sum()) for e in ('dark', 'lit', 'hard') if (X[v] == e).any()), np.median([T[i]['low'] for i in v]), '%.2f' % np.nanmedian(z) if np.isfinite(z).any() else 'not seen'))
    print('\nthings looked at: %d' % looked)

def power(y, add, own, d):
    None
    x, z = V(np.log(own), d), V(np.log(np.maximum(y, .1) / add), d); c = np.linalg.lstsq(np.c_[x - x.mean(), np.ones(len(x))], z, rcond=None)[0]; return float(c[0]), float(c[1] - c[0] * x.mean())
def law(y, low, own, d, g, n=600, err=.024):
    None
    from scipy.stats import rankdata
    rk = lambda a, b: float(np.corrcoef(rankdata(a), rankdata(b))[0, 1]); add = 1 / low - 1 / own; U = np.array(sorted(set(d))); p, lk = power(y, add, own, d); left = np.log(np.maximum(y, .1) / add) - lk - p * np.log(own); day = {u: np.median(left[d == u]) for u in U}; ins = np.array([a - day[u] for a, u in zip(left, d)]); read = lambda yy: (power(yy, add, own, d)[0], rk(V(yy / (own * add), d), V(own, d)), rk(V(yy / add, d), V(own, d))); L = np.mean(np.log(own)); W = {}
    for true in (0., .5, 1.):
        W[true] = []
        for _ in range(n): o_ = own * np.exp(g.normal(0, err, len(own))); dd = dict(zip(U, g.permutation([day[u] for u in U]))); W[true].append(read(np.exp(lk + (p - true) * L + true * np.log(o_) + np.array([dd[u] for u in d]) + g.permutation(ins)) * np.maximum(1 / low - 1 / o_, 1e-4)))
        W[true] = np.array(W[true])
    return read(y), W
if mode == 'law':
    O = shots(); g = np.random.default_rng(17); c = lambda k: np.array([o[k] for o in O]); d0, y0, x0, low0, own0, b0 = c('day'), c('y').astype(float), c('x'), c('low').astype(float), c('ownstart').astype(float), c('band'); whole = c('end') & c('begun') & c('deep') & np.isfinite(own0); soft = np.isin(x0, ('dark', 'lit')); looked = 0
    ledger('measured shots', [o['id'] for o in O], [o['id'] for o, k in zip(O, whole & soft) if k], {'not seen whole, or the hard light stays (read in mode shot)': {o['id']: '%.0f mJy, lowest %.2f, exit %s' % (o['y'], o['low'], o['x']) for o, k in zip(O, whole & soft) if not k}}, show=False)
    print('AH53, WHICH RULER? shot = k x (seconds a beat grew by) x (start beat to the p). p = 1: one shot for each unit of stretch. p = 0: one shot for each second a beat grew by')
    for name, k in (('whole dips whose hard light goes', whole & soft), ('the same, 15 GHz only', whole & soft & (b0 == '15 GHz')), ('every deep dip with a start and an end, all exits', whole)):
        d, y, own, low = d0[k], y0[k], own0[k], low0[k]; h, W = law(y, low, own, d, g); U = sorted(set(d)); looked += 3; print('   %s: %d shots on %d days, starts %.2f to %.2f | the hole: p = %+.2f; rank against the start: shot for a unit of stretch %+.2f, for a second grown by %+.2f' % (name, k.sum(), len(U), own.min(), own.max(), *h))
        for true, R in W.items(): lo, md, hi = np.quantile(R, [.05, .5, .95], axis=0); print('      planted p = %.1f: comes back %+.2f (9 in 10 between %+.2f and %+.2f); ranks %+.2f (%+.2f to %+.2f) and %+.2f (%+.2f to %+.2f) | worlds as low as the hole: p %.3f, first rank %.3f; as high: p %.3f, second rank %.3f' % (true, md[0], lo[0], hi[0], md[1], lo[1], hi[1], md[2], lo[2], hi[2], np.mean(R[:, 0] <= h[0]), np.mean(R[:, 1] <= h[1]), np.mean(R[:, 0] >= h[0]), np.mean(R[:, 2] >= h[2])))
        if name.startswith('whole'): add = 1 / low - 1 / own; one = {u: power(y[d != u], add[d != u], own[d != u], d[d != u])[0] for u in U}; print('      one day left out at a time: p between %+.2f (without %d) and %+.2f (without %d)' % (min(one.values()), min(one, key=one.get), max(one.values()), max(one, key=one.get))); looked += len(one)
    print('\nthings looked at: %d' % looked)

HZ = {'infrared': 2.998e8 / 2.2e-6, 'radio15': 2.998e8 / .0200, 'radio8': 2.998e8 / .036, 'radio5': 2.998e8 / .06}; CM = {'infrared': .00022, 'radio15': 2.0, 'radio8': 3.6, 'radio5': 6.0}; KEV = 1.602e-12; THIN = 10 ** (.4 * 1.1)
@functools.lru_cache(None)
def FL():
    N = {'__file__': H + '/grs1915_flares.py', '__name__': 'x'}; exec(open(H + '/grs1915_flares.py').read(), N); return N
@functools.lru_cache(None)
def colors():
    None
    o = {}
    for n in ('infrared_50674', 'infrared_50675', 'infrared_50700', 'infrared_52482', 'infrared_52483', 'radio15_50381', 'radio15_50583', 'radio15_50698', 'radio15_50706', 'radio15_51343', 'radio8_50583', 'radio8_50700'): o[n] = FL()['curve'](n) * np.array([1, FL()['RED'].get(n, 1.)])
    v = np.loadtxt(H + '/raw/grs1915/curves/radio5_50583.tsv'); o['radio5_50583'] = v[~(((v[:, 0] > 50583.6) & (v[:, 1] > 75)) | (v[:, 0] > 50583.67))]
    return {n: v[np.argsort(v[:, 0])] for n, v in o.items()}
def rise(v, t0, band, more=0):
    None
    w, a, b, c, d = FL()['RULE']['infrared' if band == 'infrared' else 'radio15']; s = (v[:, 0] - t0) * 86400; G = np.arange(a, 3601, 15.); k = np.abs(s[None] - G[:, None]) <= w / 2; m = np.array([np.median(v[q, 1]) if q.sum() >= (3 if band == 'infrared' and len(v) > 200 else 1) else np.nan for q in k]); ok = np.isfinite(m); p, q = (G >= c) & (G <= d) & ok, (G <= b) & ok
    if p.sum() < 10 or q.sum() < 3: return None
    i = np.where(p)[0][np.nanargmax(m[p])]; q &= G < G[i]
    if q.sum() < 3 or m[i] - np.nanmin(m[q]) <= 0: return None
    j = np.where(q)[0][np.nanargmin(m[q])]; z = m[i] - m[j]; h = m[j] + z / 2; K = np.where(ok)[0]; u = max(x for x in K if j <= x <= i and m[x] < h); y = min(x for x in K if x > u); f = next((x for x in K if x > i and m[x] < h), None); e = next((x for x in K if x > i and m[x] < m[j] + .1 * z), None)
    if e is None or (more and G[e] > more): e = max(x for x in K if not more or G[x] <= more)
    g = np.arange(j, e + 1); return dict(size=z, top=G[i], valley=G[j], half=(G[u] + G[y]) / 2, hole=G[y] - G[u] - 15, down=G[f] if f else np.nan, end=G[e], sum=float(np.sum(np.interp(g, K, m[K]) - m[j]) * 15), seen=float(ok[g].mean()))
@functools.lru_cache(None)
def flights():
    None
    S = SI(); Q = S['EV']()['every'](); A = S['LI']()['whole']()[1]; M = maps(); T = {(t['o']['t']['obs'], t['o']['t']['b']): t for t in turns()}; O = []
    for n, v in colors().items():
        J = []
        for q in Q:
            base = q['tt'] - (63.184 if q['day'] < 51179 else 64.184) / 86400; a0, b0 = q['at'], q['at'] + q['b'] - q['a']
            for j, s in enumerate(q['stretch']):
                day = base + (s['t1'] - q['a']) / 86400
                if s['pitch'] < 5.5 and s['end'] and v[0, 0] <= day <= v[-1, 0]: J.append((day, q, j, s, a0, b0))
        for day, q, j, s, a0, b0 in J:
            nx = min([86400 * (u[0] - day) for u in J if u[0] > day] or [0]); r = rise(v, day, n.split('_')[0], nx); m = M[int(np.searchsorted(GAIN, q['tt']))]; x = a0 + s['t1'] - q['a']; g = lambda u, w: (m[:, :1] + m[:, 1:] @ np.array([A[k][max(u, a0):min(w, b0)] for k in ('b0', 'b1', 'b2')], float)).mean(1) if min(w, b0) - max(u, a0) > 3 else np.full(3, np.nan); be, af = g(x - 25, x - 10), g(x + 6, x + 20); t = T.get((q['obs'], s['t1'])); y = next((u for u in q['stretch'][j + 1:] if u['t0'] - s['t1'] < 30), None); k = (t['tock']['n'], t['tock']['end']) if t and t['tock'] else (y['length'], y['end']) if t is None and y and y['pitch'] > 5.5 else (0, True)
            O.append(dict(id='%s %s@%d' % (n, q['obs'], s['t0']), night=n, when=day, band=n.split('_')[0], day=q['day'], r=r, share=(af[2] / af.sum()) / (be[2] / be.sum()), light=af.sum() / be.sum(), silence=k, low=float(s['pitch']), rel=float(s['row']['end_pitch']) if np.isfinite(s['row']['end_pitch']) else np.nan, t=t, sure=t is not None, jump=x, a0=a0, b0=b0, map=m))
    return O
NIGHTS = ('infrared_52482', 'infrared_52483')
@functools.lru_cache(None)
def night():
    None
    S = SI(); Q = S['EV']()['every'](); A = S['LI']()['whole']()[1]; O = []
    for n in NIGHTS:
        v = colors()[n]; J = sorted(((q['tt'] - 64.184 / 86400 + (s['t1'] - q['a']) / 86400, i, j) for i, q in enumerate(Q) for j, s in enumerate(q['stretch']) if s['end'] and v[0, 0] <= q['tt'] - 64.184 / 86400 + (s['t1'] - q['a']) / 86400 <= v[-1, 0]))
        for k, (day, i, j) in enumerate(J):
            q, s = Q[i], Q[i]['stretch'][j]
            if s['length'] < 100: continue
            w = s['row']; nu = A['nu'][slice(*s['track'])] if s['bright'] else A['s_nu'][w['nu_at']:w['nu_at'] + w['sec']]; st = float(np.median(nu[8:30])) if s['start'] and len(nu) > 40 else np.nan; t = (v[:, 0] - day) * 86400; nx = min([86400 * (z[0] - day) for z in J[k + 1:]] or [3600]); a, b = v[(t > -120) & (t < 45), 1], v[(t > 60) & (t < min(nx, 1500)), 1]
            O.append(dict(id='%s@%d' % (q['obs'], s['t0']), night=n, n=float(s['length']), nu=nu, start=st, low=float(s['pitch']), whole=bool(s['start']), opens=s['t0'] - q['a'] <= 1, r=rise(v, day, 'infrared', nx), since=min([86400 * (day - z[0]) for z in J[:k] if Q[z[1]]['stretch'][z[2]]['pitch'] < 5.5] or [np.inf]), raw=float(np.quantile(b, .95) - np.median(a)) if len(a) > 1 and len(b) > 3 else np.nan))
    return O
lowest = lambda nu, n: float(np.min(np.convolve(nu[-int(n):], np.ones(15) / 15, 'valid')))
def leans(x, y, group):
    None
    x, y, group = np.log(np.asarray(x, float)), np.log(np.asarray(y, float)), np.asarray(group); f = lambda v: v - np.array([v[group == g].mean() for g in group]); a, b = f(x), f(y); p = float((a * b).sum() / (a * a).sum()); return p, float(np.sqrt(((b - p * a) ** 2).sum() / (len(x) - len(set(group)) - 1) / (a * a).sum()))
if mode == 'size':
    O = night(); W = [o for o in O if o['whole'] and o['low'] < 5.5 and o['r']]; X = [o for o in O if not o['whole'] and o['low'] < 5.5 and o['r']]; Y = [o for o in O if o['low'] >= 5.5]; ledger('stretches of 100 s or more on the two nights of July 2002', [o['id'] for o in O], [o['id'] for o in W], {'under way when the view opened: its start, its seconds and its lowest beat are not known, read below': {o['id']: '%d s seen, %.2f' % (o['n'], o['low']) for o in X}, 'never sank under 5.5 a second, read below': {o['id']: '%d s, %.2f' % (o['n'], o['low']) for o in Y}}, show=False); looked = 0
    print('THE INFRARED SHOT INSIDE ONE NIGHT (27 and 28 July 2002; mJy with 3.3 mag of dust off, x%.2f less with 2.2)' % THIN); say = lambda o: '%-24s %5d s  start %s  lowest %.2f  stretch %s  shot %s, straight off the curve %+.1f' % (o['id'], o['n'], '%.2f' % o['start'] if np.isfinite(o['start']) else '  - ', o['low'], '%.2f' % (o['start'] / o['low'] - 1) if np.isfinite(o['start']) else ' -  ', '%5.1f' % o['r']['size'] if o['r'] else 'none ', o['raw'])
    print('\nwhole dips:'); [print('   ' + say(o)) for o in W]; y, g = [o['r']['size'] for o in W], [o['night'] for o in W]; st = [o['start'] / o['low'] - 1 for o in W]; n = [o['n'] for o in W]; a, b = leans(st, y, g), leans(n, y, g); looked += 2; print('   the shot goes with the stretch (%.2f to %.2f) to a power of %+.2f, one error %.2f; with the dip\'s seconds (%d to %d) %+.2f, one error %.2f; %d dips, %d nights, each night its own level' % (min(st), max(st), *a, min(n), max(n), *b, len(W), len(set(g))))
    h = np.random.default_rng(21); left = np.std([np.log(v) - np.mean([np.log(u) for u, k in zip(y, g) if k == q]) for v, q in zip(y, g)], ddof=2); looked += 2
    for true in (0., 1.): R = [leans(st, np.exp(true * np.log(st) + h.normal(0, left, len(st))), g)[0] for _ in range(2000)]; print('      planted %.0f with the hole\'s own scatter (%.1f in 100): reads %+.2f, 9 in 10 between %+.2f and %+.2f; as near the hole\'s %+.2f in %.0f of 100' % (true, 100 * left, np.median(R), *np.quantile(R, [.05, .95]), a[0], 100 * np.mean(np.abs(np.array(R) - true) >= abs(a[0] - true))))
    print('\ndips already under way when the view opened, so the seconds and the lowest beat are only what was left to see. Beside them the lowest beat of the whole dips over the same last seconds:');
    for o in X: z = [lowest(w['nu'], o['n']) for w in W if len(w['nu']) >= o['n']]; looked += 1; print('   ' + say(o) + ' | this one %.2f, the whole ones %.2f to %.2f' % (lowest(o['nu'], o['n']), min(z), max(z)))
    print('\nstretches that never sank under 5.5 a second:'); k = np.median(np.array(y) / np.array(st)); [print('   ' + say(o) + ('; one shot for each unit of stretch would give %.1f' % (k * (o['start'] / o['low'] - 1)) if np.isfinite(o['start']) else '') + ('; %d s after a deep dip let go, whose shot is still on the curve: the reader\'s size is that one\'s' % o['since'] if o['since'] < 1000 else '')) for o in Y]; looked += len(Y); print('   nothing on these nights lies between a stretch of %.2f and one of %.2f, so a ramp and a switch are not told apart here' % (max([o['start'] / o['low'] - 1 for o in Y if np.isfinite(o['start'])]), min(st))); print('\nthings looked at: %d' % looked)
def unseen(o):
    None
    j = o['when']; t = (colors()[o['night']][:, 0] - j) * 86400; a = np.r_[t[t <= 0][-1:], t[(t > 0) & (t < o['r']['half'])], t[t >= o['r']['half']][:1]]; k = int(np.argmax(np.diff(a))) if len(a) > 1 else 0; return (float(a[k + 1] - a[k]), float(a[k]), float(a[k + 1])) if len(a) > 1 else (0., 0., 0.)
def owed(o):
    None
    A = SI()['LI']()['whole']()[1]; j, a0, b0, m = o['jump'], o['a0'], o['b0'], o['map']; c = lambda u, w: (m[:, :1] + m[:, 1:] @ np.array([A[k][max(u, a0):min(w, b0)] for k in ('b0', 'b1', 'b2')], float))[2]; r = c(j - 25, j - 10).mean(); z = c(j + 6, j + 400); y = np.convolve(z, np.ones(15) / 15, 'valid') if len(z) > 30 else np.array([0.]); ok = bool((y >= r).any()); n = int(np.argmax(y >= r)) if ok else len(z); return float((r - z[:n]).sum()), n + 6, ok
def later(a, b, w=300, L=np.arange(-600, 2401, 10)):
    None
    ta, tb = (a[:, 0] - a[0, 0]) * 86400, (b[:, 0] - a[0, 0]) * 86400; best = (9.,)
    for l in L:
        x = tb - l; j = np.searchsorted(ta, x); k = (j > 0) & (j < len(ta)); k[k] &= (ta[j[k]] - ta[j[k] - 1]) < w
        if k.sum() < 20: continue
        X = np.c_[np.ones(k.sum()), np.interp(x[k], ta, a[:, 1])]; c = np.linalg.lstsq(X, b[k, 1], rcond=None)[0]; e = float(np.mean((b[k, 1] - X @ c) ** 2) / np.var(b[k, 1]))
        if c[1] > 0 and e < best[0]: best = (e, float(l), c, int(k.sum()), float(np.std(b[k, 1] - X @ c)))
    return best
if mode == 'flight':
    O = flights(); g = np.random.default_rng(13); looked = 0; kind = lambda o: 'stays' if o['share'] >= SOFT else 'goes'
    ledger('shots beside a dip that ends in view', [o['id'] for o in O], [o['id'] for o in O if o['r']], {'the curve has no valley or no top there': {o['id']: 'lowest %.2f' % o['low'] for o in O if not o['r']}}, show=False); O = [o for o in O if o['r']]
    print('WHEN EACH COLOR COMES, seconds after the jump: half up (+- half a hole in the curve), top, half down | silence | size, mJy | lowest beat, release beat | light after over before, hard share after over before')
    for o in sorted(O, key=lambda o: (list(HZ).index(o['band']), kind(o), o['id'])): r = o['r']; looked += 1; print('   %-46s hard light %-5s %5.0f%-6s %5.0f %5.0f | %4d%s | %4.0f | %.2f, %s | x%.2f, x%.2f%s' % (o['id'], kind(o), r['half'], ' +-%d' % (r['hole'] / 2) if r['hole'] > 30 else '', r['top'], r['down'], o['silence'][0], '' if o['silence'][1] else '+', r['size'], o['low'], '%.2f' % o['rel'] if np.isfinite(o['rel']) else '-', o['light'], o['share'], '' if o['sure'] else ' (its beat does not stand clear, or under 45 s of view after it: kept)'), '' if unseen(o)[0] < 600 else '      no point in this curve from %.0f to %.0f s: this dip\'s own shot can have climbed unseen in there, and this is what came after' % unseen(o)[1:])
    f = lambda v: '%.0f (%.0f to %.0f)' % (np.median(v), min(v), max(v)); I = [o for o in O if o['band'] == 'infrared']; a, b = [o for o in I if kind(o) == 'goes'], [o for o in I if kind(o) == 'stays']; print('\nTHE INFRARED, 2.2 micron, every shot: middle (least to most)')
    for n, u in (('hard light goes', a), ('hard light stays', b)): bt = [o['r']['half'] * o['rel'] for o in u if np.isfinite(o['rel'])]; looked += 4; print('   %-16s %d shots on %d nights: half up %s s = %s of its release beats | top %s s | silence %s s | counted from the beat\'s return: half up %s, top %s' % (n, len(u), len({o['day'] for o in u}), f([o['r']['half'] for o in u]), f(bt), f([o['r']['top'] for o in u]), f([o['silence'][0] for o in u]), f([o['r']['half'] - o['silence'][0] for o in u]), f([o['r']['top'] - o['silence'][0] for o in u])))
    from scipy.stats import rankdata
    k = [o for o in a if o['silence'][1]]; x, y = [o['silence'][0] for o in k], [o['r']['half'] for o in k]; c = lambda u: np.corrcoef(rankdata(u), rankdata(y))[0, 1]; print('   does the half-rise wait for the beat? where the hard light goes, half up against the silence: rank %+.2f on %d shots (chance %.2f)' % (c(x), len(k), np.mean([abs(c(g.permutation(x))) >= abs(c(x)) - 1e-9 for _ in range(4000)]))); looked += 1
    nights = {n: [o for o in b if o['night'] == n] for n in sorted({o['night'] for o in b})}
    def chance(g): return [z['half'] for n in nights for z in [rise(colors()[n], g.uniform(colors()[n][0, 0] + .01, colors()[n][-1, 0] - .02), 'infrared') for _ in range(100)] if z]
    U, U2 = chance(g), chance(np.random.default_rng(14))
    lo, hi = np.quantile([o['r']['half'] for o in b], [.1, .9]); print('   the same rule from random moments of the two nights whose hard light stays: half up inside %.0f to %.0f s in %.0f of 100 (another seed: %.0f; the hole\'s own jumps: %.0f of 100)' % (lo, hi, *[100 * np.mean([(lo <= z <= hi) for z in u]) for u in (U, U2)], 100 * np.mean([lo <= o['r']['half'] <= hi for o in b])))
    print('\nCOLOR AFTER COLOR, one night, whole curves laid on each other: seconds later, for each cm of wave; plants = the first color handed on with that delay, the second one\'s own points and scatter, 12 worlds each')
    for x, y in (('radio15_50583', 'radio8_50583'), ('radio8_50583', 'radio5_50583'), ('radio15_50583', 'radio5_50583'), ('infrared_50700', 'radio8_50700')):
        a, b = colors()[x], colors()[y]; q = later(a, b); cm = CM[y.split('_')[0]] - CM[x.split('_')[0]]; h = []; looked += 1
        if '50583' in y:
            for u in (lambda z: z[:, 0] < 50583.45, lambda z: z[:, 0] > 50583.45): e = later(a[u(a)], b[u(b)]); h.append(e[1] if len(e) > 1 else np.nan); looked += 1
        P = []
        for true in (0, 300, 600, 900): f_ = np.interp((b[:, 0] - a[0, 0]) * 86400 - true, (a[:, 0] - a[0, 0]) * 86400, a[:, 1]); P.append([later(a, np.c_[b[:, 0], q[2][0] + q[2][1] * f_ + g.normal(0, q[4], len(b))])[1] - true for _ in range(12)])
        print('   %-15s to %-13s %5.0f s later (%.0f a cm), carries %.0f of 100 of its swings, size x%.2f, %d points%s | plants off by %+.0f, never over %.0f' % (x, y, q[1], q[1] / cm, 100 * (1 - q[0]), q[2][1], q[3], '; the two halves of the night %.0f and %.0f' % tuple(h) if h else '', np.median(P), np.max(np.abs(P))))
    print('\nTHE LIGHT IN THE SHOT ITSELF, at our door: frequency x its light added up over its valley; radio at 2 cm from the paper\'s own height x time (grs1915_throws.tsv)')
    R = []
    for o in sorted(I, key=lambda o: (kind(o), o['id'])):
        r, t = o['r'], o['t']; e = HZ['infrared'] * r['sum'] * 1e-29; R.append((kind(o), o['day'], e / KEV, r['seen'])); T = [t] if t else None; x = flash(T)[0].sum() if t else np.nan; hard, back, ok = owed(o); looked += 3
        R[-1] += (x, hard, back, ok); print('   %-46s hard light %-5s %5.0f mJy s, %.0f of 100 of it in view: %.2e J/m2 = %4.0f keV/cm2 | flash at the jump %4.0f | hard light missing till it is back at its release level %4.0f, %d%s s | shot over stretch %s' % (o['id'], kind(o), r['sum'], 100 * r['seen'], e, e / KEV, x, hard, back, '' if ok else '+', '%.0f mJy' % (r['size'] / (t['start'] / t['low'] - 1)) if t and np.isfinite(t['start']) else '-'))
    for n in ('goes', 'stays'): u = [z for z in R if z[0] == n]; print('   infrared, hard light %-5s: shot %.0f keV/cm2 (%.0f to %.0f), middle of %d shots = %.2e J/m2; flash %.0f; hard light missing %.0f in %.0f s; shot over that %.2f' % (n, *np.quantile([z[2] for z in u], [.5, 0, 1]), len(u), np.median([z[2] for z in u]) * KEV, np.nanmedian([z[4] for z in u]), np.median([z[5] for z in u]), np.median([z[6] for z in u]), np.median([z[2] / z[5] for z in u if z[5] > 0]) if any(z[5] > 0 for z in u) else np.nan))
    print('   all of these have 3.3 mag of dust taken off, as printed; with 2.2 mag, the figure astro-ph/0501624 calls better for this hole, every infrared number is %.2f times less: %s' % (THIN, ', '.join('hard light %s %.1e J/m2, %.2f of the hard light missing' % (n, np.median([z[2] for z in R if z[0] == n]) * KEV / THIN, np.median([z[2] / z[5] for z in R if z[0] == n and z[5] > 0]) / THIN) for n in ('goes', 'stays'))))
    W = [l.rstrip('\n').split('\t') for l in open(H + '/grs1915_throws.tsv') if l[:1] != '#']; h = W[0]; W = [dict(zip(h, w)) for w in W[1:]]; F = np.array([float(w['fluence_Jys']) for w in W if w['fluence_Jys']]); D = np.array([int(float(w['day'])) for w in W if w['fluence_Jys']]); q = HZ['radio15'] * F * 1e-26; print('   radio, 2 cm: %d throws on %d days, %.0f Jy s the middle day (%.0f to %.0f) = %.1e J/m2 = %.1e keV/cm2 | one 2.2 micron photon %.2e J, one 2 cm photon %.2e J, one 20 keV photon %.2e J' % (len(F), len(set(D)), np.median(V(F, D)), F.min(), F.max(), np.median(V(q, D)), np.median(V(q, D)) / KEV, 6.626e-34 * HZ['infrared'], 6.626e-34 * HZ['radio15'], 20 * 1.602e-16))
    print('\nthings looked at: %d' % looked)

OUT = H + '/split_rows'
if mode == 'rows':
    T = turns(); X = exits(T)[0]; d = np.array([t['day'] for t in T]); tk = np.array([t['tock'] is not None for t in T]); col = lambda f: np.array([f(t) for t in T], float); n, b, st, lo, re = (col(lambda t: t[c]) for c in ('n', 'beats', 'start', 'low', 'rel')); sl = col(lambda t: t['tock']['n'] if t['tock'] else np.nan); R = []; O = [o for o in flights() if o['r']]; PCA = 'RXTE PCA, HEASARC archive; grs1915_split_rows_out.txt'; J = lambda v: '%.1e' % (v * KEV); CM2 = 1e4
    BANDS = (('hard light', '13 to 60 keV', 2), ('middle light', '5 to 13 keV', 1), ('soft light', '2.5 to 5 keV', 0)); goes = {'dark': 'goes dark', 'lit': 'goes bright', 'hard': 'hard light stays', 'shallow': 'never sank'}; PLAIN = {'dark': ('the hot cloud near the hole is cooled or thrown out', 'the disk dims with it', 'the disk dims with it; what it gives off under 2.5 keV is not seen'), 'lit': ('the hot cloud near the hole is cooled or thrown out', 'the disk shows itself, brighter than before', 'the disk shows itself, brighter than before'), 'hard': ('the hot cloud stays and goes on beating',) + ('the disk goes on as it was',) * 2, 'shallow': ('the hot cloud stays and goes on beating',) + ('the inner disk has only partly filled and empties again at once',) * 2}
    def row(corner, step, wi='', wo='', tb='', own='', share='', joules='', ph='', src=PCA, hat='', counted='', plain='', note=''): R.append({'corner': corner, 'system': 'GRS 1915+105', 'step': step, 'wave_in': wi, 'wave_out': wo, 'time_between': tb, 'own_ticks': own, 'share': share, 'joules': joules, 'source': src, 'relativity': 'none used', 'time_pulled': '', 'gap': '', 'hat': hat, 'note': note, 'photons': ph, 'counted': counted, 'ordinary reading:': plain})
    way = lambda j: ' (counted the second way x%.2f to x%.2f)' % tuple(v[j] for v in second()); many = lambda k: '%d dips on %d days' % (k.sum(), len(set(d[k]))); parts3 = lambda z, D: 'soft %.0f, middle %.0f, hard %.0f of 100' % tuple(100 * mid(z[:, j] / z.sum(1), D)[0] for j in range(3))
    def leap(x, U, D, beat, many_, note):
        w = lambda v: mid(np.asarray(v, float), D)[0]; r, a = win(U, -25, -10), win(U, 6, 20); g = a - r; pg = np.array([photons(v, t['ep']) - photons(u, t['ep']) for u, v, t in zip(r, a, U)]); own = '%.0f to %.0f of its release beats' % (6 * beat, 20 * beat)
        for name, band, j in BANDS: row('LIGHT', '%s: the jump, %s' % (goes[x], name), band, 'x%.2f of what it was' % w(a[:, j] / r[:, j]), '6 to 20 s after the jump', own, 'its share of the light %.0f to %.0f of 100' % (100 * w(r[:, j] / r.sum(1)), 100 * w(a[:, j] / a.sum(1))), '%+.1e J/m2 each second%s' % (w(g[:, j]) * KEV, way(j)), '%+.0f a m2 each second' % (CM2 * w(pg[:, j])), counted='falls on %d of %s' % ((g[:, j] < 0).sum(), many_), plain=PLAIN[x][2 - j])
        row('LIGHT', goes[x] + ': the jump, all three bands together', '2.5 to 60 keV', 'x%.2f of what it was' % w(a.sum(1) / r.sum(1)), '6 to 20 s after the jump', own, '', '%+.1e J/m2 each second%s' % (w(g.sum(1)) * KEV, way(3)), '%+.0f a m2 each second' % (CM2 * w(pg.sum(1))), counted='falls on %d of %s' % ((g.sum(1) < 0).sum(), many_), note=note)
    JJ = [o for o in jumps() if not o['why']]; jx = np.isin(exits(JJ)[0], ('dark', 'lit')); jd = np.array([o['day'] for o in JJ]); jk = np.array([o['kind'] == 'deep' for o in JJ]); like = 'Like for like, one vote a day: the hard light goes at the end of %.0f in 100 deep dips, and of %.0f in 100 stretches that never sank' % tuple(100 * share_of(jx[q], jd[q])[0] for q in (jk, ~jk)); ids = ruled(); used = int(np.isfinite(ids[1][:, 5]).sum())
    row('ENERGY', 'the ruler: the detector\'s counts turned into joules', '2.5 to 60 keV', '', '16 s a spectrum', '', '', 'the second way of counting reads soft x%.2f to x%.2f, middle x%.2f to x%.2f, hard x%.2f to x%.2f of the first' % tuple(v for j in range(3) for v in (second()[0][j], second()[1][j])), src='RXTE PCA, HEASARC archive; grs1915_split_ruler_out.txt', counted='%d of %d spectra used; %d kept apart, a detector off or the hole not in view' % (used, len(ids[1]), len(ids[1]) - used), plain='two ways of undoing one detector\'s response; the first follows the light\'s curve, the second takes each channel at its middle', note='every joule on these rows is counted the first way, the detector\'s own background off')
    for x in ('dark', 'lit', 'hard'):
        k = X == x; U = [t for t, z in zip(T, k) if z]; D = d[k]; w = lambda v: mid(np.asarray(v, float), D)[0]; r, a, f = win(U, -25, -10), win(U, 6, 20), flash(U); g = a - r; beat = w(re[k]); e = np.array([np.nansum(t['dip'], 1) for t in U]); fine = np.isfinite(n[k]); pt = np.array([photons(np.nanmean(t['dip'], 1), t['ep']).sum() * t['dip'].shape[1] if t['dip'].shape[1] else np.nan for t in U])
        row('TIME', goes[x] + ': the tick, the beat sinks and climbs back', '%.2f Hz (not a photon: the beat at its start)' % w(st[k]), '%.2f Hz (not a photon: the beat at its lowest; it lets go at %.2f)' % (w(lo[k]), beat), '%.0f s' % w(n[k]), '%.0f beats' % w(np.where(fine, b[k], np.nan)), parts3(e, D), '%s J/m2 at Earth over the tick; %s a beat' % (J(w(np.where(fine, e.sum(1), np.nan))), J(w(np.where(fine, e.sum(1) / b[k], np.nan)))), '%.1e a m2 over the tick; %.0f a m2 a beat' % (CM2 * w(np.where(fine, pt, np.nan)), CM2 * w(np.where(fine, pt / b[k], np.nan))), counted=many(k), plain='the inner disk empties and fills again, and the beat follows its inner edge')
        leap(x, U, D, beat, many(k), {'dark': 'no band comes up to pay for the hard light: soft or middle rises on %d of %d dips, both on %d. %s' % (((g[:, :2] > 0).any(1)).sum(), len(g), ((g[:, :2] > 0).all(1)).sum(), like), 'lit': (lambda q: 'soft and middle come up on every one of %d dips: %+.1e J/m2 a second on the mean day, against %+.1e of hard light, %.0f to 1. The hard light dips and is back in about 40 s, and from day to day the more the others rise the less of it is lost, so dip by dip it is no payment. %s' % (len(g), q[2] * KEV, q[3] * KEV, abs(q[2] / q[3]), like))(paid(U, D, 6, 20)), 'hard': 'nothing moves'}[x])
        row('LIGHT', goes[x] + ': the flash at the jump', '2.5 to 60 keV', '', '16 s round the jump', '%.0f of its release beats' % (16 * beat), parts3(f, D), '%s J/m2 over the release level' % J(w(f.sum(1))), counted=many(k), plain='the inner disk fills in a rush', note='%.1f s of its light at the release' % w(f.sum(1) / r.sum(1)))
        z, m = lost(U); s_ = np.isfinite(m); q = k & tk; given = np.array([np.nansum(t['sil'], 1) if t['sil'] is not None else np.full(3, np.nan) for t in U]); gone = w(np.where(s_, z.sum(1), np.nan)); ps = np.array([photons(np.nanmean(t['sil'], 1), t['ep']).sum() * t['sil'].shape[1] if t['sil'] is not None else np.nan for t in U])
        row('TIME', goes[x] + ': the silence, the clock is off', '%.2f Hz (not a photon: the beat as it lets go)' % mid(re[q], d[q])[0], 'none: no beat stands', '%.0f s' % mid(sl[q], d[q])[0], '%.0f beats that never came' % mid((sl * re)[q], d[q])[0], parts3(given, D), 'gives off %s J/m2; %s J/m2 %s its release level' % (J(w(given.sum(1))), J(abs(gone)), 'under' if gone > 0 else 'over'), '%.1e a m2' % (CM2 * w(ps)), counted='silent after %d of %s' % (q.sum(), many(k)), plain='a soft, steady disk with no hot cloud to beat')
    k = ~jk; U = [o for o, v in zip(JJ, k) if v]; leap('shallow', U, jd[k], mid(np.array([o['rel'] for o in U]), jd[k])[0], '%d jumps on %d days' % (k.sum(), len(set(jd[k]))), 'the turn runs the other way: the beat stood and never sank under 5.5 a second, and at its jump the soft light drops while the hard light stays. The hard light goes on %d of them, %.0f in 100 one vote a day' % ((jx & k).sum(), 100 * share_of(jx[k], jd[k])[0]))
    for nm, k in (('the beat goes silent', tk), ('the beat runs on', ~tk)):
        K, sec, en = whole_turn(T, k); D = d[K]; w = lambda v: mid(v, D)[0]; tot = en.sum((1, 2)); own = (b[K], 16 * re[K], sl[K] * re[K], None)
        for j, p in enumerate(('the tick', 'the flash', 'the silence', 'the wild light')):
            if sec[:, j].any(): row('ENERGY', 'a whole turn where %s: %s' % (nm, p), '2.5 to 60 keV', '', '%.0f s' % w(sec[:, j]), '' if own[j] is None else '%.0f beats%s' % (w(own[j]), ' that never came' if j == 2 else ''), '%.0f of 100 of the time, %.0f of 100 of the energy' % (100 * w(sec[:, j] / sec.sum(1)), 100 * w(en[:, j].sum(1) / tot)), '%s J/m2' % J(w(en[:, j].sum(1))), counted='%d turns on %d days, %.0f s each' % (len(K), len(set(D)), w(sec.sum(1))), note='by band: ' + parts3(en[:, j], D))
    LINK = {'50674': 'Eikenberry 1998, https://arxiv.org/abs/astro-ph/9710374', '50700': 'Mirabel 1998, https://arxiv.org/abs/astro-ph/9711097', '52482': 'Rothstein 2005, https://arxiv.org/abs/astro-ph/0501624'}; quantum = lambda b_: 6.626e-34 * HZ[b_]; EF = 'energy and photons over one e-fold of frequency round that wave (frequency x light)'
    for hard, name, src in ((False, 'the hard light goes', LINK['50674'] + '; ' + LINK['50700']), (True, 'the hard light stays', LINK['52482'])):
        u = [o for o in O if o['band'] == 'infrared' and (o['share'] >= SOFT) == hard]; h = [o['r']['half'] for o in u]; e = np.array([HZ['infrared'] * o['r']['sum'] * 1e-29 for o in u]); ow = np.array([owed(o)[0] for o in u])
        row('MASS', name + ': the shot in the infrared', '' if hard else '13 to 60 keV', '2.2 um', 'half up %.0f s after the jump (%.0f to %.0f), top at %.0f s' % (np.median(h), min(h), max(h), np.median([o['r']['top'] for o in u])), '%.0f beats to half up' % np.median([o['r']['half'] * o['rel'] for o in u if np.isfinite(o['rel'])]), 'shot %.0f mJy (%.0f with less dust)' % (np.median([o['r']['size'] for o in u]), np.median([o['r']['size'] for o in u]) / THIN), '%.1e J/m2 (%.1e to %.1e); with less dust %.1e' % (np.median(e), min(e), max(e), np.median(e) / THIN), '%.1e a m2; with less dust %.1e' % (np.median(e) / quantum('infrared'), np.median(e) / quantum('infrared') / THIN), src + '; grs1915_split_flight_out.txt', '' if hard else 'yes', '%d shots on %d nights' % (len(u), len({o['day'] for o in u})), 'a cloud of hot matter leaves and shines in the infrared once it has thinned enough', EF + '. The papers take off 3.3 mag of dust; less dust = 2.2 mag, which Rothstein 2005 calls the better figure' + '. RACKED: the wait of %.0f s here stands on %d nights' % (np.median(h), len({o['day'] for o in u})) + ('' if hard else '. The hard light missing and the shot stand side by side in time; that one turns into the other is not shown. Shot over the hard light missing till that is back: %.0f of 100 (%.0f to %.0f), with less dust %.0f' % (*[100 * f_(e / KEV / ow) for f_ in (np.median, min, max)], 100 * np.median(e / KEV / ow) / THIN)))
    u = [o for o in O if o['band'] == 'radio15' and o['share'] < SOFT]; W = [l.rstrip('\n').split('\t') for l in open(H + '/grs1915_throws.tsv') if l[:1] != '#']; h = W[0]; W = [dict(zip(h, w)) for w in W[1:]]; W = [w for w in W if w['fluence_Jys']]; F = np.array([float(w['fluence_Jys']) for w in W]); D = np.array([int(float(w['day'])) for w in W]); t_ = [o['r']['half'] for o in u]; e = HZ['radio15'] * np.median(V(F, D)) * 1e-26
    row('MASS', 'the hard light goes: the shot in the radio', '', '2 cm', 'half up %.0f s after the jump (%.0f to %.0f), top at %.0f s' % (np.median(t_), min(t_), max(t_), np.median([o['r']['top'] for o in u])), '%.0f beats to half up' % np.median([o['r']['half'] * o['rel'] for o in u]), '%.0f Jy s' % np.median(V(F, D)), '%.1e J/m2' % e, '%.1e a m2' % (e / quantum('radio15')), 'timing: Klein-Wolt 2002, https://arxiv.org/abs/astro-ph/0112044; light: https://arxiv.org/abs/1005.3304', '', '%d shots on %d nights for the timing, %d throws on %d days for the light' % (len(u), len({o['day'] for o in u}), len(F), len(set(D))), 'the same cloud, larger and thinner: longer waves get out later', EF)
    N_ = [o for o in night() if o['whole'] and o['low'] < 5.5 and o['r']]; y_, g_, z_, n_ = [o['r']['size'] for o in N_], [o['night'] for o in N_], [o['start'] / o['low'] - 1 for o in N_], [o['n'] for o in N_]; a_, b_ = leans(z_, y_, g_), leans(n_, y_, g_)
    row('MASS', 'one night, dip after dip: the shot in the infrared (AH53)', '', '2.2 um', 'dips of %.0f to %.0f s' % (min(n_), max(n_)), 'stretch %.2f to %.2f: start beat over lowest, less 1' % (min(z_), max(z_)), 'shot %.0f to %.0f mJy (%.0f to %.0f with less dust)' % (min(y_), max(y_), min(y_) / THIN, max(y_) / THIN), src=LINK['52482'] + '; grs1915_split_size_out.txt', hat='yes', counted='%d whole dips on 2 nights, 27 and 28 July 2002' % len(N_), plain='near-identical dips leave near-identical amounts to throw', note='how long the dip ran does not set the shot: power %+.2f, one error %.2f. Against the stretch %+.2f, one error %.2f: these dips are too alike to tell one size from one ratio. Dips already under way when the view opened are left beside, since their start and lowest beat are not known' % (*b_, *a_))
    q = later(colors()['infrared_50700'], colors()['radio8_50700']); o = next(o for o in O if o['night'] == 'infrared_50700'); row('MASS', 'one shot, two colors, one night (9 Sep 1997)', '2.2 um', '3.6 cm', '%.0f s later' % q[1], '%.0f beats at that dip\'s %.2f a second' % (q[1] * o['rel'], o['rel']), 'height x%.2f of the infrared one; with less dust x%.1f' % (q[2][1], q[2][1] * THIN), '', 'x%.2f as many, or x%.1f with less dust, each with 1 in %.0f of the energy' % (q[2][1], q[2][1] * THIN, HZ['infrared'] / HZ['radio8']), LINK['50700'], '', '%d points' % q[3], 'a flat spectrum: each octave carries the same number of photons', EF + '; the radio curve follows the infrared one, %.0f of 100 of its swings. 3.3 mag of dust taken off, less dust = 2.2' % (100 * (1 - q[0])))
    rb = np.median([o['rel'] for o in O if o['night'] == 'radio15_50583'])
    for x, y, i, j in (('radio15_50583', 'radio8_50583', '2 cm', '3.6 cm'), ('radio8_50583', 'radio5_50583', '3.6 cm', '6 cm')): q = later(colors()[x], colors()[y]); s_ = q[1] / (CM[y.split('_')[0]] - CM[x.split('_')[0]]); row('MASS', 'the shot slides to longer waves (15 May 1997)', i, j, '%.0f s later' % q[1], '%.0f beats at that day\'s %.2f a second' % (q[1] * rb, rb), 'height x%.2f' % q[2][1], '', 'x%.2f as many' % q[2][1], LINK['50700'] + ' (the delays are theirs; seconds a cm read here)', '', '%d points, one night' % q[3], 'a cone of matter that thins as it goes out gives equal seconds a cm', '%.0f s for each cm of wave: each color comes after about the same count of its own waves, %.1e' % (s_, 2.998e10 * s_))
    S_ = shots(); y, day, x, lw, ow, bd = (np.array([o[c] for o in S_]) for c in ('y', 'day', 'x', 'low', 'ownstart', 'band')); whole = np.array([o['end'] and o['begun'] and o['deep'] for o in S_]); SRC = 'shots: arXiv 1005.3304, astro-ph/0112044, 9710374, 9711097, 0501624; grs1915_split_shot_out.txt, _law_out.txt'
    for name, k0 in (('the hard light goes', whole & np.isin(x, ('dark', 'lit'))), ('the hard light stays', whole & (x == 'hard'))):
        k = k0 & (bd == '15 GHz'); D = day[k]; v = lambda z: V(z[k], D); grew = 1 / lw - 1 / ow; st_ = ow / lw - 1; q1, q2 = v(y / st_), v(y / grew); c = '%d radio shots on %d days' % (k.sum(), len(q1)) if k.sum() > 1 else 'one radio shot'; tb = 'each beat grows from %.3f to %.3f s' % (np.median(v(1 / ow)), np.median(v(1 / lw))); sp = lambda q: 'spread x%.2f from day to day' % np.exp(np.std(np.log(q), ddof=1)) if len(q) > 2 else 'one day'; half = lambda q: ' (half of the days %.0f to %.0f)' % tuple(np.quantile(q, [.25, .75])) if len(q) > 2 else ''; more = ''; ir = k0 & (bd == '2.2 um'); red = lambda z: '. Radio alone, so no dust in it; the infrared nights beside: %.0f on %d days, with less dust %.0f' % (np.median(V(z[ir], day[ir])), len(set(day[ir])), np.median(V(z[ir], day[ir])) / THIN)
        if name.endswith('goes'): h, L_ = law(y[k], lw[k], ow[k], D, np.random.default_rng(17)); more = '. Rank of this ratio against the day\'s start beat: %+.2f. Which ruler: power of the start beat ' + '%+.2f; a world that goes by the stretch reads that low in %.0f of 100, a world that goes by the seconds in %.0f; one day left out moves it between %+.2f and %+.2f. NOT SETTLED which ruler' % (h[0], 100 * np.mean(L_[1.][:, 0] <= h[0]), 100 * np.mean(L_[0.][:, 0] <= h[0]), *(lambda v: (min(v), max(v)))([power(y[k][D != u], grew[k][D != u], ow[k][D != u], D[D != u])[0] for u in sorted(set(D))])); more = '. A line from day to day: a day counts once, and inside a day it is not shown' + more
        row('MASS', name + ': the shot for each unit of stretch (AH53)', '', '15 GHz', tb, 'stretch %.2f: start beat over lowest, less 1' % np.median(v(st_)), '%.0f mJy a unit' % np.median(q1) + half(q1), src=SRC, hat='yes', counted=c, plain='a deeper emptying leaves more matter to throw', note=sp(q1) + red(y / st_) + (more % h[1] if more else ''))
        row('MASS', name + ': the shot for each second a beat grew by (AH53)', '', '15 GHz', tb, 'a beat grows by %.3f s' % np.median(v(grew)), '%.0f mJy a second grown' % np.median(q2) + half(q2), src=SRC, hat='yes', counted=c, plain='the length of a beat goes with the size of the emptied middle, and the shot with what was in it', note=sp(q2) + red(y / grew) + (more % h[2] if more else ''))
    os.makedirs(OUT, exist_ok=True); c = list(R[0]); open(OUT + '/flicker.tsv', 'w').write('\t'.join(c) + '\n' + ''.join('\t'.join(str(r[k]).replace('\t', ' ') for k in c) + '\n' for r in R)); print('split_rows/flicker.tsv: %d rows, %d columns. The corner says what the row measures (light by band, time, energy, what is thrown); it is no placement' % (len(R), len(c)))
    for r in R: print('\n' + ' | '.join('%s: %s' % (k.rstrip(':'), r[k]) for k in c if r[k] and k not in ('system', 'relativity')))
