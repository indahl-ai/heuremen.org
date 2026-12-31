# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

""
import os, sys
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS', 'MKL_NUM_THREADS'): os.environ[_k] = '1'
import numpy as np, contextlib, io, multiprocessing as mp
mode = sys.argv[1]; H = os.path.abspath(sys.argv[2]); W81 = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'delay.py'); lg = np.log10; ten = lambda v: 10. ** np.asarray(v)
sys.argv = ['x', H]; D = {'__file__': W81, '__name__': 'x'}
with contextlib.redirect_stdout(io.StringIO()): exec(compile(open(W81).read(), 'delay.py', 'exec'), D)
J = D['J']; HOLD, lit = J['HOLD'], J['lit']; B = HOLD['GX 339-4 2002/03 near-infrared 1.65 um'][0]; YR = {'2002/03': '2003', '2004/05': '2005', '2006/07': '2007', '2010/11': '2011'}; key = lambda o: 'GX 339-4 %s near-infrared 1.65 um' % o
PRINTED = {'2002/03': (25.32, 24.26, 26.97), '2004/05': (20.20, 18.45, 23.66), '2006/07': None, '2010/11': (17.86, 15.17, 19.30)}
PRV = {'2002/03': 34.64, '2004/05': 23.99, '2006/07': None, '2010/11': 18.50}
def table(col):
    N = []
    for l in open(H + '/raw/ah49/vizier/buxton2012_table3.tsv'):
        c = l.rstrip('\n').split('\t')
        try: v = float(c[col]) * 1e3; N.append((float(c[0]) + 49999.5, v, .03 * v, 0.))
        except (ValueError, IndexError): pass
    return np.array(sorted(N)).T
FILT = {'H': J['N'][:, :4].T, 'J': table(11), 'I': table(7), 'V': table(3)}
def use(f):
    for o in YR: B['LEG']['GX 339-4 ' + o]['radio'] = FILT[f]
def parts(o, seed=5, K=240):
    M, n, band = HOLD[key(o)][:3]; d = M['LEG'][n]; g = np.random.default_rng(seed); v, me = M['rise'](n, band); l_, x0 = M['line'](v, me, g, K); return M, n, band, d, v, me, np.median(l_, 1), x0
def wave(o, kind, w, f=0., shape='step', dark=.08):
    M, n, band, d, v, me, ab, x0 = parts(o); x = d['x'][band]; k = x[1] > 0; t0 = d['down'][0]; lx = lambda u: np.interp(u, x[0][k], lg(x[1][k])); cur = lambda X: ab[0] + ab[1] * (X - x0) + ab[2] * (X - x0) ** 2
    def F(t):
        now = ten(cur(lx(t))); then = ten(cur(lx(np.maximum(t - w, t0))));
        if kind == 'zero': return cur(lx(t))
        u = np.clip((t - t0 - w / 2) / w, 0, 1) if shape == 'slope' else (t >= t0 + w) * 1.
        return lg(np.maximum(now * dark * (1 - u) + then * u if kind == 'late' else now * (dark + (1 - dark) * u) + f * (t > t0 + 1.5 * w) * np.maximum(then - now, 0), 1e-9))
    return F, cur, ab[3]

def reader(o, f, frm=None):
    G = GW; N = FILT[f]; a, z = J['UP'][o]; b, e = J['DN'][o]; r = (N[0] >= a) & (N[0] <= z); q = (N[0] >= (b if frm is None else b + frm)) & (N[0] <= e); t = np.concatenate([N[0][r], N[0][q]]); y = lg(np.concatenate([N[1][r], N[1][q]])); up = np.arange(len(t)) < r.sum()
    G['D0'], G['O0'], G['UP'], G['E0'] = t, np.array([o] * len(t)), up, np.full(len(t), .03 / np.log(10)); X = G['light'](t - G['GRID']['days'][:, None]); i = np.where(np.isfinite(X).all(0))[0]; return X[:, i], i, t, y, up
def fallwait(P): x = GW['GRID']['days']; p = np.exp(P - P.max((1, 2), keepdims=True)).sum(1); return GW['q3'](p, x)
if mode == 'wait':
    s = open(H + '/ah37_gxwait2.py').read(); GW = {'__file__': H + '/ah37_gxwait2.py', '__name__': 'x'}
    with contextlib.redirect_stdout(io.StringIO()): exec(compile(s, 'ah37_gxwait2.py', 'exec'), GW)
    GW['GRID'] = dict(GW['GRID'], days=np.arange(-5, 35.01, 1.))
    print('NEAR-INFRARED WAIT ON THE WAY DOWN, reader of ah37_gxwait2.py, waits -5 to 35 days, one return at a time'); n = 60; use('H')
    for o in YR:
        X, i, t, y, up = reader(o, 'H'); g = np.random.default_rng(7); print('\n%s: %d nights up, %d down (%d dropped, no X-ray on file across the waits)' % (YR[o], up[i].sum(), (~up[i]).sum(), len(t) - len(i))); w0 = (PRINTED[o] or (20,))[0]
        for lab, a in (('zero wait', ('zero', 0)), ('only late, 8 d', ('late', 8)), ('only late, %.0f d' % w0, ('late', w0)), ('held %.0f d, then on the line' % w0, ('held', w0))):
            F, cur, sc = wave(o, *a); base = np.where(up, wave(o, 'zero', 0)[0](t), F(t)); Y = (base + g.normal(0, np.hypot(.03 / np.log(10), sc), (n, len(t))))[:, i]; q = fallwait(GW['two'](X, i, Y)); tr = a[1] if a[0] != 'held' else None
            print('  PLANT %-30s reads %5.1f d (middle; 95%% of plants %.1f to %.1f)%s' % (lab, np.median(q[:, 0]), *np.percentile(q[:, 0], [2.5, 97.5]), '' if tr is None else ' | its range holds the truth %.2f' % ((q[:, 1] <= tr) & (tr <= q[:, 2])).mean()))
        for f in FILT:
            X, i, t, y, up = reader(o, f); q = fallwait(GW['two'](X, i, y[i][None]))[0]; print('  REAL %s: %5.1f d [%.1f, %.1f], %d nights down | printed %s' % (f, *q, (~up[i]).sum(), {'H': PRINTED[o] and '%.1f' % PRINTED[o][0], 'V': PRV[o] and '%.1f' % PRV[o]}.get(f) or 'none'))
if mode == 'count':
    q = D['q']; print("delay.py's TWO WAYS ON THE NEAR-INFRARED. A: X-rays later, gap counted from the flicker's return. B: the start later too. Not a correction: the waits were measured on these same returns.")
    for o in YR:
        print('\n%s' % YR[o])
        for f in FILT:
            use(f)
            for lag in (0,) + (PRINTED[o] if f == 'H' and PRINTED[o] else (PRINTED[o][0],) if PRINTED[o] else (17.9, 25.3)):
                for start in ([0] if not lag else [0, 1]):
                    try: r = D['run'](key(o), lag, start, 0)
                    except Exception as e: print('  %s delay %4.1f %s: no reading, %s %s' % (f, lag, 'AB'[start], type(e).__name__, e)); continue
                    print('  %s delay %4.1f d %-8s | missing while dark %s | given back over held %s | dark %s d | after x%.2f of the line%s' % (f, lag, 'filed' if not lag and f == 'H' else 'no shift' if not lag else 'WAY ' + 'AB'[start], q(r['dark']), q(r['back']), q(r['days']), np.median(r['after']), '' if PRINTED[o] or not lag else ' (wait borrowed from another year)'))

def cell(a):
    o, kind, w, f, shape, m = a; use('H'); M, n, band, d, v, me, ab, x0 = parts(o); F, cur, s = wave(o, kind, w, f, shape); rt, ry, re = M['fall'](n); g = np.random.default_rng([5, list(YR).index(o), ('late', 'held').index(kind), int(10 * w), int(10 * f), shape == 'slope']); X = HOLD[key(o)][5]; k = X[1] > 0; old = d['beat']; d['beat'] = (X[0][k], X[1][k] / 1e-12); O = []
    try:
        for _ in range(m):
            y = F(rt) + g.normal(0, np.hypot(re, s)); u = v.copy(); u[1] = cur(v[0]) + np.array([0 if i == me else np.median((v[1] - cur(v[0]))[v[3] == i]) for i in v[3]]) + g.normal(0, np.hypot(v[2], s)); R = J['rows'](key(o), M['book'](n, band, rt, y, M['line'](u, me, g, 240), 1., g, re)); O.append([np.median(R[i]) for i in (4, 5, 7, 3)])
    finally: d['beat'] = old
    return a, np.array(O)
if mode == 'worlds':
    m = 60; print('ONLY LATE AGAINST HELD, H, %d sets a world, read by the filed ledger with no shift. Columns: missing while dark | given back over held | times the line after | dark days. Middle and 95%% of the plants' % m); jobs = []; REAL = {}; use('H')
    for o in YR:
        r = J['hold'](key(o))[0]; REAL[o] = [np.median(r[i]) for i in (4, 5, 7, 3)]
        for w in sorted({round(REAL[o][3], 1), (PRINTED[o] or (20.,))[0]}): jobs += [(o, 'late', w, 0., s, m) for s in ('step', 'slope')] + [(o, 'held', w, f, s, m) for f in (0., .6, 1.) for s in ('step', 'slope')]
    with mp.get_context('fork').Pool(6) as p: Z = p.map(cell, jobs, chunksize=1)
    for o in YR:
        print('\n%s REAL: missing %.2f | given back %.2f | after x%.2f | dark %.1f d' % (YR[o], *REAL[o]))
        for a, O in Z:
            if a[0] == o: print('  %-5s %4.1f d, %-5s%s ' % (a[1], a[2], a[4], '' if a[1] == 'late' else ', gives back %.1f' % a[3]) + ' | '.join('%.2f (%.2f to %.2f)' % tuple(np.percentile(O[:, c], [50, 2.5, 97.5])) for c in range(4)) + ' || plants giving back as little as the real one: %.2f' % (O[:, 1] <= REAL[o][1]).mean())
    L = [(a[0], (O[:, 1] <= REAL[a[0]][1]).sum(), len(O), np.median(O[:, 1])) for a, O in Z if a[1] == 'late']; H0 = [np.median(O[:, 1]) for a, O in Z if a[1] == 'held' and a[3] == 0]
    print('\nONLY LATE, all years: %d made-up returns, %d gave back as little as the real one of their year; middles of the sets %.2f to %.2f. HELD with nothing given back: middles %.2f to %.2f. REAL: %s' % (sum(r[2] for r in L), sum(r[1] for r in L), min(r[3] for r in L), max(r[3] for r in L), min(H0), max(H0), ', '.join('%s %.2f' % (YR[o], REAL[o][1]) for o in YR)))
    G = [((O[:, 1] <= REAL[a[0]][1]).sum(), len(O), np.median(O[:, 1])) for a, O in Z if a[1] == 'held' and a[3] > 0]; print('HELD with 0.6 or all of it given back: %d made-up returns, %d gave back as little as the real one of their year; middles %.2f to %.2f' % (sum(r[1] for r in G), sum(r[0] for r in G), min(r[2] for r in G), max(r[2] for r in G)))
