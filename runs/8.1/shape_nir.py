# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

""
import sys, contextlib, io, os
import numpy as np
F = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'delay_nir.py'); sys.argv = ['x', 'none', os.path.abspath(sys.argv[1])]; D = {'__file__': F, '__name__': 'x'}; exec(compile(open(F).read(), 'delay_nir.py', 'exec'), D)
YR, PR, key, J, lg, FILT = (D[k] for k in ('YR', 'PRINTED', 'key', 'J', 'lg', 'FILT')); D['use']('H'); N = 1000
def sc(r): return r.std(axis=-1)
for o in YR:
    M, n, band, d, v, me, ab, x0 = D['parts'](o); a, z = d['down']; R, (_, _, abd, rt, ry, re) = J['hold'](key(o)); back = float(np.median(R[3])); x = d['x'][band]; k = x[1] > 0
    lx = lambda t: np.interp(t, x[0][k], lg(x[1][k])); L = abd[0]; cur = lambda A, X: A[0] + A[1] * (X - x0) + A[2] * (X - x0) ** 2; g = np.random.default_rng(11)
    print('\n%s, light back on day %.1f, line scatter %.3f in the log' % (YR[o], back, ab[3]))
    far = np.abs((ry - cur(ab, lx(rt))) - np.median((ry - cur(ab, lx(rt)))[rt >= a + back])) > .4; far &= (rt >= a + back) & (rt <= x[0][k].max())
    for q_ in np.where(far)[0]: print('  one night far off: day %.1f, %.2f mJy, x%.2f of the same-night line, neighbors %s mJy' % (rt[q_] - a, 10 ** ry[q_], 10 ** (ry - cur(ab, lx(rt)))[q_], ', '.join('%.2f' % 10 ** ry[j] for j in (q_ - 1, q_ + 1) if j < len(ry))))
    for add, cut in [(0, 0), (5, 0)] + ([(0, 1), (5, 1)] if far.any() else []):
        i = (rt >= a + back + add) & (rt <= min(z, x[0][k].max())) & ~(far & bool(cut)); t, y, e = rt[i], ry[i], re[i]
        scan = [(sc(y - cur(ab, lx(t - w))), w) for w in np.arange(0, 35.1, 1)]; b = min(scan); print(('  WITHOUT the far nights,' if cut else '  every night,') + ' from day %.0f: %d nights to day %.0f | same-night scatter %.3f, level x%.2f | best wait with a free level %.0f d, scatter %.3f' % (back + add, i.sum(), t.max() - a, scan[0][0], 10 ** np.mean(y - cur(ab, lx(t))), b[1], b[0]))
        for w in sorted({(PR[o] or (20.,))[0], round(back, 1)}):
            p0, p1 = cur(ab, lx(t)), cur(ab, lx(t - w)); S = lambda q: lg(sc(q - p1) / sc(q - p0)); real = S(y); out = []
            for nm, late in (('same night', 0), ('late and dimmer', 1)):
                for tau in (0, 5, 15):
                    s = max(ab[3], .03); C = s ** 2 * (np.eye(len(t)) if not tau else np.exp(-np.abs(t[:, None] - t) / tau)) + np.diag(e ** 2) + 1e-9 * np.eye(len(t)); E = g.normal(size=(N, len(t))) @ np.linalg.cholesky(C).T; j = g.integers(0, L.shape[1], N); T = np.array([cur(L[:, m], lx(t - w * late)) for m in j]) + E; q = S(T); out.append('%s, memory %d d: %+.2f (%+.2f to %+.2f), as far toward same night %.3f' % (nm, tau, *np.percentile(q, [50, 2.5, 97.5]), (q >= real).mean()))
            print('    wait %.1f d%s: level x%.2f, scatter %.3f | REAL %+.2f\n       ' % (w, '' if PR[o] else ' (none printed)', 10 ** np.mean(y - p1), sc(y - p1), real) + '\n       '.join(out))
