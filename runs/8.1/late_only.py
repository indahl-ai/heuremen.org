# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

""
import os, sys, importlib.util
from multiprocessing import get_context
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS', 'MKL_NUM_THREADS'): os.environ[k] = '1'
import numpy as np
ARG = sys.argv[:]; HERE = os.path.dirname(os.path.abspath(__file__)); D = None
WAITS = {'MAXI J1820+070 2018 radio 1.93 cm': ((7.4, 7.4), (7.5, 7.5), (8.06, 8.06), (8.94, 8.94), (7.4, 8.94), (7.4, 9.5), (7.4, 10.), (7.4, 10.5), (7.4, 11.), (7.4, 12.2), (8.06, 8.94), (8.06, 9.5), (8.06, 10.), (8.06, 10.5), (8.06, 11.), (8.06, 12.2), (8.94, 9.5), (8.94, 10.), (8.94, 11.), (8.94, 12.2)),
         'GX 339-4 2010/11 radio 3.33 cm': ((5.91, 5.91), (7.43, 7.43), (8.7, 8.7), (8.94, 8.94), (5.91, 7.43), (5.91, 8.94), (7.43, 8.), (7.43, 8.94), (7.43, 13.3), (8.7, 13.3))}
def load(folder):
    global D; sys.argv = ['delay.py', folder]; s = importlib.util.spec_from_file_location('delay', HERE + '/delay.py'); D = importlib.util.module_from_spec(s); so = sys.stdout; sys.stdout = open(os.devnull, 'w')
    try: s.loader.exec_module(D)
    finally: sys.stdout = so
def world(a):
    key, lag, true, i = a; M, n, band = D.HOLD[key][:3]; d = M['LEG'][n]; g = np.random.default_rng([i, int(100 * true), 81]); t0 = d['down'][0] + true; x = d['x'][band]; k = x[1] > 0; keep = M['rise'], M['fall']
    v, me = keep[0](n, band); l_, x0 = M['line'](v, me, g, 240); ab = np.median(l_, 1); cur = lambda X: ab[0] + ab[1] * (X - x0) + ab[2] * (X - x0) ** 2; s = ab[3]; rt, _, re = keep[1](n)
    y = cur(np.interp(rt - true, x[0][k], np.log10(x[1][k]))) + np.where(rt < t0, np.log10(.03), 0) + g.normal(0, np.hypot(re, s))
    u = v.copy(); u[1] = cur(v[0]) + np.array([0 if j == me else np.median((v[1] - cur(v[0]))[v[3] == j]) for j in v[3]]) + g.normal(0, np.hypot(v[2], s))
    M['rise'] = lambda *b, **c: (u, me); M['fall'] = lambda m, *b: (rt, y, re)
    try: r = D.run(key, lag, 1, 0, 1000 + i)
    finally: M['rise'], M['fall'] = keep
    return tuple(np.percentile(r['dark'], [50, 2.5, 97.5])) + (np.median(r['days']),)
if __name__ == '__main__':
    N = int(ARG[2]) if len(ARG) > 2 else 400; load(ARG[1])
    with get_context('spawn').Pool(6, load, (ARG[1],)) as P:
        for key, lags in WAITS.items():
            print('\n%s, %d made-up returns a row, radio only late, nothing missing' % (key, N))
            for lag, true in lags:
                r = D.run(key, lag, 1, 0); real = np.percentile(r['dark'], [50, 2.5, 97.5]); rd = np.percentile(r['days'], [50, 2.5, 97.5]); W = np.array(P.map(world, [(key, lag, true, i) for i in range(N)], 10)); m, dd = W[:, 0], W[:, 3]
                print('  OUT %5.2f TRUE %5.2f | share missing: real %.2f [%.2f, %.2f], made-up %.2f (95 of 100 within %.2f to %.2f), as high as the real one %d of %d | days dark: real %.2f [%.2f, %.2f], made-up %.2f (%.2f to %.2f), as long as the real one %d of %d | made-up range wholly above none: %d of %d' % (lag, true, *real, *np.percentile(m, [50, 2.5, 97.5]), (m >= real[0]).sum(), N, *rd, *np.percentile(dd, [50, 2.5, 97.5]), (dd >= rd[0]).sum(), N, (W[:, 1] > 0).sum(), N) + (' | the real one to one place: %.1f days dark, %.1f to %.1f' % tuple(rd + 1e-6)))
