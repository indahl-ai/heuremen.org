# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import numpy as np
from scipy.stats import spearmanr
T = """
  3.02  -0.06      -    top   3.04   0.04   0.46  0.104  0.047
  3.26  -4.82      - nothing   3.32   0.72   0.50  0.055  0.048
  3.51  -1.63      -    top   3.61   0.45   0.45      -  0.060
  3.75  -3.32      -    top   3.87   1.52   0.61      -  0.120
  4.03   0.30   4.36  drawn      -      -      -  0.088  0.083
  4.31   8.85   4.77  drawn   4.19   1.33   0.56  0.263  0.239
  4.58   6.87   4.57  drawn   4.48   1.41   0.58      -  0.201
  4.87   0.46   4.08  drawn   4.74   0.24   0.50  0.180  0.268
  5.78   6.16   3.58  drawn   5.76   2.48   0.75  0.092  0.259
  6.06   7.74   4.13  drawn   6.03   9.04   2.16  0.687  0.349
  6.35  -2.44      -    top   6.29   2.70   0.94  0.460  0.773
  6.66  14.17   4.20  drawn   6.55   8.09   1.09      -  0.467
  6.92   5.53   5.08  drawn   6.85   0.99   1.04  0.417  0.471
  7.13   4.08   5.28  drawn   7.09   0.91   0.82  0.456  0.436
  7.55   4.70   5.29  drawn   7.46   6.83   1.61      -  0.388
  8.25  -4.82      - nothing      -      -      -  0.203  0.276
  8.88   8.88   4.18  drawn   8.97   0.18   0.67  0.104  0.395
  9.12  -4.82      - nothing      -      -      -  0.336  0.236
  9.34  -2.82      -    top   9.30  -0.53   0.75  0.564  0.452
  9.50  -4.82      - nothing      -      -      -      -      -
  9.89  11.66   6.71  drawn      -      -      -  0.061      -
 10.06  -3.28      -    top  10.01   1.07   0.93  0.047      -
 10.34  -4.82      - nothing      -      -      -  0.396      -
 10.75  -4.82      - nothing      -      -      -      -      -
 11.18  -0.88      -    top  11.13   5.73   1.30  0.560      -
 11.38   5.46   5.19  drawn  11.35   3.17   0.90  0.450      -
 11.56   9.07   4.87  drawn  11.56   6.69   1.20      -      -
 11.74  12.30   5.14  drawn  11.79  10.71   1.41      -  0.557
 11.96   3.13   5.15  drawn  12.04   2.08   0.80  0.169  0.506
 12.21  -4.82      - nothing  12.28   2.30   0.70  0.145  0.386
 12.46   2.23   4.48  drawn  12.52   3.21   0.98      -      -
 12.72  -4.82      - nothing  12.79   1.49   0.67      -      -
 12.95   1.96   6.08  drawn      -      -      -  0.065  0.092
 13.25  -4.82      - nothing      -      -      -  0.047      -
"""
rows = [l.split() for l in T.strip().split('\n')]
num = lambda s: np.nan if s == '-' else float(s)
A = np.array([[num(r[0]), num(r[1]), num(r[4]), num(r[5]), num(r[7]), num(r[8]), r[3] == 'drawn'] for r in rows], float)
def redraw(x, y, seed):
    g = np.random.default_rng(seed); q = []
    for _ in range(4000):
        i = g.integers(len(x), size=len(x)); q.append((np.corrcoef(x[i], y[i])[0, 1], spearmanr(x[i], y[i])[0]))
    return np.nanpercentile(q, [2.5, 97.5], axis=0)
def show(name, x, y):
    for seed in (5, 6):
        q = redraw(x, y, seed)
        print('%-34s %d readings  straight %+.2f (%.2f to %.2f)  by rank %+.2f (%.2f to %.2f)  seed %d' % (name, len(x), np.corrcoef(x, y)[0, 1], *q[:, 0], spearmanr(x, y)[0], *q[:, 1], seed))
print('Ranges are the middle 95 in 100 of 4,000 redraws of the readings.')
K = np.isfinite(A[:, 3]); B = A[K]; x, y = B[:, 3], B[:, 1]
print('%d readings side by side, %d of them heights we estimated' % (len(B), (B[:, 6] == 0).sum()))
show('as paired here', x, y)

z = y.copy(); z[np.argmin(abs(B[:, 2]-3.87))] = .30; z[np.argmin(abs(B[:, 2]-8.97))] = A[np.argmin(abs(A[:, 0]-9.12)), 1]
show('two edge readings moved', x, z)
D = B[:, 6] == 1; show('drawn heights only', x[D], y[D])
i = np.argmax(y); print('highest plain light: day %.2f, height %.2f. First team there: %.2f, number %d from the top' % (B[i, 0], y[i], x[i], (x >= x[i]).sum()))
print('with the radio, by rank, range from the usual formula for a rank match:')
for c, n in ((4, '17.6 GHz'), (5, '5 GHz')):
    k = np.isfinite(A[:, c]); r = spearmanr(A[k, 1], A[k, c])[0]; h = 1.96*(1.06/(k.sum()-3))**.5
    print('  %-6s %d bins  %+.2f (%.2f to %.2f)' % (n, k.sum(), r, np.tanh(np.arctanh(r)-h), np.tanh(np.arctanh(r)+h)))
