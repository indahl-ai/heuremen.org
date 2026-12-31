# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

"""Finding 8.12: is GX 339-4's radio the same at the same X-ray light on the way up and on the way down? Every row of table 1 in arXiv:1211.1600. Defined after the data was seen; the authors had already reported the difference.
Line: straight in the logs, distance measured to the line in both directions, extra scatter added until the misfit is 1 a degree.
Height: each row's radio over a line of fixed slope through all rows. The middle row is given. Three slopes are tried.
Ranges: whole outbursts redrawn 2,000 times, middle 95%, two seeds. Few outbursts, so these ranges are not proven.
Usage: python3 updown.py updown_points.txt      (needs numpy and scipy; under a minute)"""
import sys, numpy as np
from scipy.optimize import minimize_scalar, brentq
R = [l.split() for l in open(sys.argv[1]) if l.strip() and l[0] != '#']
O = np.array([r[1] for r in R]); L = np.array([r[2] for r in R]); N = np.array([[float(v) for v in r[3:7]] for r in R])
X, Y = np.log10(N[:, 0]), np.log10(N[:, 2]); ex, ey = N[:, 1] / N[:, 0] / np.log(10), N[:, 3] / N[:, 2] / np.log(10)
def chi(b, i, s): w = 1 / (ey[i]**2 + b*b*ex[i]**2 + s*s*(1 + b*b)); r = Y[i] - b*X[i]; m = (w*r).sum() / w.sum(); return (w*(r - m)**2).sum()
def one(i, s): return minimize_scalar(lambda b: chi(b, i, s), bounds=(.1, 2), method='bounded').x
def slope(i):
    f = lambda s: chi(one(i, s), i, s) - (len(i) - 2); return one(i, brentq(f, 1e-4, 2) if f(1e-4) > 0 else 0)
al = np.arange(len(R)); up, dn = np.where(L == 'up')[0], np.where(L == 'down')[0]
print(__doc__); print(); print(len(R), 'rows,', len(up), 'on the way up,', len(dn), 'on the way down,', len(R) - len(up) - len(dn), 'in neither')
print('\n1. BY NAME: middle radio on the way down over the way up, same outburst, slope .62 (the authors\' own), and how the X-ray ranges sit')
for o in dict.fromkeys(O):
    a, b = [i for i in up if O[i] == o], [i for i in dn if O[i] == o]
    if a and b:
        h = [10**(np.median(Y[b] - k*X[b]) - np.median(Y[a] - k*X[a])) for k in (.52, .62, .72)]
        print('   %-10s up %2d, down %2d | x%.2f | slope .52 x%.2f, .72 x%.2f | X-ray up %.2f to %.1f, down %.2f to %.1f' % (o, len(a), len(b), h[1], h[0], h[2], 10**X[a].min(), 10**X[a].max(), 10**X[b].min(), 10**X[b].max()))
print('\n2. ALL ROWS: down over up, middle rows')
for k in (.52, .62, .72): print('   slope %.2f: x%.2f' % (k, 10**(np.median(Y[dn] - k*X[dn]) - np.median(Y[up] - k*X[up]))))
print('\n3. OWN SLOPES'); print('   all %.2f | way up %.2f | way down %.2f' % (slope(al), slope(up), slope(dn)))
for sd in (1, 2):
    g = np.random.default_rng(sd); out = []
    for i in (up, dn):
        us = np.unique(O[i]); v = []
        for _ in range(2000):
            j = np.concatenate([i[O[i] == u] for u in g.choice(us, len(us))])
            if np.ptp(X[j]) > .3:
                try: v.append(slope(j))
                except ValueError: pass
        out.append((len(us), len(v), *np.percentile(v, [2.5, 97.5])))
    print('   seed %d: way up %d outbursts, %d redraws kept, %.2f to %.2f | way down %d outbursts, %d kept, %.2f to %.2f' % ((sd,) + out[0] + out[1]))
print('\n4. ONE LINE THAT BENDS, OR TWO LINES? Rows where both legs were seen')
lo, hi = max(X[up].min(), X[dn].min()), min(X[up].max(), X[dn].max()); a, b = up[(X[up] >= lo) & (X[up] <= hi)], dn[(X[dn] >= lo) & (X[dn] <= hi)]
print('   shared X-ray range %.2f to %.1f: %d up, %d down' % (10**lo, 10**hi, len(a), len(b)))
for i in a:
    t = [j for j in b if abs(X[j] - X[i]) < np.log10(1.3)]
    print('   up row %s day %s X-ray %.2f radio %.2f | way-down rows within 1.3 times in X-ray: %s' % (O[i], R[i][0], N[i, 0], N[i, 2], ', '.join('%s %.2f/%.2f' % (O[j], N[j, 0], N[j, 2]) for j in t) or 'none'))
    if t: q = [10**(Y[j] - Y[i] - .62*(X[j] - X[i])) for j in t]; print('        down over up, slope .62: middle x%.2f, from x%.2f to x%.2f' % (np.median(q), min(q), max(q)))
