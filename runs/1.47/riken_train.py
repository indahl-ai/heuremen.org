# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import re, sys, numpy as np, pymupdf
from scipy.optimize import curve_fit
d = pymupdf.open(sys.argv[1]); pg = d[7]
Y0, Y100 = 253.72, 187.02
ARMS = {'light off': (84.84, 179.03, 4.73e-3, 2.3e-5), 'light on': (194.05, 288.24, 7.55e-3, 6.0e-5)}
bars = [g['rect'] for g in pg.get_drawings() if g.get('color') and abs(g['color'][0] - .8039) < .001 and g['rect'].width < .01 and 187 < g['rect'].y0 and g['rect'].y1 < 254 and g['rect'].height < 1]
for name, (x0, x600, P, U) in ARMS.items():
    pts = sorted((round(600 * (r.x0 - x0) / (x600 - x0)), 100 * (Y0 - (r.y0 + r.y1) / 2) / (Y0 - Y100)) for r in bars if x0 - 1 < r.x0 < x0 + 104)
    m, y = map(np.array, zip(*pts))
    print('\nRIKEN, arXiv:2608.25484, page 8, figure 7(c), %s: %d points' % (name, len(m)))
    for label, lift in (('with their printed share lifted back up', U), ('with no lifting', 0.)):
        fl = 100 * lift / (lift + P); f = lambda n, A, p: fl + (A - fl) * np.exp(-p * n)
        k = m <= 15; q, _ = curve_fit(f, m[k], y[k], p0=(100, P)); w, _ = curve_fit(f, m, y, p0=(100, P)); miss = y[~k] - f(m[~k], *q)
        print('%s: share per read from the first 15 reads %.5f, from every point %.5f, printed %.5f' % (label, q[1], w[1], P))
        print('   later points %d, read high %d, largest miss %.1f' % (len(miss), (miss > 0).sum(), abs(miss).max()))
        if lift:
            for a, b in zip(m[~k], y[~k]): print('   %3d reads: predicted %4.1f, read %4.1f' % (a, f(a, *q), b))
    print('level at 15 reads: %.0f' % y[m == 15][0])
on, off = .00755, .00473
print('\nprinted: light on loses 0.755 in 100 per read, light off 0.473 in 100 per slot of the same length; the wait is %.0f%% of the loss' % (100 * off / on))
s = lambda n: ((1 - off) ** n, (1 - on) ** n)
print('after 8 reads: %.3f left in the dark, %.3f in the light, so the light took %.3f more' % (s(8) + (s(8)[0] - s(8)[1],)))
print('from 4 to 8 reads: the wait is %.0f%% of the loss' % (100 * (s(4)[0] - s(8)[0]) / (s(4)[1] - s(8)[1])))
def words(n):
    t = re.sub(r'\s+', ' ', d[n - 1].get_text())
    for a, b in (('ﬁ', 'fi'), ('ﬂ', 'fl'), ('- ', '')): t = t.replace(a, b)
    return t
print('page 8: "%s"' % re.search(r'We fit the resulting class populations to a three-?class model with fixed per-?measurement transition probability', words(8)).group(0))
print('page 19: "%s"' % re.search(r'As the power increases, P10 rises and then plateaus', words(19)).group(0))
