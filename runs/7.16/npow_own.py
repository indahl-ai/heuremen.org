# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.


import numpy as np
print('Sources: arXiv:2406.13806 page 5, arXiv:2603.17951 page 5, arXiv:2408.06255 table 1 on page 6. Defined after the data.')
want = {'argon': 17.6, 'germanium': 56.1, 'cesium iodide': 178.}
Z = {'argon': 18, 'germanium': 32, 'cesium iodide': 54}
N = {'argon': 22, 'germanium': 72.7 - 32, 'cesium iodide': 76}
charge = {k: N[k] - (1 - 4 * .238) * Z[k] for k in N}
Ar, CsI = ('argon', 20.9, 6.8), ('cesium iodide', 172, 25.4)
REFIT = ('germanium', 26.37, 8.8)
OWN = ('germanium', 20.6 / 35.1 * 56.1, 6.7 / 35.1 * 56.1)
SECOND = ('germanium', 56.1, .14 * 56.1)
xs = np.linspace(1.6, 2.4, 8001)
def held(rows):
    c = sum(((want[k] * charge[k] ** (xs - 2) - v) / e) ** 2 for k, v, e in rows)
    ok = xs[c < c.min() + 1]
    return xs[c.argmin()], ok[0], ok[-1]
def free(rows):
    x = np.log([charge[k] for k, _, _ in rows]); y = np.log([v / (want[k] / charge[k] ** 2) for k, v, _ in rows])
    w = np.array([(v / e) ** 2 for _, v, e in rows]); m = (w * x).sum() / w.sum(); s = (w * (x - m) ** 2).sum()
    return (w * (x - m) * y).sum() / s, s ** -.5
print('first germanium run, its own team: %.2f (%.2f) of the expected' % (20.6 / 35.1, 6.7 / 35.1))
print('first germanium run, outside refit: %.2f (%.2f) of the expected' % (26.37 / 56.1, 8.8 / 56.1))
for lab, rows in (('first run, outside refit', [Ar, REFIT, CsI]), ('first run, own count', [Ar, OWN, CsI]), ('second run', [Ar, SECOND, CsI]), ('both runs, outside refit', [Ar, REFIT, SECOND, CsI]), ('both runs, own count', [Ar, OWN, SECOND, CsI])):
    print('%-26s height held at the calculated value: power %.2f (%.2f to %.2f) | height free: %.2f, error %.2f' % ((lab,) + held(rows) + free(rows)))
