# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
"""How the chance of a neutrino hitting a whole nucleus grows with its neutrons. Defined after the data.
Rows: argon, first germanium run, cesium iodide from arXiv:2408.06255, table 1, page 6 (units of 1e-40 square cm).
Second germanium run: arXiv:2603.17951, page 5, 1.00 (0.14) of the expected.
Errors are made even-sided. Ranges are one times the error. Usage: python3 npow.py   (needs numpy)"""
import numpy as np
print(__doc__)
want = {'argon': 17.6, 'germanium': 56.1, 'cesium iodide': 178.}
Z = {'argon': 18, 'germanium': 32, 'cesium iodide': 54}
N = {'argon': 22, 'germanium': 72.7 - 32, 'cesium iodide': 76}
charge = {k: N[k] - (1 - 4 * .238) * Z[k] for k in N}
Ar, CsI = ('argon', 20.9, 6.8), ('cesium iodide', 172, 25.4)
Ge1, Ge2 = ('germanium', 26.37, 8.8), ('germanium', 56.1, .14 * 56.1)
for lab, (k, v, e) in (('argon', Ar), ('germanium, first run', Ge1), ('germanium, second run', Ge2), ('cesium iodide', CsI)):
    print('%-22s measured over expected %.2f (%.2f)' % (lab, v / want[k], e / want[k]))
xs = np.linspace(1.6, 2.4, 8001)
def held(rows):
    c = sum(((want[k] * charge[k] ** (xs - 2) - v) / e) ** 2 for k, v, e in rows)
    ok = xs[c < c.min() + 1]
    return xs[c.argmin()], ok[0], ok[-1]
def free(rows):
    x = np.log([charge[k] for k, _, _ in rows]); y = np.log([v / (want[k] / charge[k] ** 2) for k, v, _ in rows])
    w = np.array([(v / e) ** 2 for _, v, e in rows]); m = (w * x).sum() / w.sum(); s = (w * (x - m) ** 2).sum()
    return (w * (x - m) * y).sum() / s, s ** -.5
for lab, rows in (('first germanium run', [Ar, Ge1, CsI]), ('second germanium run', [Ar, Ge2, CsI]), ('both germanium runs', [Ar, Ge1, Ge2, CsI]), ('no germanium', [Ar, CsI])):
    print('%-22s height held at the calculated value: power %.2f (%.2f to %.2f) | height free: %.2f, error %.2f' % ((lab,) + held(rows) + free(rows)))
print('For the first row the authors of 2408.06255 print 1.95.')
print('Not used in the sum: a reactor team in Switzerland, arXiv:2610.37318, page 3, 0.92 (0.14) of the expected.')
