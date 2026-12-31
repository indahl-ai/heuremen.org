# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import numpy as np
from scipy.special import loggamma
m, T0, Z, a = 510.999, 1162., 84, 1 / 137.036; g = np.sqrt(1 - (a * Z) ** 2)
T = np.linspace(.5, T0 - .01, 40000); W = T / m + 1; W0 = T0 / m + 1; P = np.sqrt(W * W - 1); y = a * Z * W / P; R = 1.2 * 210 ** (1 / 3) / 386.159
F = (2 * P * R) ** (2 * g - 2) * np.exp(np.pi * y + 2 * np.real(loggamma(g + 1j * y)))
def mean(c1, c2): s = P * W * (W - W0) ** 2 * F * (1 + c1 * W + c2 * W * W); return (s * T).sum() / s.sum()
for name, c1, c2 in (('their shape, the pair they give for this plain F, page 6', -.4523, .0560), ('their other pair, made for the finer F', -.4470, .0552), ('no shape factor at all', 0, 0)):
    v = mean(c1, c2); print('%s (C1 %.4f, C2 %.4f): average %.0f keV, unseen %.0f%% of 1,162 keV' % (name, c1, c2, v, 100 * (1 - v / T0)))
    if c1: print('   the two boxes above it: ' + ', '.join('%d keV by %.1f of its own errors (%d)' % (b, (b - v) / e, e) for b, e in ((344, 40), (337, 20))))
for b in (344, 337): print('box average %d keV: unseen %.0f%% with a top energy of 1,050 keV, %.0f%% with 1,162 keV' % (b, 100 * (1 - b / 1050), 100 * (1 - b / T0)))
