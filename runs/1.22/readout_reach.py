# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import re, sys, numpy as np, pymupdf
from scipy.optimize import curve_fit
F = dict(zip(('1311.5530', '2410.16706', '1411.7403', '2412.14853'), sys.argv[1:5]))
D = {k: pymupdf.open(v) for k, v in F.items()}
def show(i, n, pats):
    t = re.sub(r'\s+', ' ', D[i][n - 1].get_text())
    for a, b in (('ﬁ', 'fi'), ('ﬂ', 'fl'), ('ﬀ', 'ff'), ('- ', '')): t = t.replace(a, b)
    print('arXiv:%s, page %d:' % (i, n))
    for p in pats:
        m = re.search(p, t); print('   "%s"' % m.group(0) if m else '   NOT FOUND: ' + p)
show('1311.5530', 2, (r'No effect on D2 is observed',))
show('1311.5530', 3, (r'On D1, whose readout resonator is closest in frequency to that of A, we observe power-?dependent qubit detuning consistent with the AC Stark shift', r'For D1 \(D2\), only 2\.4 ± 0\.6% \(2\.1 ± 1%\) of contrast is lost'))
show('2410.16706', 3, (r'Prior to this experiment, it was believed that.{0,220}auxiliary zones', r'However, our QIRB experiments showed this assumption to be false'))
show('2410.16706', 4, (r'The discrepancy between the observed and predicted .{0,60}for n = 15, .{0,8} is 26× larger than predicted', r'the majority of MCM-induced crosstalk errors are not mitigatable in this way, and remain unexplained'))
print('   figure 2(c), page 3, 15 qubits, error of a readout in 100: seen 26.1, with echoes 16.19, worked out from the calibration figures 1.0')
show('1411.7403', 14, (r'We observed that a neighboring data qubit in a \|1⟩ ?state is essentially randomized, whereas a neighboring data qubit \|0⟩ ?is mostly undisturbed',))
show('2412.14853', 6, (r'the maximum measurement-induced dephasing observed is less than 0\.15 kHz',))

Z = 7200; p = D['1311.5530'][1]; pm = p.get_pixmap(matrix=pymupdf.Matrix(Z / p.rect.width, Z / p.rect.width))
a = np.frombuffer(pm.samples, np.uint8).reshape(pm.height, pm.width, pm.n)[..., :3].astype(float)
k = 7200 / 1900; x0, y0, s = int(1040 * k), int(530 * k + 300), 2652 / 1800
ys = np.arange(75, 592); t = (600 - ys) / 552 * 500
for name, l, r in (('D1, the far one', 645, 1172), ('D2, the near one', 1212, 1745)):
    out = []
    for c in np.linspace(l, r, 28):
        px = a[(y0 + ys * s).astype(int), int(x0 + c * s)]; v = px[:, 2] - px[:, 0]; v = v / np.percentile(abs(v), 90); best = None
        for f in (7e-3, 8e-3, 9e-3):
            g = lambda t, A, f, h, b: A * np.cos(2 * np.pi * f * t + h) + b
            try: q, _ = curve_fit(g, t, v, p0=[1, f, 2, 0])
            except RuntimeError: continue
            e = np.sum((v - g(t, *q)) ** 2)
            if best is None or e < best[0]: best = (e, q)
        A, f, h, b = best[1]; out.append(np.degrees(2 * np.pi * f * 450 + h + (np.pi if A < 0 else 0)) % 360)
    o = np.degrees(np.unwrap(np.radians(out))); o -= o[:8].mean()
    print('figure 2, %s: turn in degrees at 450 ns, weakest pulse to strongest: %s' % (name, ' '.join('%+.0f' % v for v in o)))
c = lambda x, y: np.hypot(*(np.subtract(x, y))) / 67.5
print('figure 1(a), our ruler on the photo, millimeters: read qubit to D1 %.1f, read qubit to D2 %.1f' % (c((227, 248), (480, 233)), c((227, 248), (254, 225))))
print('table S1, page 6, readout pitch in GHz: read qubit 7.364, D1 7.421, D2 7.469')
