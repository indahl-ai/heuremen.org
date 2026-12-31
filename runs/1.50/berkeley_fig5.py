# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import re, sys, pymupdf
d = pymupdf.open(sys.argv[1]); pg = d[3]
bars = sorted((g['rect'].x0, g['rect'].y0, g['rect'].y1) for g in pg.get_drawings()
              if g.get('color') == (1.0, 0.0, 0.0) and g['rect'].y1 < 180 and g['rect'].x1 < 290 and abs(g['rect'].width) < 0.01)
Y0, Y400, X01, X1 = 174.85, 61.10, 103.31, 234.98
ns = lambda y: 400 * (Y0 - y) / (Y0 - Y400)
ph = lambda x: 10 ** (-2 + 2 * (x - X01) / (X1 - X01))
print('Berkeley, arXiv:1109.2858, page 4, figure 5: lifetime in billionths of a second while light is on')
print('photons   lifetime   error')
for x, a, b in bars: print('%7.3f   %6.0f   %6.0f' % (ph(x), ns((a + b) / 2), (ns(a) - ns(b)) / 2))
print('points: %d' % len(bars))
def words(n):
    t = re.sub(r'\s+', ' ', d[n - 1].get_text())
    for a, b in (('ﬁ', 'fi'), ('ﬂ', 'fl'), ('ﬀ', 'ff'), ('- ', '')): t = t.replace(a, b)
    return t
print('page 2: "%s"' % re.search(r'The relaxation \(T1\) and dephasing.{0,60}320 ns', words(2)).group(0))
print('page 4: "%s"' % re.search(r'As cavity occupation increases, T1 decreases', words(4)).group(0))
print('page 4: "%s"' % re.search(r'We speculate that this reduction in T1.{0,140}decay modes', words(4)).group(0))
print('page 1: "%s"' % re.search(r'As .{1,4} is increased from 0\.008 to 0\.1, no reduction in T1 is observed', words(1)).group(0))
