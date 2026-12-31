# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import re, sys, pymupdf
t = [re.sub(r'\s+', ' ', p.get_text()).replace('- ', '') for p in pymupdf.open(sys.argv[1])]
print('arXiv:2610.23840')
for n, p in ((3, r'standard and 1\.14 µs readout'), (3, r'Standard readout occupies 1\.94 µs'), (4, r'The prediction treats the 0\.80 µs shorter wait.{0,60}'), (4, r'For this shorter wait, the median measured.{0,250}'), (4, r'accumulate phase at 0\.119.{0,170}'),
             (18, r'Across 54 comparisons per error class.{0,190}'), (17, r'The model predicts reductions of 0\.34.{0,170}'), (17, r'The residuals have both signs.{0,100}')):
    m = re.search(p, t[n - 1]); print('page %d: "%s"' % (n, m.group(0) if m else 'NOT FOUND ' + p))
print('our sums: 0.95 / 0.22 = %.1f times; 1.94 - 1.14 = %.2f' % (.95 / .22, 1.94 - 1.14))
