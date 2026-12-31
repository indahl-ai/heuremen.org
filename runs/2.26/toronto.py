# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import re, sys, pymupdf
t = [re.sub(r'\s+', ' ', p.get_text()).replace('- ', '') for p in pymupdf.open(sys.argv[1])]
print('arXiv:quant-ph/0310091 (0310091)')
for n, p in ((2, r'light from a 780nm, 30mW, diode laser'), (3, r'Beam C has been displaced.{0,60}'), (3, r'The post-selected state beam pro.{0,170}'), (3, r'This diﬀers from the expected value.{0,130}|This differs from the expected value.{0,130}'),
             (3, r'The weak probabilities are consistent.{0,90}'), (3, r'For larger displacements in rail C.{0,150}')):
    m = re.search(p, t[n - 1]); print('page %d: "%s"' % (n, m.group(0) if m else 'NOT FOUND ' + p))
print('our sum: 0.44 / -0.69 = %.2f' % (0.44 / -0.69))
