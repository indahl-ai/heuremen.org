# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import re, sys, pymupdf
def show(name, f, n, pats):
    t = re.sub(r'\s+', ' ', pymupdf.open(f)[n - 1].get_text())
    for a, b in (('ﬁ', 'fi'), ('ﬂ', 'fl'), ('ﬀ', 'ff'), ('- ', '')): t = t.replace(a, b)
    print('%s, page %d:' % (name, n))
    for p in pats: print('   "%s"' % re.search(p, t).group(0))
a, b = sys.argv[1:3]
show('arXiv:1810.12641', a, 2, (r'We observed two bright flares.{0,130}on May 27, 2018',))
show('arXiv:2307.11821', b, 3, (r'Our sample of flares with polarimetric coverage has grown from one \([^)]*\) to six, all of which show a single clockwise loop, or part thereof', r'the polarization period of P = 60 . 3 min'))
