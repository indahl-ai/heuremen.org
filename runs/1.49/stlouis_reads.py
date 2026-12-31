# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import re, sys, pymupdf
d = pymupdf.open(sys.argv[1])
def show(n, pats):
    t = re.sub(r'\s+', ' ', d[n - 1].get_text())
    for a, b in (('ﬁ', 'fi'), ('ﬂ', 'fl'), ('ﬀ', 'ff'), ('- ', '')): t = t.replace(a, b)
    print('St. Louis, arXiv:1703.08371, page %d:' % n)
    for p in pats: print('   "%s"' % re.search(p, t).group(0))
show(2, (r'applying 100 ns long probe pulses', r'A slight increase in the decay rate as the inter-?measurement time interval Tm is decreased is expected from the non-QND character of the measurement', r'This either enhances .{0,60} or suppresses .{0,60} the decay relative to the case without mea-?surements'))
show(6, (r'we use the measured T1 times for large bath detuning.{0,200}subtract this rate from the measured rates', r'These subtracted decay rates are .{0,110}respectively'))
for reads, add in ((1, .007), (2, .015)): print('%d read(s) a microsecond add %.3f a microsecond: %.2f in 100 per read' % (reads, add, 100 * add / reads))
print('page 2, figure 1c, read by eye by two readers: decay about 0.0695 with no reads, 0.0785 at one read a microsecond, 0.084 at two')
print('by eye that adds about %.3f and %.4f a microsecond: %.1f and %.1f in 100 per read' % (.0785 - .0695, .084 - .0695, 100 * (.0785 - .0695), 100 * (.084 - .0695) / 2))
