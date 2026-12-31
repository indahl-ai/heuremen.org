# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import re, sys, pymupdf
d = pymupdf.open(sys.argv[1])
T = {('B1', 'B2'): -444, ('B1', 'A1'): -966, ('B1', 'A2'): 0, ('B2', 'B1'): -444, ('B2', 'A1'): 0, ('B2', 'A2'): -103,
     ('A1', 'B1'): -968, ('A1', 'B2'): 0, ('A1', 'A2'): -101, ('A2', 'B1'): 0, ('A2', 'B2'): -104, ('A2', 'A1'): -96}
WIRED = [{'B1', 'B2'}, {'A1', 'A2'}, {'B1', 'A1'}, {'B2', 'A2'}]
print('Delft, arXiv:2012.03895, page 16, figure S13(c): thousands of beats a second, both ways round')
sizes = []
for a, b in (('B1', 'A1'), ('B1', 'B2'), ('B2', 'A2'), ('A1', 'A2'), ('B1', 'A2'), ('B2', 'A1')):
    k = {a, b} in WIRED; v = [T[a, b], T[b, a]]
    print('%s and %s   %-7s   %5d  %5d' % (a, b, 'wired' if k else 'no wire', v[0], v[1]))
    if k: sizes += [abs(x) for x in v]
print('wired pairs run from %d,000 to %d,000 beats a second' % (min(sizes), max(sizes)))
def words(n):
    t = re.sub(r'\s+', ' ', d[n - 1].get_text())
    for a, b in (('ﬁ', 'fi'), ('ﬂ', 'fl'), ('ﬀ', 'ff'), ('- ', '')): t = t.replace(a, b)
    return t
print('page 12: "%s"' % re.search(r'four transmons with square connectivity', words(12)).group(0))
print('page 13: "%s"' % re.search(r'The non-?tunability of these couplers leads to residual ZZ coupling between the transmons at the bias point', words(13)).group(0))
