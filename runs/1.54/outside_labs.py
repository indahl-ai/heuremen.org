# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import re, sys, pymupdf
def show(name, f, n, pats):
    t = re.sub(r'\s+', ' ', pymupdf.open(f)[n - 1].get_text())
    for a, b in (('ﬁ', 'fi'), ('ﬂ', 'fl'), ('ﬀ', 'ff'), ('- ', '')): t = t.replace(a, b)
    print('%s, page %d:' % (name, n))
    for p in pats: print('   "%s"' % re.search(p, t).group(0))
a, b = sys.argv[1:3]
show('ETH Zurich, arXiv:2309.07060', a, 4, (r'we find that the application of the LRU to the auxiliary.{0,20}qubit also reduces leakage accumulation on data qubits', r'We attribute this effect to a decrease in leakage transport', r'The differences in leakage between the two data qubits are currently not understood', r'the lifetime is on the order of 6 cycles when no LRU is used', r'approximately 24\.6 cycles'))
show('Google, arXiv:2211.04728', b, 3, (r'shows the relative phase for 20 pairs of qubits', r'when a leakage state is prepared on the higher-? ?energy qubit, we see a phase shift near . ?≈ ?0\.65π'))
print('0.65 of 180 degrees = %.0f degrees' % (0.65 * 180))
