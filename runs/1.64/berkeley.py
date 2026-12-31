# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import re, sys, pymupdf
d = pymupdf.open(sys.argv[1])
def show(n, pats):
    t = re.sub(r'\s+', ' ', d[n - 1].get_text())
    for a, b in (('ﬁ', 'fi'), ('ﬂ', 'fl'), ('ﬀ', 'ff'), ('- ', '')): t = t.replace(a, b)
    print('arXiv:2403.18768, page %d:' % n)
    for p in pats: print('   "%s"' % re.search(p, t).group(0))
show(14, (r'we observe that the MCM has at least some effect on the spec-?tator qubits', r'if the effect is large, DD does not help'))
show(15, (r'the measurement of Q1 almost completely dephases Q0', r'the measurement of Q1 has a much smaller effect on Q2'))
show(16, (r'the measurement of Q3 has a small effect on Q2, but almost completely dephases Q4 and Q5',))
show(17, (r'the measurement of Q6 seems to mildly dephase Q5, and DD does not appear to help', r'This is surprising, because the qubit and readout frequencies.{0,40}well-?resolved'))
show(13, (r'When the readout resonator frequencies of nearby qubits are not spectrally well-?resolved, the measurement of one qubit can inadvertently result in the measurement of other qubits',))
show(18, (r'Q7 has a much larger effect on Q6, but DD mitigates most of the effect', r'the measurement of Q0 completely dephases Q1 and completely decoheres Q7', r'DD has an adverse effect on Q1 and no effect on Q7'))
print('figure 5(c), page 10, readout pitch in GHz as we read it off the plot: Q0 6.555, Q1 6.56, Q2 6.66, Q3 6.70, Q4 6.71, Q5 6.71, Q6 6.78, Q7 6.84')
print('figure 5(b), page 10, the qubits\' own pitch in GHz as we read it off the plot: Q0 5.46, Q7 5.42, about 40 MHz apart. Page 13: qubits are joined to nearest neighbors in a ring, so Q0 and Q7 are joined.')
e = pymupdf.open(sys.argv[2])
t = re.sub(r'\s+', ' ', e[1].get_text() + ' ' + e[2].get_text())
for a, b in (('ﬁ', 'fi'), ('ﬂ', 'fl'), ('ﬀ', 'ff'), ('- ', '')): t = t.replace(a, b)
print('arXiv:2503.13225, pages 2 and 3:')
for p in (r'photons injected to the Q0 readout mode cause a Stark shift of Q0, displacing its qubit transition downward in frequency and broadening its linewidth', r'causing spectral overlap with Q1', r'the loss of excitation from Q0 to Q1'):
    m = re.search(p, t); print('   "%s"' % m.group(0) if m else '   NOT FOUND: ' + p)
