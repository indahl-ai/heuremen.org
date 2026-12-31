# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import re, sys, pymupdf
d = pymupdf.open(sys.argv[1]); t = [re.sub(r'\s+', ' ', p.get_text()).replace('- ', '') for p in d]
print('arXiv:2512.12648'); print('page 2, figure 1(b), rates printed on the plot, in kHz (last digit error after each):', re.findall(r'(\d+\.\d) (\d) kHz', t[1]))
print('page 2, order along the chip: A2 A1 D1 D2; A1 is read, D1 is next to it, D2 is one farther')
for n, p in ((3, r'We observe that the charge-induced phase accumulation extends.{0,60}'), (3, r'For odd-parity readout results, the A1 electron moves.{0,40}')):
    m = re.search(p, t[n - 1]); print('page %d: "%s"' % (n, m.group(0) if m else 'NOT FOUND'))
print('page 16, extended figure 3(d), the whole turn while the qubit is read, in kHz, errors are 2 sigma')
s = t[15].replace('−', '-')
v = re.findall(r'\((-?\d+\.\d) ?± ?(\d\.\d)\) kHz', s[s.index('Even parity'):])
for name, (a, e) in zip(('no electron moves, next to the read qubit', 'no electron moves, one behind it', 'electron moves, next to the read qubit', 'electron moves, one behind it'), v):
    print('  %s: %s, error %s; size %s' % (name, a, e, a.lstrip('-')))
