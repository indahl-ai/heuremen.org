# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import re, sys, math, pypdf
def page(f, n):
    t = re.sub(r'\s+', ' ', pypdf.PdfReader(f).pages[n - 1].extract_text())
    for a, b in (('ﬁ', 'fi'), ('ﬂ', 'fl'), ('ﬀ', 'ff')): t = t.replace(a, b)
    return t
def say(name, f, n, pats):
    t = page(f, n); print('%s, page %d:' % (name, n))
    for p in pats: print('   "%s"' % re.search(p, t).group(0))
a, b, c, d, e = sys.argv[1:6]
say('8.3 MAXI J1820+070, arXiv:2309.00200', a, 5, (r'finding a radio lag of ?8\.06.{0,14}days',))
print('   in days, that range is %.2f to %.2f' % (8.06 - 0.56, 8.06 + 0.88))
say('8.3 the same paper', a, 4, (r'We analyze archival observations by the Insight-Hard X-ray Modulation Telescope', r'We use the radio data from Arcminute Mi- ?crokelvin Imager Large Array'))
say('8.3 its way up, arXiv:2605.19473', b, 2, (r'in the rising hard state, no time delay was observed in the radio and X-ray Compton emission',))
say('8.24 Cygnus X-1, arXiv:1812.09907', c, 3, (r'Marginalizing the posterior yields PF=\S+', r'containing 68\.3% probability content', r'The 90% upper limit on the marginalized PF is 8\.6%'))
say('8.24 the same balloon, energies', c, 2, (r'hard X-ray \(19.181 keV\)',))
say('8.24 the second balloon, table 1: share lined up, direction, and the least it could be 99% sure of', d, 6, (r'.19 . 64 0\.033.{0,60}7\.8',))
say('8.24 Cygnus X-1, arXiv:2507.23126', d, 6, (r'PD of \(5\.0.{0,12}\)% at a PA of.{0,12}, similar to the 2 . 8 keV PD of \(4\.01.0\.20\)%',))
r = re.findall(r'(\d\d) (Cu|Rb|Mo|Ag|Ba|Tb|Ta|W|Pt|Au|Pb|U) (\d+\.\d+)', page(e, 9))
print('6.35 brightest X-ray, arXiv:1809.10480, table I on page 9, keV, and the step in square root of electron volts per unit of charge:')
p = None
for z, s, k in r:
    q = (int(z), math.sqrt(float(k) * 1000)); print('   %s %-2s %6s %s' % (z, s, k, '' if p is None else '%.2f' % ((q[1] - p[1]) / (q[0] - p[0])))); p = q
print('   elements in the table:', len(r), ' energy rises every time:', all(float(x[2]) < float(y[2]) for x, y in zip(r, r[1:])))
st = [(math.sqrt(float(y[2]) * 1000) - math.sqrt(float(x[2]) * 1000)) / (int(y[0]) - int(x[0])) for x, y in zip(r, r[1:])]
er = [math.hypot(60 / 2 / math.sqrt(float(x[2]) * 1000), 60 / 2 / math.sqrt(float(y[2]) * 1000)) / (int(y[0]) - int(x[0])) for x, y in zip(r, r[1:])]
for i in range(1, len(st)):
    if st[i] < st[i - 1]: print('   the step slips into %s by %.3f; 0.06 keV on each energy allows %.3f' % (r[i + 1][1], st[i - 1] - st[i], math.hypot(er[i], er[i - 1])))
