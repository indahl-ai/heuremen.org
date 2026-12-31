# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import re, sys, pymupdf
def T(f): return [re.sub(r'\s+', ' ', p.get_text()).replace('- ', '') for p in pymupdf.open(f)]
def say(t, name, n, pats):
    print('%s, page %d:' % (name, n))
    for p in pats:
        m = re.search(p, t[n - 1]); print('   "%s"' % (m.group(0) if m else 'NOT FOUND ' + p))
a, b = T(sys.argv[1]), T(sys.argv[2])
A, B = 'Markarian 421, FACT, arXiv:2101.10651', 'Markarian 501, FACT, arXiv:2109.03205'
say(a, A, 6, (r'A strong correlation reaching 0\.8 at zero lag.{0,110}', r'provides a combined lag of.{0,45}', r'Keeping all data points.{0,90}'))
say(a, A, 7, (r'MAXI.{0,90}Lag : .0\.02 . 0\.38d', r'Swift/BAT.{0,60}Lag : 0\.16 . 0\.85d', r'2-10keV.{0,60}Lag : .0\.18 . ?0\.62d', r'Lag : .0\.42 . 0\.39d', r'Out of 23 TeV .{0,60}', r'decreased the number of coincident.{0,80}'))
say(b, B, 5, (r'filtering out the data of low signif.{0,20}|ﬁltering out the data of low signif.{0,20}',))
say(b, B, 6, (r'The best estimate of the TeV/X-ray lag.{0,120}', r'Summing the time-lag distributions.{0,130}', r'Lag : 0\.40 . 0\.94d', r'Lag : 0\.16 . 1\.19d', r'considered only 15 TeV.{0,20}', r'with simultaneous c.{0,330}', r'Thirty-seven TeV .{0,22}'))
print('   so 15 of 37 flares could be checked')
for t, n in ((a, A), (b, B)):
    for i, p in enumerate(t):
        for m in list(re.finditer(r'December 201\d.{0,60}|MJD \d{5}.{0,40}|from \w+ 201\d to.{0,30}', p))[:2]: print('  dates, %s page %d: %s' % (n, i + 1, m.group(0)))
