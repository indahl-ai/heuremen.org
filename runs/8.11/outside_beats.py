# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import re, sys, pymupdf
def page(f, n):
    t = re.sub(r'\s+', ' ', pymupdf.open(f)[n - 1].get_text())
    for a, b in (('ﬁ', 'fi'), ('ﬂ', 'fl'), ('ﬀ', 'ff'), ('- ', '')): t = t.replace(a, b)
    return t
def say(name, f, n, pats):
    t = page(f, n); print('%s, page %d:' % (name, n))
    for p in pats: print('   "%s"' % re.search(p, t).group(0))
a, b, c, d, e = sys.argv[1:6]
t = page(a, 11); i = t.index('2000 April 8'); j = t.index('Figure 7', i)
print('XTE J1118+480 in 2000, arXiv:astro-ph/0306626, table 4 on page 11. Beat in cycles per second:')
day = None
for m in re.finditer(r'2000 (April|May) (\d+)|(UV|X-ray|Optical) (0\.\d+)', t[i:j]):
    if m.group(1): day = '%s %s' % (m.group(2), m.group(1))
    else: print('   %-9s %-8s %s' % (day, m.group(3), m.group(4)))
say('The same paper', a, 8, (r'We have two epochs of observations after this \(June 24.25, July 8\), but find no detectable QPO in these visits',))
say('GX 339-4, arXiv:1510.08907', b, 4, (r'the IR and optical QPO are at half the X-ray QPO frequency', r'Similar behaviour has also been reported before in optical and X-ray bands during a rising hard state along an outburst \(Motch et al\. 1983\)', r'QPOs detected in an ?other BHB XTE J1118\+480 simultaneously in optical, UV and X-ray bands were at the same frequency'))
say('MAXI J1535-571, arXiv:2102.06710', c, 1, (r'at 2\.07.0\.09 Hz simultaneously with an X-ray QPO at approximately the same frequency',))
say('MAXI J1820+070, arXiv:2111.13642', d, 2, (r'track the X-ray QPO frequencies from Stiele & Kong \(2020\) almost perfectly',))
say('MAXI J1836-194 in 2011, arXiv:1304.3510', e, 3, (r'while the X-rays brightened, softened, then hard.{0,60}|While the X-rays brightened, softened, then hard.{0,60}', r'The amplitude of the flux drop/rise over the period of X-ray softening was a factor of > 10 in the mid-IR filters, .10 in K-band, .2\.5 in the optical.{0,20}and < 2 in B and the UV bands'))
say('The same paper', e, 1, (r'neither of which are instantaneous but occur on timescales of weeks',))
