# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import re, sys, pymupdf
T = [p.get_text() for p in pymupdf.open(sys.argv[1])]; u = re.sub(r'\s+', ' ', T[12])
for q in (r'returning to the hard state on \(approximately\) 2024 March 15', r'consistent with a re-formation of the compact jet', r'the radio emis- sion plateaued due to long-lasting jet ejecta'): m = re.search(q, u); print('arXiv:2506.07798 page 13: "%s"' % (m.group(0) if m else 'NOT FOUND ' + q))
R = re.findall(r'(2024-0[234]-\d\d) [\d:]+\n(\d{5}\.\d+)\n\d+\nATCA\n(5\.5|9\.0)\n([\d.]+) . ([\d.]+)', T[26])
print('page 27, table 1, every ATCA reading listed there from February 2024 on; mJy, the authors\' own errors:')
for d, m, f, v, e in R: print('  %s, day %s, %s GHz: %.2f, error %s, %.1f days after 15 March' % (d, m, f, float(v), e, float(m) - 60384))
for f in ('5.5', '9.0'): v = {d: float(x) for d, _, g, x, _ in R if g == f}; print('%s GHz: 17 to 21 March, up by %.1f times; 17 to 24 March, up by %.1f times' % (f, v['2024-03-21'] / v['2024-03-17'], v['2024-03-24'] / v['2024-03-17']))
