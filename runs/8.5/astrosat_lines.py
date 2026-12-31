# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import re, sys, pymupdf
d = pymupdf.open(sys.argv[1])
for p, q in ((3, r'AstroSat 31 Oct 2017 \(MJD 58057\)'), (4, r'for the simultaneous observations made on 31 Oct and 1 Nov 2017'), (8, r'No QPO is observed in either the high or low .{1,3}ux regimes'), (8, r'the power is prominent at .2 Hz feature'), (8, r'we found no evidence of a narrow, time-varying QPO')):
    m = re.search(q, re.sub(r'\s+', ' ', re.sub(r'-\s*\n', '', d[p - 1].get_text()))); print('arXiv:2408.02875 page %d: "%s"' % (p, m.group(0) if m else 'NOT FOUND'))
