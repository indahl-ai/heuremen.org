# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import re, sys, pymupdf
from datetime import date, timedelta
T = [re.sub(r'\s+', ' ', re.sub(r'-\s*\n', '', p.get_text())) for p in pymupdf.open(sys.argv[1])]
for q in (r'two possible QPOs are detected exclusively in the ME band', r'the ME PDS reveals a QPO at .1\.82 . 0\.03 Hz', r'with a centroid frequency of 2\.75 . 0\.06 Hz', r'[^.]{0,160}(?:firm detection|2 ?.?σ|2 ?.?𝜎)[^.]{0,200}', r'[^.]{0,250}AstroSat[^.]{0,250}'):
    n = 0
    for i, t in enumerate(T[:12]):
        for m in re.finditer(q, t):
            n += 1; print('arXiv:2510.10017 page %d: "%s"' % (i + 1, m.group(0).strip()))
    if not n: print('NOT FOUND', q)
for m in (58055, 58056): print('MJD %d is %s' % (m, (date(1858, 11, 17) + timedelta(m)).strftime('%d %B %Y')))
