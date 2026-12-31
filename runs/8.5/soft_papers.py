# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import re, sys, pymupdf
T = [[re.sub(r'\s+', ' ', re.sub(r'-\s*\n', '-', g.get_text())) for g in pymupdf.open(f)] for f in sys.argv[1:3]]
for k, name, p, q in ((0, 'arXiv:astro-ph/0103062', 1, r'the 0\.5 . 10 Hz QPO disappears during the dip'), (0, 'arXiv:astro-ph/0103062', 2, r'the RXTE data observed on 1999 June 8 \(ObsID: 40702-01-03-00\)'),
        (1, 'arXiv:astro-ph/9904087', 1, r'In the second mode, the QPO is absent, the changes in the luminosity are dominated by thermal emission'), (1, 'arXiv:astro-ph/9904087', 1, r'In the .{1,3}rst mode, the QPO is present'), (1, 'arXiv:astro-ph/9904087', 12, r'our upper limits \(.0\.6%\) are only a factor of a few smaller'),
        (1, 'arXiv:astro-ph/9904087', 12, r'genuinely absent'), (1, 'arXiv:astro-ph/9904087', 15, r'corresponds? to hard dips such as those in F|cor- ?responds to hard dips such as those in F|hard dips such as those in Fig')):
    m = re.search(q, T[k][p - 1]); print('%s page %d: "%s"' % (name, p, m.group(0) if m else 'NOT FOUND'))
for l in open(sys.argv[3]):
    if l.startswith('40702-01-03-00'):
        c = l.rstrip().split('\t'); print('8 June 1999, our table, a %s quiet stretch of %s s: strongest signal at %s a second, where its light calls for %s' % (c[4], c[3], c[14], c[19]))
