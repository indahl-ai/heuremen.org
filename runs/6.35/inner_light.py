# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import re, sys, pymupdf
T = [[re.sub(r'\s+', ' ', re.sub(r'-\s*\n', '-', g.get_text())) for g in pymupdf.open(f)] for f in sys.argv[1:3]]
for k, name, p, q in ((0, 'arXiv:1306.4348', 3, r'Fe24\+ w .{0,60}?6700\.549 \(5\) \(70\)'), (1, 'arXiv:2409.15639', 4, r'aluminum or alu-\s?minum oxide film exists'), (1, 'arXiv:2409.15639', 4, r'chemical shift is determined to be \+0\.35 eV by curve fit')):
    m = re.search(q, T[k][p - 1]); print('%s page %d: "%s"' % (name, p, m.group(0) if m else 'NOT FOUND'))
print('Fe24+ is iron with 2 electrons left. Rounded: 6,700.5 electron volts.')
print('Ordinary iron, NIST experimental column: 6,404.0. Higher by %.1f electron volts with the same nucleus (our subtraction).' % (6700.549 - 6404.0))
