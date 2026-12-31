# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import re, sys, pymupdf
d = pymupdf.open(sys.argv[1]); t = [re.sub(r'\s+', ' ', p.get_text()) for p in d]
print('arXiv:2007.05273, 4 March 2016')
print('table 1, page 15: seconds, beat a second, error (first dip is orbit 02345, second is 02346)')
a = t[14][:t[14].index('Table 1. The')]
for m in re.finditer(r'(\d+-\d+) (\d\.\d+) ± (\d\.\d+)', a): print(' ', *m.groups())
print('table 2, page 16: seconds, steepness of the light (bigger is softer), error up')
for m in re.finditer(r'(\d+-\d+) (\d\.\d{3}.*?)(\d\.\d{3})\+(0\.\d+) −0\.\d+ \d+\.\d+/79', t[15]): print(' ', m.group(1), m.group(3), m.group(4))
print('page 6, the way down: "%s"' % re.search(r'reduced from 5\.39 Hz to 2\.90 Hz in a span of .{0,3}100 seconds', t[5]).group(0))
for n, p in ((5, r'during the declining phase the centroid frequency was found to be around 4\.3 Hz'), (6, r'changes from 2\.602 to 2\.546, indicating .{0,60}'), (7, r'.{120}span of .{0,3}400 seconds.{0,120}')):
    m = re.search(p, t[n - 1]); print('page %d: "%s"' % (n, m.group(0) if m else 'NOT FOUND ' + p))
