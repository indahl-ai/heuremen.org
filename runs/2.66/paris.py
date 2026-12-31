# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import re, sys, pymupdf
d = pymupdf.open(sys.argv[1]); t = [re.sub(r'\s+', ' ', p.get_text()).replace('- ', '') for p in d]
print('arXiv:2209.11654')
for n, p in ((1, r'The capacitor spacing is.{0,18}'), (2, r'we estimate the lifetime of 60C.{0,80}'), (4, r'We observe lifetimes up to.{0,30}'), (4, r'The vertical black line marks.{0,60}')):
    m = re.search(p, t[n - 1]); print('page %d: "%s"' % (n, m.group(0) if m else 'NOT FOUND ' + p))
p = d[3]; G = p.get_drawings(); W = p.get_text('words')
near = lambda c, k: c and len(c) == 3 and all(abs(a - b) < .03 for a, b in zip(c, k))
mid = lambda r: ((r.x0 + r.x1) / 2, (r.y0 + r.y1) / 2)
right = [g for g in G if g['rect'].x0 > 330 and g['rect'].y1 < 230]
for g in right:
    r = g['rect']
    if near(g.get('color'), (0, 0, 0)) and r.height < .1 and 2.4 < r.width < 2.8: print('  long scale mark at', round(r.x0, 1), round(r.y0, 1))
full = sorted(mid(g['rect']) for g in right if near(g.get('fill'), (0, .5, 0)) and abs(g['rect'].width - 3.6) < .1)
print(len(full), 'filled dots', [(round(x, 1), round(y, 1)) for x, y in full])
for n, (x, y) in zip(range(50, 61), full): print('  orbit %d: waits %.3f thousandths of a second' % (n, 10 ** (2 + (157.2 - y) / (157.2 - 101.7)) / 1000))
m = re.search(r'From the 58C level, we transfer.{0,75}', t[1]); print('page 2: "%s"' % (m.group(0) if m else 'NOT FOUND'))
hollow = sorted(mid(g['rect']) for g in right if near(g.get('color'), (0, .5, 0)) and not g.get('fill') and abs(g['rect'].width - 3.7) < .1 and abs(g['rect'].height - 3.7) < .1)
print(len(hollow), 'hollow dots, a simpler fit to the first part of each fall')
for n, (x, y) in zip(range(57, 61), hollow): print('  orbit %d: waits %.3f thousandths of a second' % (n, 10 ** (2 + (157.2 - y) / (157.2 - 101.7)) / 1000))
