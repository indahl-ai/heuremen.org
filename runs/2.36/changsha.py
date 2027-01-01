# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import collections
import sys
import numpy as np
import pymupdf
pymupdf.TOOLS.mupdf_display_errors(False)
page = pymupdf.open(sys.argv[1])[4]

X = np.polyfit([127.2, 183.0, 238.8, 294.6], [0, 1, 2, 3], 1)
Y = np.polyfit([219.4, 187.7, 156.0, 124.3, 92.6, 60.9], [0, .2, .4, .6, .8, 1], 1)
marks = {}
legend = []
words = [w for w in page.get_text('words') if w[4].startswith('Q') and w[1] < 92 and 190 < w[0] < 345]
for g in page.get_drawings():
    r = g['rect']
    if not g.get('fill') or r.x1 > 345 or r.y1 > 219 or r.width < 2:
        continue
    x, y = (r.x0 + r.x1) / 2, (r.y0 + r.y1) / 2
    color = tuple(round(c, 2) for c in g['fill'])
    if y < 92 and x > 190:
        if r.width < 8:
            legend.append((x, y, color))
        continue
    if not (5.5 < r.width < 6.6 and 5.5 < r.height < 6.6):
        continue
    kind = {3: 'cooldown 3', 10: 'cooldown 2'}.get(len(g['items']), 'cooldown 4')
    marks[(round(x, 1), round(y, 1), kind)] = color

name = {}
for x, y, c in legend:
    right = [w for w in words if w[0] > x and abs((w[1] + w[3]) / 2 - y) < 3]
    name[c] = min(right, key=lambda w: w[0] - x)[4]
assert len(name) == len(set(name.values())) == 24
M = sorted((10 ** np.polyval(X, x), np.polyval(Y, y), k, name[c]) for (x, y, k), c in marks.items())
print('arXiv:2602.07522, figure 4a, page 5. marks told apart:', len(M))
print('The warm-up line on the plot sits at %.2f' % np.polyval(Y, 169.1))
print('apart, hours | marks | lowest | middle | highest | at or under the warm-up line')
for lo, hi in ((0, 2), (10, 24), (24, 120), (120, 500), (500, 1e5)):
    v = np.array([s for h, s, _, _ in M if lo <= h < hi])
    hh = [h for h, s, _, _ in M if lo <= h < hi]
    print('%.1f to %.1f | %d | %.2f | %.2f | %.2f | %d' % (min(hh), max(hh), len(v), v.min(), np.median(v), v.max(), (v <= np.polyval(Y, 169.1)).sum()))
print('\nQubit by qubit, same cooldown, named by matching each mark\'s color to the legend. Hours apart:score')
D = collections.defaultdict(list)
for h, s, k, q in M:
    D[(q, k)].append((h, s))
for (q, k), v in sorted(D.items(), key=lambda a: (-len(a[1]), a[0])):
    if len(v) < 2:
        continue
    if len(v) < 14:
        print(q, k, ' '.join('%.1f:%.2f' % a for a in v))
    else:
        for lo, hi in ((0, 2), (10, 24), (24, 120), (120, 500), (500, 1e5)):
            g = [s for h, s in v if lo <= h < hi]
            if g:
                print(q, k, '%g to %g hours | %d marks | middle %.2f' % (lo, hi, len(g), np.median(g)))
print('\nhours apart\tscore\tcooldown\tqubit')
for h, s, k, q in M:
    print('%.1f\t%.2f\t%s\t%s' % (h, s, k, q))
