# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import sys, numpy as np, pymupdf
p = pymupdf.open(sys.argv[1])[2]; L = []; box = []
for g in p.get_drawings():
    a = []; c = g.get('color')
    for it in g['items']:
        if it[0] == 'l': a += [it[1], it[2]] if not a or a[-1] != it[1] else [it[2]]
        if it[0] == 'l' and abs(it[1].x - it[2].x) < .05 and 35 < abs(it[1].y - it[2].y) < 60: box.append((it[1].x, min(it[1].y, it[2].y), max(it[1].y, it[2].y)))
        if it[0] == 're' and 60 < it[1].width < 120 and 35 < it[1].height < 60: box += [(it[1].x0, it[1].y0, it[1].y1), (it[1].x1, it[1].y0, it[1].y1)]
    if 45 <= len(a) <= 60 and c and max(c) - min(c) > .3: L.append((tuple(round(v, 2) for v in c), np.array([(q.x, q.y) for q in a])))
print('IBM, arXiv:2305.10508, page 3, left column is figure 2 d, f, h from the top, right column is figure 3 b')
for c, a in L:
    f = [b for b in box if b[1] - 1 <= a[:, 1].min() and a[:, 1].max() <= b[2] + 1 and b[0] < a[0, 0] and a[0, 0] - b[0] < 30]
    if not f: print('no frame for', c, a[0]); continue
    x0, y1, y0 = max(f); n = (a[:, 0] - a[0, 0]) / (a[-1, 0] - a[0, 0]) * 3.9; r = (y0 - a[:, 1]) / (y0 - y1) * 60
    w, s = r[n < .1], r[n > 3]
    print('%s, %s, %d points: %d under 0.1 photon average %.1f losses a millisecond (%.1f to %.1f); %d over 3 photons average %.1f (%.1f to %.1f); strong over faint %.2f; highest %.1f at %.2f photons, %.0f%% above faint' % ('left column' if a[0, 0] < 306 else 'right column', 'blue' if c[2] > .5 else 'red', len(a), len(w), w.mean(), w.min(), w.max(), len(s), s.mean(), s.min(), s.max(), s.mean() / w.mean(), r.max(), n[r.argmax()], 100 * (r.max() / w.mean() - 1)))
    m = r[(n >= .15) & (n <= .35)]; print('     %d points from 0.15 to 0.35 photon average %.1f, %.0f%% above faint' % (len(m), m.mean(), 100 * (m.mean() / w.mean() - 1)))
