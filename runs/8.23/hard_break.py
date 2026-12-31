# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import re, sys, numpy as np, pymupdf
from scipy.stats import spearmanr
p = pymupdf.open(sys.argv[1])[4]; W = p.get_text('words'); mid = lambda a, b: (a + b) / 2
xs = [(float(w[4]), mid(w[0], w[2])) for w in W if 334 < w[0] < 532 and 165 < w[1] < 167]; ys = [(float(w[4]), mid(w[1], w[3])) for w in W if 318 < w[0] < 325 and 50 < w[1] < 163 and w[2] < 329 and re.fullmatch(r'\d+', w[4])]
ax, ay = (np.polyfit([b for a, b in z], [a for a, b in z], 1) for z in (xs, ys)); print('axis labels used: %d across, %d up; worst miss %.3f days and %.3f a second' % (len(xs), len(ys), max(abs(np.polyval(ax, b) - a) for a, b in xs), max(abs(np.polyval(ay, b) - a) for a, b in ys)))
box = pymupdf.Rect(329, 50, 540, 164); T = {}
for d in p.get_drawings():
    if d['type'] == 's' and len(d['items']) == 37 and box.contains(d['rect']):
        q = [d['items'][0][1]] + [i[2] for i in d['items']]; v = np.array([(np.polyval(ax, a.x), np.polyval(ay, a.y)) for a in q]); T['hard' if d['color'][0] > .9 else 'soft'] = v[np.argsort(v[:, 0])]
for k in ('hard', 'soft'): print('%s, all %d points, days after MJD 58190 and breaks a second: %s' % (k, len(T[k]), ' '.join('%.0f:%.1f' % tuple(x) for x in T[k])))
def rows(f, pat): return np.array(sorted((float(m[1]) - 58190, float(m[2])) for m in (re.match(pat, l) for l in open(f)) if m and float(m[2]) > 0 and float(m[1]) < 58303))
O = {'first reader, flicker to 64 a second': rows(sys.argv[2], r'\d{10} (58\d+\.\d+) ([\d.]+)'), 'second reader, flicker to 4 a second': rows(sys.argv[3], r'\d{3} (58\d+\.\d+)\s+([\d.]+)')}
for nm, o in O.items():
    print('\n%s, %d visits. Middle value (how many) by days' % (nm, len(o)))
    for a, b in ((0, 10), (10, 20), (20, 30), (30, 40), (40, 48), (48, 56), (56, 63), (63, 71), (71, 80), (80, 90), (90, 100), (100, 107), (107, 113)):
        k = (o[:, 0] >= a) & (o[:, 0] < b); t = [T[c][(T[c][:, 0] >= a) & (T[c][:, 0] < b), 1] for c in ('hard', 'soft')]
        print('  %3d to %3d  ours %.3f (%d)  hard %s  soft %s' % (a, b, np.median(o[k, 1]), k.sum(), *['%.1f (%d)' % (np.median(x), len(x)) if len(x) else 'none' for x in t]))
    for c in ('hard', 'soft'):
        for w, lo in (('whole first stretch', 0), ('day 48 on', 48)):
            q = T[c][(T[c][:, 0] >= lo) & (T[c][:, 0] < 115)]; n = len(q); q = q[[abs(o[:, 0] - d).min() <= 1.5 for d in q[:, 0]]]; d, y, z = q[:, 0], np.log(q[:, 1]), np.interp(q[:, 0], o[:, 0], np.log(o[:, 1]))
            res = lambda s: s - np.polyval(np.polyfit(d, s, 1), d); r = np.corrcoef(res(y), res(z))[0, 1]; sl = [np.corrcoef(np.roll(res(y), s), res(z))[0, 1] for s in range(1, len(q))]
            print('  %s, %s: %d of %d points | rank link with our beat %.2f, with days %.2f | steady change over days taken out of both, link %.2f; slid along by every other amount, as good or better %d of %d times' % (c, w, len(q), n, spearmanr(y, z)[0], spearmanr(d, y)[0], r, sum(np.array(sl) >= r), len(sl)))
