# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.


import sys, pymupdf, collections
g = pymupdf.open(sys.argv[1])[5]
W = [(w[4], (w[0]+w[2])/2, (w[1]+w[3])/2) for w in g.get_text('words')]
ax = [(float(t), x, y) for t, x, y in W if t in ('0.5','0.6','0.7','0.8','0.9','1.0','1.1','1.2')]
col = collections.defaultdict(list)
for v, x, y in ax: col[round(x/6)].append((v, y))
top = max((c for c in col.values() if len(c) >= 6 and max(y for _, y in c)-min(y for _, y in c) > 40), key=len)
vs = sorted(top)
(v0, y0), (v1, y1) = vs[0], vs[-1]
print('scale read from', len(vs), 'printed numbers, %.1f to %.1f' % (v0, v1), ' worst misfit %.4f' % max(abs(v0+(y-y0)*(v1-v0)/(y1-y0)-v) for v, y in vs))
D = []
for q in g.get_drawings():
    r = q['rect']
    if q['type'] == 'fs' and len(q['items']) == 10 and r.width < 8 and r.height < 8:
        D.append(((r.x0+r.x1)/2, v0+((r.y0+r.y1)/2-y0)*(v1-v0)/(y1-y0)))
r = sorted(v for _, v in D if v >= v0); off = sorted((x, v) for x, v in D if v < v0)
n = len(r)
print('marks stored in the panel', len(D))
print('inside the printed scale', n, '  middle %.4f   lowest %s   highest %.4f' % ((r[(n-1)//2]+r[n//2])/2, ' '.join('%.3f' % v for v in r[:6]), r[-1]))
for c in (.95, .90, .80): print('inside the scale and below %.2f: %d' % (c, sum(v < c for v in r)))
print('below the edge of the printed scale', len(off), '  all at', sorted(set('%.3f' % v for _, v in off)))
allr = sorted(v for _, v in D); m = len(allr)
print('with all %d in, the middle is %.4f' % (m, (allr[(m-1)//2]+allr[m//2])/2))

mon = {'Jan': 0, 'Apr': 3, 'Jul': 6, 'Oct': 9}
import datetime
wd = [w for w in g.get_text('words')]
yb = max(y for _, y in top)
L = []
for i, w in enumerate(wd[:-1]):
    if w[4] in mon and wd[i+1][4].isdigit() and abs(w[1]-wd[i+1][1]) < 2 and abs(w[1]-yb) < 25:
        L.append(((w[0]+wd[i+1][2])/2, datetime.date(int(wd[i+1][4]), mon[w[4]]+1, 1).toordinal()))
L.sort(); (xa, da), (xb, db) = L[0], L[-1]
day = lambda x: da+(x-xa)*(db-da)/(xb-xa)
print('dates read from', len(L), 'month labels, worst misfit %.1f days' % max(abs(day(x)-d) for x, d in L))
last = max(day(x) for x, _ in off)
print('low points run from', datetime.date.fromordinal(round(min(day(x) for x, _ in off))), 'to', datetime.date.fromordinal(round(last)))
before = sum(day(x) <= last+.01 for x, _ in D)
print('up to the last low point: %d of %d are low.  After it: 0 of %d' % (len(off), before, len(D)-before))
print('The paper is arXiv:2611.34450. Its text says 312 flares and a middle match of 0.984.')
