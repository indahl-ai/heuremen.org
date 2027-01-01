# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.


import sys
import numpy as np

def both(x, f):
    x, f = np.log(x), np.log(f)
    w, v = np.linalg.eigh(np.cov(x, f))
    return np.polyfit(x, f, 1)[0], v[1, 1] / v[0, 1]

def ranges(x, f, seed):
    g = np.random.default_rng(seed); out = []
    for _ in range(5000):
        i = g.integers(0, len(x), len(x))
        out.append(both(x[i], f[i]))
    return np.percentile(out, [2.5, 97.5], axis=0)

def show(name, x, f, redraw=False):
    a, b = both(x, f)
    print('%-44s %2d pairs  radio on X-rays %.2f, both axes %.2f' % (name, len(x), a, b))
    if redraw:
        for s in (1, 2):
            r = ranges(x, f, s)
            print('    pairs redrawn 5,000 times, seed %d, 95%% range (not proven): %.2f to %.2f, %.2f to %.2f' % (s, r[0, 0], r[1, 0], r[0, 1], r[1, 1]))

wide = [l.split() for l in open(sys.argv[1]) if l[0] != '#']
yr = np.array([int(r[0]) for r in wide]); day = np.array([int(r[1]) for r in wide]); leg = np.array([r[2] for r in wide])
R = np.array([float(r[3]) for r in wide]); X = np.array([float(r[5]) for r in wide])
print('arXiv:1807.06984 table 1, all the X-ray light')
show('every pair', X, R)
show('fading', X[leg == 'down'], R[leg == 'down'])
up = leg == 'up'
show('growing', X[up], R[up], True)
for y in sorted(set(yr[up])):
    show('growing without %d' % y, X[up & (yr != y)], R[up & (yr != y)])
show('growing, 2010 alone', X[up & (yr == 2010)], R[up & (yr == 2010)])

near = {}
for l in open(sys.argv[2]):
    if l[0] == '#': continue
    p = l.split()
    if float(p[3]) > 0 and float(p[5]) > 0: near[int(float(p[0]))] = (float(p[3]), float(p[5]))
same = [i for i in np.where(up)[0] if day[i] in near]
print('the same growing days, band by band (3 to 9 keV from arXiv:1211.1600 table 1)')
show('all the X-ray light', X[same], R[same], True)
n = np.array([near[day[i]][0] for i in same]); f = np.array([near[day[i]][1] for i in same])
show('3 to 9 keV only', n, f, True)
