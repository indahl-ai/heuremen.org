# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import sys, re, numpy as np, pymupdf
d = pymupdf.open(sys.argv[1]); t = re.sub(r'\s+', ' ', d[3].get_text()); print('Berkeley, arXiv:2107.11398, page 4: "%s" and "%s"' % (re.search(r'\(β01 = 0\.49 ?MHz\)', t).group(0), re.search(r'between Q1 and Q2 \(β12 = 1\.05 ?MHz\)', t).group(0)))
t = re.sub(r'\s+', ' ', d[4].get_text()); print('page 5: "%s"' % re.search(r'we observe oscillations with frequency corresponding to the .{4,9} of ZZ coupling', t).group(0))
C, B, ticks = {}, {}, set()
for g in d[4].get_drawings():
    p = []; c = g.get('color'); c = tuple(round(v, 2) for v in c) if c else None
    for it in g['items']:
        if it[0] == 'l':
            p += [it[1], it[2]] if not p or p[-1] != it[1] else [it[2]]
            a, b = it[1], it[2]
            if abs(a.x - b.x) < .02:
                B.setdefault(c, {}).setdefault(round(a.x, 1), []).append(abs(a.y - b.y) / 2)
                if c and max(c) < .3 and 1 < abs(a.y - b.y) < 4 and 405 < a.x < 535: ticks.add(round(a.x, 1))
    if len(p) >= 60 and p[0].x > 400: C[c] = np.array([(q.x, q.y) for q in p])
k = sorted(ticks); step = np.median(np.diff(k)); print('time marks at', k, 'so one microsecond is %.2f points' % step)
def fit(T, y, s, F):
    b = None
    for f in F:
        A = np.c_[np.cos(2 * np.pi * f * T), np.sin(2 * np.pi * f * T), np.ones_like(T)]; q = np.linalg.lstsq(A / s[:, None], y / s, rcond=None)[0]; c = (((y - A @ q) / s) ** 2).sum()
        if b is None or c < b[0]: b = (c, f, A @ q)
    return b
for (c, a), (nm, link) in zip(sorted(C.items(), key=lambda v: v[1][:, 1].mean()), (('Q0', .49), ('Q1', 1.54), ('Q2', 1.05))):
    T = (a[:, 0] - a[0, 0]) / step; y = a[:, 1]; e = np.array([max(B[c].get(round(x, 1), [np.nan])) for x in a[:, 0]]); n = int(np.isfinite(e).sum()); e = np.where(np.isfinite(e), e, np.nanmedian(e))
    _, f, m = fit(T, y, e, np.arange(.2, 2.6, .002)); u = fit(T, y, np.ones_like(e), np.arange(.2, 2.6, .002))[1]; r = y - m; g = np.random.default_rng(1); L = len(y) // 5; fs = []
    for _ in range(600): i = g.integers(0, L, L); fs.append(fit(T[:5 * L], m[:5 * L] + r[:5 * L].reshape(L, 5)[i].ravel(), e[:5 * L], np.arange(max(.2, f - .2), f + .2, .004))[1])
    print('%s flipped: %d points, %d with bars, swing under light %.2f MHz (%.2f to %.2f, 95%%, redrawing blocks of five points), %.2f with every point counted alike; link measured %.2f; share %.2f' % (nm, len(y), n, f, *np.percentile(fs, [2.5, 97.5]), u, link, f / link))
print('1.54 is 0.49 and 1.05 added, because Q1 sits between the other two')
