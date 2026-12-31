# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import sys, pymupdf, numpy as np
from scipy.stats import mannwhitneyu
drawn = pymupdf.open(sys.argv[1])[5].get_drawings()
red = lambda c: c and c[0] > .8 and c[1] < .3 and c[2] < .3
BOTTOM, TOP = 170.03, 56.82

PANELS = {'B1': (120, 285, 50, (132.8, 0, 201.45, 60), (225.27, 200, 281.4, 600), 250.8),
          'B2': (330, 500, 35, (344.28, 0, 412.11, 60), (437.49, 200, 492.94, 600), 468.3)}
for name, (x0, x1, top, low, high, legend) in PANELS.items():
    bars = [(i[1].x, (i[1].y + i[2].y)/2, abs(i[1].y - i[2].y)/2) for d in drawn if red(d.get('color')) for i in d['items']
            if i[0] == 'l' and abs(i[1].x - i[2].x) < .05 and x0 < i[1].x < x1 and max(i[1].y, i[2].y) < 175 and abs(i[1].y - i[2].y) > .3]
    rows = []
    for x, y, h in sorted(bars):
        if abs(x - legend) < .25 and y < 90: continue
        a, fa, b, fb = low if x <= low[2] + 2 else high
        k = top/(BOTTOM - TOP); rows.append((fa + (x - a)/(b - a)*(fb - fa), (BOTTOM - y)*k, h*k))
    r = np.array(rows); print('\nQubit %s, %d cooldowns\n  field (mG)  lifetime (us)  wander (us)  wander as a share' % (name, len(r)))
    for f, t, w in r: print('  %8.1f %12.1f %13.2f %14.0f%%' % (f, t, w, 100*w/t))
    f = r[:, 0]; groups = (('below 10 mG', r[f < 9.9]), ('10 to 210 mG', r[(f >= 9.9) & (f <= 215)]), ('above 210 mG', r[f > 215]))
    for label, g in groups:
        s = 100*g[:, 2]/g[:, 1]; print('  %-13s %2d cooldowns, mean lifetime %.1f, mean wander %.2f us (%.1f to %.1f), mean share %.0f%% (%.0f to %.0f)' % (label, len(g), g[:, 1].mean(), g[:, 2].mean(), g[:, 2].min(), g[:, 2].max(), s.mean(), s.min(), s.max()))
    lo, mid = groups[0][1], groups[1][1]
    print('  below 10 against 10 to 210, rank test: wander p = %.3f, share p = %.3f' % (mannwhitneyu(lo[:, 2], mid[:, 2]).pvalue, mannwhitneyu(lo[:, 2]/lo[:, 1], mid[:, 2]/mid[:, 1]).pvalue))
