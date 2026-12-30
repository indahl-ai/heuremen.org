# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

None
import os, sys
import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); f = H + '/grs1915_flip.py'; sys.argv = ['x', 'none', '']; G = {'__file__': f, '__name__': 'x'}; exec(compile(open(f).read(), f, 'exec'), G)
T = G['data'](); d, x, h, share, mid, step, votes, LINE = T['day'], T['x'], T['h'], G['share'], G['mid'], G['one_step'], G['votes'], G['LINE']
b4, own, af = h[G['MIRROR'][0]], h[G['BEFORE'][0]], np.where(np.isfinite(h['20 to 60 s']), h['20 to 60 s'], h['6 to 20 s']); s = T['seen'] & np.isfinite(b4) & np.isfinite(af); no = T['seen'] & ~s; ids = np.arange(len(d))
ledger = {'read': int(s.sum()), 'apart': int(no.sum())}; print('LEDGER ends Flicker uses: %d on file = %d used + %d kept apart (no light to read 60 to 10 s before the start, or none after); of those kept apart %.0f in 100 past the line turn against their own inside, %.0f in 100 over it' % (T['seen'].sum(), s.sum(), no.sum(), share((T['fall'] < -5)[no & (x < LINE)], d[no & (x < LINE)]), share((T['fall'] < -5)[no & (x >= LINE)], d[no & (x >= LINE)])))
print('BY THE LOWEST BEAT OVER THE DAY\'S RELEASE: ends, days | hard share before > inside > after | after less inside | after less BEFORE (half the days) | in 100: 5 or more under inside, 5 or more under BEFORE')
E = (1.7, .9, .8, .76, .72, .684, .64, .6, .54, .45, .2)
for hi, lo in zip(E, E[1:]): k = s & (x <= hi) & (x > lo); print('   %.2f to %.2f %5d %4d | %4.1f > %4.1f > %4.1f | %+5.1f | %+5.1f (%+.1f to %+.1f) | %3.0f, %3.0f' % (lo, hi, k.sum(), len(np.unique(d[k])), *[mid(v[k], d[k])[0] for v in (b4, own, af)], mid((af - own)[k], d[k])[0], *mid((af - b4)[k], d[k]), share((af - own < -5)[k], d[k]), share((af - b4 < -5)[k], d[k])))
print('SPLIT BY THE LIGHT BEFORE, past the line | over it: in 100 that end 5 or more under BEFORE, ends, days; the middle change')
cell = lambda k, fall: '%3.0f of %4d on %3d days, %+5.1f' % (share((af - b4 < -fall)[k], d[k]), k.sum(), len(np.unique(d[k])), mid((af - b4)[k], d[k])[0])
for mark in (14, 16, 18):
    for nm, w in (('soft before', b4 < mark), ('hard before', b4 >= mark)): print('   soft = under %d, %s: %s | %s' % (mark, nm, cell(s & w & (x < LINE), 5), cell(s & w & (x >= LINE), 5)))
for fall in (3, 8): print('   the fall as %d points, soft = under 16, hard before: %s | %s' % (fall, cell(s & (b4 >= 16) & (x < LINE), fall), cell(s & (b4 >= 16) & (x >= LINE), fall)))
print('WHERE ONE STEP SITS (turns under it, over it, in 100; what it leaves of 2 ln L, and with no step)')
null = lambda y, w: (lambda p: -2 * w.sum() * (p * np.log(p) + (1 - p) * np.log(1 - p)))(np.average(y, weights=w))
for nm, k, y in (('5 or more under INSIDE, every end here', s, af - own < -5), ('5 or more under BEFORE, every end here', s, af - b4 < -5), ('5 or more under INSIDE, hard before', s & (b4 >= 16), af - own < -5), ('5 or more under BEFORE, hard before', s & (b4 >= 16), af - b4 < -5), ('5 or more OVER before on the way in', s, own - b4 > 5)):
    w = votes(d[k]); o = step(x[k], y[k], w); g = np.random.default_rng(3); U = np.unique(d[k]); at = {u: np.flatnonzero(d[k] == u) for u in U}; B = []
    for _ in range(300): p = g.choice(U, len(U)); i = np.concatenate([at[u] for u in p]); B.append(step(x[k][i], y[k][i], w[i])[1])
    print('   %-40s x%.3f, days redrawn [%.3f, %.3f] 95 in 100, not proven (%.0f, %.0f) | %.1f, %.1f' % (nm, o[1], *np.quantile(B, (.025, .975)), 100 * o[2], 100 * o[3], o[0], null(y[k], w)))
