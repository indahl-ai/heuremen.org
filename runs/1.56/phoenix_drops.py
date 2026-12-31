# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import json, sys, numpy as np
s = json.load(open(sys.argv[1])); Q = ['Q76', 'Q85', 'Q87', 'Q96']; g = {'zero': [], 'stay': [], 'drop': []}; bad = {0: [0, 0], 1: [0, 0]}; same = []
for e in s:
    m = e['metadata']; b = np.array([int(x) for x in e['battery_out']])
    if m['role'] == 'assignment': bad[m['prepared']][0] += int((b != m['prepared']).sum()); bad[m['prepared']][1] += len(b); continue
    r = np.array([[int(c) for c in x[::-1]] for x in e['record']])
    if m['prepared']: g['stay'].append(r[b == 1]); g['drop'].append(r[b == 0]); same.append(r[b == 0].sum(1).mean() < r[b == 1].sum(1).mean())
    else: g['zero'].append(r[b == 0])
g = {k: np.concatenate(v) for k, v in g.items()}; T = len(g['stay']) + len(g['drop'])
print('Shots from the paper arXiv:2612.34673, IBM Phoenix, 10 microseconds of waiting')
print('put in 1: %d shots, %d found in 0 at the end' % (T, len(g['drop'])))
print('check circuits, put in 1 and read at once: %d of %d came back 0, so about %d of the %d could be misreads or failed flips' % (*bad[1], round(bad[1][0] / bad[1][1] * T), len(g['drop'])))
R = np.random.default_rng(1); o = []
for _ in range(4000):
    st, d = [v[R.integers(0, len(v), len(v))].mean(0) for v in (g['stay'], g['drop'])]; o.append(st - d)
lo, hi = np.percentile(o, [2.5, 97.5], axis=0)
for j, q in enumerate(Q):
    a, b, c = (g[k][:, j].mean() for k in ('zero', 'stay', 'drop'))
    print('%s read 1 in %.1f of 100 shots when Q86 stayed in 1, %.1f when it dropped, %.1f when it was put in 0; stayed less dropped %.1f (%.1f to %.1f, 95%%, redrawing shots)' % (q, 100 * b, 100 * c, 100 * a, 100 * (b - c), 100 * lo[j], 100 * hi[j]))
print('circuits where the dropped shots moved that way, all four neighbors together: %d of %d' % (sum(same), len(same)))
R = np.random.default_rng(3); P = np.concatenate([g['drop'], g['stay']]).sum(1); n = len(g['drop']); x = P[n:].mean() - P[:n].mean(); m = 0
for _ in range(20000): p = R.permutation(P); m = max(m, abs(p[n:].mean() - p[:n].mean()))
print('all four together, in ones out of 4: %.3f; the largest of 20,000 shuffles of the dropped tag gave %.3f' % (x, m))
