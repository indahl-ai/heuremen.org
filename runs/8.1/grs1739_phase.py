# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import sys, os, io, contextlib, numpy as np
from scipy.optimize import linear_sum_assignment as pair
G = {}; ALL = sys.argv[2] if len(sys.argv) > 2 else os.path.join(os.path.dirname(os.path.abspath(__file__)), 'grs1739_all.py'); sys.argv = [ALL, sys.argv[1]]
with contextlib.redirect_stdout(io.StringIO()): exec(compile(open(ALL).read(), ALL, 'exec'), G)
N = [n for n in G['N'] if n[4] == 'Hard' and n[3]]; day = G['day']; K = 4 * np.pi * (7.5 * 3.0857e21) ** 2; DR = G['P'][6].get_drawings()
f = [x['rect'] for x in DR if abs(x['rect'].width - 202.0) < .06 and x['rect'].height > 50][0]; lo, hi, bot, top = map(np.log10, (1.1e33, 2e38, 4e27, 2e31))
Q = [(lo + ((x['rect'].x0 + x['rect'].x1) / 2 - f.x0) / f.width * (hi - lo), top - ((x['rect'].y0 + x['rect'].y1) / 2 - f.y0) / f.height * (top - bot), x.get('fill') is not None) for x in DR if x.get('color') == (0.0, 0.0, 1.0) and abs(x['rect'].width - 2.5) < .06 and abs(x['rect'].height - 2.5) < .06 and f.contains(x['rect'])]
T = [(np.log10(n[3] * K), np.log10(n[1] * 1e-26 * (5.26e9 if n[0] < 57400 else 4.70e9) * K)) for n in N]; C = np.array([[np.hypot(q[0] - t[0], q[1] - t[1]) for q in Q] for t in T]); a, b = pair(C); year = lambda n: '2015' if n[0] < 57400 else '2016'
print('%d squares in figure 5, %d hard nights with X-rays in table 1; worst match off by %.3f of a decade, nearest wrong square never closer than %.3f; the %d squares left over sit at the legend' % (len(Q), len(N), C[a, b].max(), min(np.delete(C[i], j).min() for i, j in zip(a, b)), len(Q) - len(N)))
P = {N[i][0]: 'rise' if Q[j][2] else 'decay' for i, j in zip(a, b)}
for n in N: print('  %s %s: %s, %.2f mJy, X-ray %.2e' % (day(n[0]), year(n), P[n[0]], n[1], n[3]))
print('\nEACH DECAY NIGHT against every rise night within 1.35 times in X-rays, all years, no line drawn')
for n in N:
    if P[n[0]] != 'decay': continue
    R = [(n[1] / u[1], u) for u in N if P[u[0]] == 'rise' and max(u[3] / n[3], n[3] / u[3]) <= 1.35]
    print('  %s %s: ' % (day(n[0]), year(n)) + (', '.join('%.2f of %s %s' % (r, day(u[0]), year(u)) for r, u in R) + '; missing %.2f to %.2f' % (1 - max(r for r, _ in R), 1 - min(r for r, _ in R)) if R else 'no rise night that close'))
X = G['X']; up = G['up']; print('\nMISSING against the climb of 19 July to 8 August 2015, read between its nights, 5 GHz')
for n in N:
    x = np.log10(n[3])
    if P[n[0]] == 'decay' and X[0] <= x <= X[-1]: r = n[1] / 10 ** np.interp(x, X, np.log10([u[1] for u in up])); print('  %s %s: %.2f of the way up, %.2f missing' % (day(n[0]), year(n), r, 1 - round(r, 2)))
print('\nRadio looks with no X-ray reading, so with no place here: 22 September 2015 (7 GHz only, 0.19 mJy)' + ''.join(', %s %s (%.2f mJy)' % (day(n[0]), year(n), n[1]) for n in G['N'] if n[4] == 'Hard' and not n[3]))
