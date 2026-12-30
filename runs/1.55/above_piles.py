# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
None
import sys, json, numpy as np
sys.path.insert(0, '~/repo/DISCO/holes'); import shut_runs, above_lights as AL
def piles(p, x, s0):
    out, back = abs(p[:, -1]) > 4 * s0, abs(x); k = np.full(len(x), 3); k[(abs(p) < 3.5 * s0).all(1)] = 0; k[out & (back < 3 * s0)] = 1; k[out & (back > 4 * s0)] = 2; return k
if __name__ == '__main__':
    keep = {}
    for c in AL.CHIPS:
        D = [AL.lights(r, c) for r in AL.RUNS]; E = D[0][0]; print('%s: light | gap in s0, run 1, 2 | ABOVE, ONE, ZERO, REST | ABOVE from the START, LATER | ABOVE spot, after the flip, how far off the 1 spot | ONE spot' % c); rows = []
        for a, e in enumerate(E):
            gap = [1 / d[1][a] for d in D]; K = [(piles(p[:, :, a], x[:, a], d[1][a]), p[:, :, a], x[:, a], d[1][a]) for d in D for _, _, p, x in d[3]]; n = np.sum([np.bincount(k, minlength=4) for k, *_ in K], 0); st = sum(int(((k == 2) & (abs(p[:, 0]) > 4 * s)).sum()) for k, p, x, s in K); L = np.concatenate([p[k == 2, -1] for k, p, x, s in K]); X = np.concatenate([x[k == 2] for k, p, x, s in K]); O = np.concatenate([p[k == 1, -1] for k, p, x, s in K]); f = lambda v: '%.2f%+.2fi' % (np.median(v.real), np.median(v.imag)) if len(v) else '-'
            off = abs(np.median(L.real) + 1j * np.median(L.imag) - 1) / D[0][2][a] if len(L) else 0; ok = min(gap) >= 5; rows.append((-n[2] if ok else 1, '  q%-4d %4.1f %4.1f | %5d %5d %5d %5d | %5d %5d | %s, %s, %.1f | %s%s' % (e, *gap, n[2], n[1], n[0], n[3], st, n[2] - st, f(L), f(X), off, f(O), '' if ok else ' | CAN\'T SORT')))
            if ok: keep['%s %d' % (c, e)] = [int(v) for v in n]
        print('\n'.join(r for _, r in sorted(rows)))
    json.dump(keep, open('~/work/clock/above_counts.json', 'w'))
