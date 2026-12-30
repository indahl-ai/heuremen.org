# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
None
import sys, json, numpy as np
sys.path.insert(0, '~/repo/DISCO/holes'); import above_neighbor as A
SP = json.load(open(A.SPOTS)); WHO = [('kingston', q) for q in (145, 85, 35)] + [('marrakesh', q) for q in (53, 85, 22)]
def paths(c, e):
    G = A.gather(c, [e])[e]; L = A.lit(c); D = {(r, i): p[:, :, d[0].index(e)] for r, d in enumerate(L) for i, m, p, x in d[3]}; s = SP['%s %d' % (c, e)]; T = complex(s[0], s[1]); return T, [d[2][d[0].index(e)] for d in L], [(r, i, m, k, u, abs(D[r, i] - T) < abs(D[r, i] - 1), D[r, i]) for r, i, m, k, u in G]
if __name__ == '__main__':
    for c, e in WHO:
        T, s1, P = paths(c, e); k, u, t, v = [np.concatenate([x[j] for x in P]) for j in (3,)][0], *[np.concatenate([x[j][:, 0] for x in P]) for j in (4, 5, 6)]; st = np.concatenate([(x[4] & x[5]).all(1) for x in P]); a = k == 2; up, at = a & u & t, a & u & ~t
        print('%s q%d | third spot %.2f%+.2fi, %s spreads off 1 | ABOVE %d: first flash UP %d (of them STAYED %d), AT 1 %d, IN 0 %d | plain ONE %d: first flash UP %d, AT 1 %d' % (c, e, T.real, T.imag, ', '.join('%.1f' % (abs(T - 1) / x) for x in s1), a.sum(), up.sum(), (up & st).sum(), at.sum(), (a & ~u).sum(), (k == 1).sum(), ((k == 1) & u & t).sum(), ((k == 1) & u & ~t).sum()))
        if up.any(): print('   first-flash points of the UP shots, middle: %.2f%+.2fi | by run %s | by flash count %s' % (np.median(v[up].real), np.median(v[up].imag), [int(sum((x[3] == 2)[(x[4] & x[5])[:, 0]].sum() for x in P if x[0] == r)) for r in (0, 1)], {N: int(sum((x[3] == 2)[(x[4] & x[5])[:, 0]].sum() for x in P if x[2]['N'] == N)) for N in (4, 8)}))
