# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
None
import sys, numpy as np
sys.path.insert(0, '~/repo/DISCO/holes'); import first_lights as F
def runs(u, t):
    s = u & t; k = np.cumprod(s[:, ::-1], 1).sum(1); N = u.shape[1]; clean = np.array([not u[i, :N - k[i]].any() for i in range(len(k))]); return k, clean
if __name__ == '__main__':
    for c, e in F.WHO:
        T, s1, P = F.paths(c, e); print('%s q%d' % (c, e))
        for N in (4, 8):
            C, A = np.zeros(N + 1, int), np.zeros(N + 1, int)
            for r, i, m, p, u, t, v in P:
                if m['N'] == N: k, cl = runs(u, t); a = p == 2; A += np.bincount(k[a], minlength=N + 1); C += np.bincount(k[a & cl], minlength=N + 1)
            print('  %d flashes | flashes up at the end, 0 to %d: all %s | clean climbs %s' % (N, N, A.tolist(), C.tolist()))
