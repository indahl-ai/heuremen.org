# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
None
import sys, json, numpy as np
B = '~/repo/parallax/darkwave_disco/pack/data/'; sys.path.insert(0, B + 'code_20261004')
import readrigetti_time as RR, rigetti_triangle_c as C
QS, EM, W, S = C.QS, C.EM, [.25, .5, 1, 2, 4, 6], ('zero', 'one', 'two'); FILE = B + 'rigetti_20261004/triF.npz'
def load(f=FILE): return {tuple(json.loads(k)): v for k, v in np.load(f).items()}
def pops(Z):
    out = {}
    for r in (1, 2, 3):
        c = RR.calib({k[:2]: v for k, v in Z.items() if k[0] == 'cal' and k[2] == r}); assert all(q in c for q in EM), 'a held qubit has no readout model'
        for s in S: out[s, r] = np.array([[RR.solve(c[q]['x'], *[1 - Z[s, w, h, r][:, QS.index(q)].mean(0) for h in 'XY']) for q in EM] for w in W])
    return out
if __name__ == '__main__':
    P = pops(load())
    for i, q in enumerate(EM):
        print('q%d' % q)
        for s in S: print('  held %-4s | above 1, waits %s us: %s | in 1: %s' % (s, W, *[' / '.join(' '.join('%.2f' % x for x in P[s, r][:, i, k]) for r in (1, 2, 3)) for k in (1, 0)]))
    print('neighbors by links to the nearest held qubit:', {k: [q for q in C.CL if C.D[q] == k] for k in (1, 2)})
