# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

""
import sys, os, numpy as np, multiprocessing as mp
P = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'delay_nir.py'); F_ = os.path.abspath(sys.argv[1]); sys.argv = ['x', 'none', F_]
src = open(P).read(); g_ = globals(); g_['__file__'] = P; exec(compile(src, 'delay_nir.py', 'exec'), g_)

HALF = {'2002/03': ((52719.2, 52731.6), (52744.5, 52748.5), 25.32), '2004/05': ((53463.2, 53466.7), (53482.5, 53483.5), 20.20),
        '2006/07': ((54233.5, 54234.8), (54253.5, 54254.5), 20.0), '2010/11': ((55593.5, 55597.2), (55609.5, 55610.5), 17.86)}
if __name__ == '__main__':
    use('H'); R = {}; W = {}
    for o in YR:
        r = J['hold'](key(o))[0]; R[o] = [np.median(r[i]) for i in (4, 5, 7, 3)]; x, h, t = HALF[o]; W[o] = [('dates', round(h[0] - x[1], 1)), ('dates', round(h[1] - x[0], 1)), ('table', t)]
    with mp.get_context('fork').Pool(6) as p: Z = p.map(cell, [(o, 'late', w, 0., s, 60) for o in YR for _, w in W[o] for s in ('step', 'slope')], chunksize=1)
    T = {'dates': [0, 0, []], 'table': [0, 0, []]}; i = 0
    for o in YR:
        print('\n%s: near-infrared halfway back up %.1f to %.1f days after the X-rays | table %.2f | REAL missing %.2f, given back %.2f' % (YR[o], W[o][0][1], W[o][1][1], W[o][2][1], R[o][0], R[o][1]))
        for kind, w in W[o]:
            for s in ('step', 'slope'):
                a, O = Z[i]; i += 1; assert a[0] == o and a[2] == w and a[4] == s and np.isfinite(O[:, 1]).all()
                c = int((O[:, 1] <= R[o][1]).sum()); T[kind][0] += c; T[kind][1] += len(O); T[kind][2].append(np.median(O[:, 1]))
                print('  only late by %.1f (%s), %-5s: missing %.2f, given back %.2f (lowest %.2f), as little as the real one: %d of %d' % (w, kind, s, np.median(O[:, 0]), np.median(O[:, 1]), O[:, 1].min(), c, len(O)))
    for k in T: print('\n%s waits: %d of %d gave back as little as the real return of their year; middles run %.2f to %.2f' % (k, *T[k][:2], min(T[k][2]), max(T[k][2])))
