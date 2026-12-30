# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

None
import os, sys
import numpy as np
class Tag:
    def __init__(self, qubit, v): self.qubit, self.v = int(qubit), v
def spots(z, M, qubit, width=156):
    None
    c = [np.concatenate([z['c_%d' % i] for i, m in enumerate(M) if m.get('state') == s]) for s in '01']
    if c[0].shape[1] != width: raise SystemExit('calibration table has %d columns, not one for each of %d qubits' % (c[0].shape[1], width))
    return Tag(qubit, [np.median(p[:, qubit].real) + 1j * np.median(p[:, qubit].imag) for p in c])
def reading(z, key, order, qubit):
    None
    v = z[key]
    if v.shape[1] != len(order): raise SystemExit('%s has %d columns for a list of %d qubits' % (key, v.shape[1], len(order)))
    return Tag(qubit, v[:, list(order).index(qubit)])
def place(r, s):
    None
    if r.qubit != s.qubit: raise SystemExit('STOP: points of q%d with the calibration of q%d' % (r.qubit, s.qubit))
    c0, c1 = s.v; return (r.v - c0) * np.conj(c1 - c0) / np.abs(c1 - c0) ** 2
if __name__ == '__main__':
    H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H); import cost_sort as C, cost_q119 as K
    away = lambda p: np.mean(np.minimum(np.abs(p), np.abs(p - 1)) > .6); print('PLANT: every lit qubit with its neighbor in the list\'s calibration'); n = stop = 0
    for r, c in C.JOBS:
        j, z, M = C.load(r, c); E = j['E']; i = next(i for i, m in enumerate(M) if m.get('arm') == 'S' and m.get('mode') == 'M' and m['N'] == 4); own, old, wrong = [], [], []
        c0, _ = C.cloud(z, M, '0', np.array(E)); c1, _ = C.cloud(z, M, '1', np.array(E)); P = (z['m0_%d' % i] - c0) * np.conj(c1 - c0) / np.abs(c1 - c0) ** 2
        for k, e in enumerate(E):
            own.append(place(reading(z, 'm0_%d' % i, E, e), spots(z, M, e))); old.append(np.abs(own[-1] - P[:, k]).max()); bad = spots(z, M, k); wrong.append(away((z['m0_%d' % i][:, k] - bad.v[0]) * np.conj(bad.v[1] - bad.v[0]) / np.abs(bad.v[1] - bad.v[0]) ** 2) if k != e else np.nan)
            try: n += 1; place(reading(z, 'm0_%d' % i, E, e), spots(z, M, E[(k + 1) % 39]))
            except SystemExit: stop += 1
        print('  %-20s %-9s read 4\'s loader against this one, all 39: largest difference %.1e | points off their own spots %.3f, with the wrong column %.3f' % (r, c, max(old), np.mean([away(p) for p in own]), np.nanmean(wrong)))
    print('  stopped %d of %d swapped calibrations' % (stop, n)); sys.exit(stop != n)
