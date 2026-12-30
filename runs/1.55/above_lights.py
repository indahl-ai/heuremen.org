# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
None
import sys, json, numpy as np
sys.path.insert(0, '~/repo/DISCO/holes'); import shut_runs
R = '~/repo/arxiv_one_readout/'; RUNS = ('flipcheck_run', 'flipcheck_run2'); CHIPS = ('marrakesh', 'kingston', 'fez')
def mid(v): return np.median(v.real, 0) + 1j * np.median(v.imag, 0)
def lights(run, chip):
    j, z = json.load(open(R + '%s/flipjob_ibm_%s.json' % (run, chip))), np.load(R + '%s/flipraw_ibm_%s.npz' % (run, chip)); E = j['E']; M = j['meta']; cal = {s: np.concatenate([z['c_%d' % i][:, E] for i, m in enumerate(M) if m.get('state') == s]) for s in '01'}; a, b = mid(cal['0']), mid(cal['1']); sc = lambda v: (v - a) / (b - a)
    s0 = np.median(abs(sc(cal['0'])), 0) / 1.1774; s1 = np.median(abs(sc(cal['1']) - 1), 0) / 1.1774; out = [(i, m, np.stack([sc(z['m%d_%d' % (k, i)]) for k in range(m['N'])], 1), sc(z['efin_%d' % i])) for i, m in enumerate(M) if m.get('arm') == 'S' and m['mode'] == 'M']; return E, s0, s1, out
if __name__ == '__main__':
    for c in CHIPS:
        D = [lights(r, c) for r in RUNS]; E = D[0][0]; assert E == D[1][0]; print('%s: light | up at the last flash, run 1 + run 2 | flip failed | START, LATER failed | 0 between two 1s | last point when the flip failed / worked (middle), 1 spread | after a failed flip' % c); rows = []
        for a, e in enumerate(E):
            P = [np.concatenate([p[:, -1, a] for _, _, p, _ in d[3]]) for d in D]; F = [np.concatenate([x[:, a] for *_, x in d[3]]) for d in D]; st = [np.concatenate([p[:, 0, a].real > .5 for _, _, p, _ in d[3]]) for d in D]; u = [p.real > .5 for p in P]; f = [x.real > .5 for x in F]; n = [int(x.sum()) for x in u]; k = [int((x & y).sum()) for x, y in zip(u, f)]
            pu, fu, su, up, fl = map(np.concatenate, (P, F, st, u, f)); q = np.concatenate([(p[:, t, a].real > .5).astype(int) + 2 * (p[:, t + 2, a].real > .5) + 4 * (p[:, t + 1, a].real > .5) for d in D for _, m, p, _ in d[3] for t in range(m['N'] - 2)]); mi, of = int((q == 3).sum()), int(((q & 3) == 3).sum()); g = lambda m, v: '%.2f%+.2fi' % (np.median(v[m].real), np.median(v[m].imag)) if m.any() else '-'
            rows.append((-(up & fl).sum(), '  q%-4d %5d + %-5d | %5d (%.2f) and %5d (%.2f) | %d of %d, %d of %d | %d of %d | %s / %s, %.2f | %s' % (e, *n, k[0], k[0] / max(n[0], 1), k[1], k[1] / max(n[1], 1), (up & fl & su).sum(), (up & su).sum(), (up & fl & ~su).sum(), (up & ~su).sum(), mi, of, g(up & fl, pu), g(up & ~fl, pu), D[0][2][a], g(up & fl, fu))))
        print('\n'.join(r for _, r in sorted(rows)))
