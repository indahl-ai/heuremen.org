"""Finding 1.1: median turn per pulse on qubits that were not read, leaving out the qubits we set aside.
Recomputed on 27 December 2026 from the raw files posted under experiments/. Standard numpy only.
Run from this folder inside a copy of the heuremen.org repository, or pass the experiments folder as the first argument."""
import json, os, sys
import numpy as np
EXP = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'experiments')
# The 13 neighbors we held back for other tests (listed on the Findings page). They are counted in our papers.
HELD = {'fez': [84, 86, 144], 'kingston': [84, 86, 144], 'marrakesh': [13, 15, 84, 86, 113, 115, 144], 'pittsburgh': [84, 86, 144]}
wrap = lambda x: (x + np.pi) % (2 * np.pi) - np.pi
def bits(a, k):
    nby = a.shape[1]; return ((a[:, nby - 1 - k // 8] >> (k % 8)) & 1).astype(int)

# fez, kingston, marrakesh: the 21 October control run, as in its analyze.py (reading R1, arm S, 8 pulses)
D = os.path.join(EXP, '2026-10-21-control-run')
for c in ('fez', 'kingston', 'marrakesh'):
    rec = json.load(open(os.path.join(D, 'job_ibm_%s.json' % c))); z = np.load(os.path.join(D, 'raw_ibm_%s.npz' % c))
    meta, S = rec['meta'], rec['S']
    idx = lambda **kw: [i for i, m in enumerate(meta) if all(m.get(k) == v for k, v in kw.items())]
    def ev(mode, N, st):
        a = np.concatenate([z['fin_%d' % i] for i in idx(arm='S', mode=mode, N=N, setting=st)])
        return np.array([(1 - 2 * bits(a, k)).mean() for k in range(len(S))])
    ph = lambda mode, N: np.arctan2(ev(mode, N, 'YY'), ev(mode, N, 'XX'))
    kick = np.degrees(wrap(ph('M', 8) - ph('D', 8))) / 8
    keep = np.array([q not in HELD[c] for q in S])
    print('%-11s all %d: %.3f deg a pulse | without the held qubits, %d: %.3f' % (c, len(kick), abs(np.median(kick)), keep.sum(), abs(np.median(kick[keep]))))

# pittsburgh: the earlier 21 October readout-vs-idle run, as in its kick_analysis.py (measured qubits in 0)
D = os.path.join(EXP, '2026-10-21-readout-vs-idle')
rec = json.load(open(os.path.join(D, 'job_ibm_pittsburgh.json'))); z = np.load(os.path.join(D, 'raw_ibm_pittsburgh.npz'))
S, meta = rec['S'], rec['meta']
p1 = lambda a: np.array([bits(a, k).mean() for k in range(len(S))])
P = {(m['mode'], m['N'], m['quad']): p1(z['fin_%d' % i]) for i, m in enumerate(meta)}
NS = sorted({m['N'] for m in meta}); s = {}
for mode in ('D', 'M0'):
    ph = np.array([np.arctan2(2 * P[(mode, N, 'Y')] - 1, 2 * P[(mode, N, 'X')] - 1) for N in NS])
    s[mode] = np.degrees(np.array([np.polyfit(np.array(NS, float), np.unwrap(ph[:, k]), 1)[0] for k in range(len(S))]))
d = s['M0'] - s['D']; keep = ~np.isin(S, HELD['pittsburgh'])
print('%-11s all %d: %.3f deg a pulse | without the held qubits, %d: %.3f' % ('pittsburgh', len(d), abs(np.median(d)), keep.sum(), abs(np.median(d[keep]))))
