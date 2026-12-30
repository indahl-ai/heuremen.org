# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
None

import json
import os

import numpy as np

D4 = '~/repo/parallax/darkwave_disco/pack/data/rigetti_20261004/'
EM = [7, 22, 27, 57, 62, 72, 104]
EDGES = [tuple(e) for e in json.load(open(D4 + 'cepheus_edges.json'))['edges']]
QS = sorted({q for e in EDGES for q in e})
IDX = {q: i for i, q in enumerate(QS)}
KS = [1, 2, 3, 4, 6]

def links():
    adj = {q: set() for q in QS}
    for a, b in EDGES:
        adj[a].add(b)
        adj[b].add(a)
    d = {q: 0 for q in EM}
    fr = list(EM)
    while fr:
        nx = []
        for q in fr:
            for n in adj[q]:
                if n not in d:
                    d[n] = d[q] + 1
                    nx.append(n)
        fr = nx
    return d

def load(stage):
    z = np.load(D4 + stage + '.npz')
    raw = {tuple(json.loads(k)): z[k] for k in z.keys()}
    assert all(v.shape[1] == len(QS) for v in raw.values()), 'qubit count differs from the edge list'
    return raw

def hand(raw, kind, a, x):
    p = lambda h: raw[(kind, a, x, h)].mean(0)
    return (1 - 2 * p('X')) - 1j * (1 - 2 * p('Y'))

def turns(raw, a):
    rows = []
    for k in KS:
        rows.append(np.degrees(np.angle(hand(raw, 'look', a, k) / hand(raw, 'delay', 0, 1.5 * k))))
    A = np.array(rows)
    x = np.array(KS, float)
    xc = x - x.mean()
    return (xc[:, None] * (A - A.mean(0))).sum(0) / (xc ** 2).sum()

def boot(v):
    v = v[np.isfinite(v)]
    rng = np.random.default_rng(0)
    S = [np.median(rng.choice(v, len(v))) for _ in range(2000)]
    lo, hi = np.percentile(S, [2.5, 97.5])
    return float(np.median(v)), float(lo), float(hi), len(v)

def main():
    L2 = load('lookTri2')
    L1 = load('lookTri')
    dist = links()
    sp = [IDX[q] for q in QS if q not in EM and 1 <= dist.get(q, 99) <= 3]
    keys2 = {k[1] for k in L2 if k[0] == 'look'}
    keys1 = {k[1] for k in L1 if k[0] == 'look'}
    has_d1 = any(k[0] == 'delay' for k in L1)
    out = ['P0 paired floor, 4 Oct Cepheus look runs (lookTri2 strengths %s, lookTri strengths %s, lookTri delay arm %s); %d spectators at 1-3 links' % (sorted(keys2), sorted(keys1), 'present' if has_d1 else 'absent', len(sp))]
    t = {a: turns(L2, a)[sp] for a in sorted(keys2)}
    m, lo, hi, n = boot(t[0.0])
    out.append('T0 (strength 0 minus equal idle, deg per look): %+.3f [%+.3f, %+.3f], n %d' % (m, lo, hi, n))
    halfs = []
    for a in sorted(keys2):
        if a == 0.0:
            continue
        m, lo, hi, n = boot(t[a] - t[0.0])
        halfs.append((hi - lo) / 2)
        out.append('D%s (strength %s minus strength 0, deg per look): %+.3f [%+.3f, %+.3f], half-width %.3f' % (a, a, m, lo, hi, (hi - lo) / 2))
    if has_d1 and 0.045 in keys1:
        r = turns(L2, 0.045)[sp] - turns(L1, 0.045)[sp]
        m, lo, hi, n = boot(r)
        out.append('REPEAT (0.045, lookTri2 minus lookTri, deg per look): %+.3f [%+.3f, %+.3f], half-width %.3f' % (m, lo, hi, (hi - lo) / 2))
        out.append('  EXCLUDED as a floor: lookTri is run 1, whose clocks never sat through the tone (rigetti_look_triangle.py FIX note): its clocks read about 0.5 us per look against the laid 1.5 us (lookTri_raw.txt), so the gap measures the bug, not repeat noise. No valid copy-gap floor exists on disk; the plan\'s two copies supply it.')
    ph = float(np.median(halfs))
    r1 = ph * np.sqrt(1.5)
    r1_4k2 = r1 * np.sqrt(1500 / 4000) / np.sqrt(2)
    out.append('Paired half-width (median of the above): %.3f deg per look at 1500 shots, one copy' % ph)
    out.append('R1 floor (three terms, x sqrt(3/2)): %.3f deg at 1500 shots one copy; %.3f deg at 4000 shots, two copies pooled (scaling assumes shot noise dominates)' % (r1, r1_4k2))
    out.append('Refuse rule: fire only if the expected effect >= 3 x floor = %.2f deg (option B) / %.2f deg (option A, 1500 shots two copies)' % (3 * r1_4k2, 3 * r1 / np.sqrt(2)))
    print('\n'.join(out))
    open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'P0_FLOOR.txt'), 'w').write('\n'.join(out) + '\n')

if __name__ == '__main__':
    main()
