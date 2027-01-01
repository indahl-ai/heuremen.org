# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import sys, itertools, statistics as s
rows = [l.rstrip('\n').split('\t') for l in open(sys.argv[1]) if l.strip() and not l.startswith('#')]
print('rows read:', len(rows))
print('Oxford: arXiv:2505.22276, figure 3, page 5. RIKEN: arXiv:2506.21061, figure S5, page S11.')
sets = {}
for lab, kind, q, wires, v in rows: sets.setdefault((lab, kind), []).append((q, int(wires), float(v)))
for (lab, kind), R in sets.items():
    assert len(R) == 16
    v = [r[2] for r in R]; c = [i for i, r in enumerate(R) if r[1] == 2]; assert len(c) == 4
    def rat(k, v=v): return s.median([v[i] for i in k]) / s.median([v[i] for i in range(len(v)) if i not in k])
    o = rat(c); n = [rat(k) for k in itertools.combinations(range(16), 4)]
    print('\n%s, %s (microseconds)' % (lab, kind))
    for w, name in ((2, 'corners'), (3, 'sides'), (4, 'middle')): print('  %-8s' % name, '  '.join('%s %g' % (r[0], r[2]) for r in sorted(R, key=lambda r: -r[2]) if r[1] == w))
    print('  corners over the rest: %.2f; %d of %d ways to pick four qubits give as much or more' % (o, sum(x >= o - 1e-12 for x in n), len(n)))
    for j in c:
        v2 = [x for i, x in enumerate(v) if i != j]; c2 = [i - (i > j) for i in c if i != j]
        print('    without %s: %.2f' % (R[j][0], rat(c2, v2)))
