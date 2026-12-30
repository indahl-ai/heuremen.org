# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
None
import re, hashlib, numpy as np
P = '~/repo/DISCO/holes/t2t1_hold_out.txt'; s = open(P).read(); print('from t2t1_hold_out.txt', hashlib.sha256(s.encode()).hexdigest()[:16]); chip = None; R = {}
for l in s.splitlines():
    m = re.match(r'ibm_(\w+): \d+ qubits \|', l); chip = m[1] if m else chip
    m = re.match(r'   q(\d+) +(\d+) days \| wander ([\d.]+), slid ([\d.]+), slides as steady ([\d.]+) \| slope ([-+][\d.]+), known tie ([-+][\d.]+) \[([-+][\d.]+), ([-+][\d.]+)\], as steep ([\d.]+) \| steps: slides as steady ([\d.]+), slope ([-+][\d.]+), as steep ([\d.]+)', l)
    if m: R.setdefault(chip, []).append(tuple(map(float, m.groups())))
q = lambda L: ', '.join('q%d' % r[0] for r in L) or 'none'
for c, L in R.items():
    b = np.array([r[5] for r in L]); st = [r[4] < .05 for r in L]; pa = [r[9] < .05 for r in L]; sp = [r[12] < .05 for r in L]
    print('\n%s: %d by name | steady %d, past %d, both %d, both and past on steps too %d, neither %d' % (c, len(L), sum(st), sum(pa), sum(a and p for a, p in zip(st, pa)), sum(a and p and t for a, p, t in zip(st, pa, sp)), sum(not a and not p for a, p in zip(st, pa))))
    print('  slope: 10 in 100 below %+.2f, a quarter %+.2f, middle %+.2f, a quarter over %+.2f, 10 in 100 over %+.2f | from .85 to 1.15: %d | under 0: %d' % (*np.quantile(b, [.1, .25, .5, .75, .9]), ((b >= .85) & (b <= 1.15)).sum(), (b < 0).sum()))
    if c == 'kingston':
        print('  slope .85 to 1.15, steady and past: %s' % q([r for r, a, p in zip(L, st, pa) if a and p and .85 <= r[5] <= 1.15])); print('  steady, not past: %s' % q([r for r, a, p in zip(L, st, pa) if a and not p])); print('  past, not steady: %s' % q([r for r, a, p in zip(L, st, pa) if p and not a])); print('  neither: %s' % q([r for r, a, p in zip(L, st, pa) if not a and not p]))
        for nm, k in (('steepest', -1), ('flattest', 1)): print('  %s six: %s' % (nm, ', '.join('q%d %+.2f' % (r[0], r[5]) for r in sorted(L, key=lambda r: k * r[5])[:6])))
