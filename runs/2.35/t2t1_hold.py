# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
"""CLOCK, 25 Dec 2026, LL191: kingston's T2 over twice T1 is on file at .382 (F170). As one qubit's T1 moves from day to day, does its T2 keep the ratio? By T2T1_HOLD_RULE.md.
Modes: plants (T1 is real, every T2 is made up, no real T1-to-T2 link is worked out) | open (needs the pass file)."""
import sys, os
sys.path.insert(0, '~/repo/DISCO/holes')
import shut_runs
import collections, hashlib, sqlite3, numpy as np
mode = sys.argv[1]; H = os.path.expanduser('~'); CH = ('ibm_kingston', 'ibm_fez', 'ibm_marrakesh', 'ibm_pittsburgh', 'ibm_boston'); LEAST = 30; GAP = 14; N = 200
if mode == 'open':
    rule = hashlib.sha256(open(H + '/repo/DISCO/holes/T2T1_HOLD_RULE.md', 'rb').read()).hexdigest()[:16]
    me = hashlib.sha256(open(os.path.abspath(__file__), 'rb').read()).hexdigest()[:16]; ok = open(H + '/work/clock/t2t1_pass.txt').read(); assert rule in ok and me in ok, 'NOT PASSED: no look'
db = sqlite3.connect('file:%s/repo/qubit_map/qmap.sqlite?mode=ro' % H, uri=True)
def table(c, Q):
    None
    R = collections.defaultdict(dict)
    for u, v, a in db.execute("select unit,value,at from obs where chip=? and source_kind='ibm_published' and quantity=? and value>0 order by at", (c, Q)): R[int(u)][a[:10]] = v
    return R
def load(c):
    A, B = table(c, 'T1'), table(c, 'T2'); D = sorted({d for R in (A, B) for x in R.values() for d in x}); q = sorted(set(A) | set(B)); T = np.full((2, len(q), len(D)), np.nan); rep = 0; at = {d: i for i, d in enumerate(D)}
    for k, R in enumerate((A, B)):
        for i, u in enumerate(q):
            last = None
            for d in sorted(R.get(u, {})):
                if R[u][d] == last: rep += 1
                else: T[k, i, at[d]] = R[u][d]
                last = R[u][d]
    return q, D, T[0], T[1], rep
def level(X): L = np.log(X); return L - np.nanmedian(L, 0)
def wander(r): return np.subtract(*np.quantile(r, [.75, .25], axis=-1))
def one(x, y, t1, t2, g, step=False):
    None
    J = (lambda z: np.diff(z, axis=-1)) if step else (lambda z: z)
    n = len(x); s = g.choice(np.arange(GAP, n - GAP + 1), N); idx = (np.arange(n)[None] + s[:, None]) % n; X = J(x); xc = X - X.mean(); sl = lambda Y: (Y * xc).sum(-1) / (xc ** 2).sum()
    w = wander(J(y - x)); W = wander(J(y[idx] - x)); b = sl(J(y)); rest = np.maximum(1 / t2 - 1 / (2 * t1), .01 / t2); lift = np.log(t2) - y; K = -np.log(1 / (2 * t1) + rest[idx]) - lift; kb = sl(J(K))
    return w, np.median(W), np.mean(W <= w), b, np.median(kb), np.mean(kb >= b), np.quantile(kb, [.025, .975])
def read(c, q, x, y, t1, t2, g, show):
    out = []; short = []; g2 = np.random.default_rng(1910); st = []
    for i, u in enumerate(q):
        k = np.isfinite(x[i]) & np.isfinite(y[i])
        if k.sum() < LEAST: short.append('q%d %d' % (u, k.sum())); continue
        out.append((u, k.sum(), *one(x[i][k], y[i][k], t1[i][k], t2[i][k], g))); st.append(one(x[i][k], y[i][k], t1[i][k], t2[i][k], g2, True))

    p = g.permutation(len(q)); p = np.where(p == np.arange(len(q)), (p + 1) % len(q), p); dl = []
    for i in range(len(q)):
        k = np.isfinite(x[i]) & np.isfinite(y[p[i]])
        if k.sum() >= LEAST: dl.append(one(x[i][k], y[p[i]][k], t1[i][k], t2[p[i]][k], g))
    n = len(out); hold = sum(o[4] < .05 for o in out); dh = sum(o[2] < .05 for o in dl); past = sum(o[7] < .05 for o in out)
    print('%s: %d qubits | ratio steadier than its own slides: %d | dealt pairs steadier: %d of %d | slope past the known tie: %d | slope, middle %.2f, known tie alone %.2f | wander, middle %.3f, slid %.3f' % (c, n, hold, dh, len(dl), past, np.median([o[5] for o in out]), np.median([o[6] for o in out]), np.median([o[2] for o in out]), np.median([o[3] for o in out])))
    print('      day-to-day steps, no word: steadier %d | past the known tie %d | slope, middle %.2f, known tie alone %.2f' % (sum(o[2] < .05 for o in st), sum(o[5] < .05 for o in st), np.median([o[3] for o in st]), np.median([o[4] for o in st])))
    if show:
        print('   under %d shared days, no vote: %s' % (LEAST, ', '.join(short) or 'none'))
        for o, v in zip(out, st): print('   q%-3d %3d days | wander %.3f, slid %.3f, slides as steady %.3f | slope %+.2f, known tie %+.2f [%+.2f, %+.2f], as steep %.3f | steps: slides as steady %.3f, slope %+.2f, as steep %.3f' % (o[0], o[1], o[2], o[3], o[4], o[5], o[6], o[8][0], o[8][1], o[7], v[2], v[3], v[5]))
    return n, hold, dh, past
print(__doc__, '\nleast days %d, slides at least %d shared days, %d slides' % (LEAST, GAP, N))
for c in CH:
    q, D, T1, T2, rep = load(c); print('\n%s: %d qubits, %d days, %s to %s | repeats of the last number left blank: %d' % (c, len(q), len(D), D[0], D[-1], rep))
    if mode == 'open': read(c, q, level(T1), level(T2), T1, T2, np.random.default_rng(191), True); continue
    for world in ('NO TIE', 'KNOWN TIE ONLY', 'LOCKED, HALF THE QUBITS', 'LOCKED, ALL', 'BOTH DRIFT SLOWLY', 'MISREAD TOGETHER'):
        for seed in (1, 2, 3):
            g = np.random.default_rng(seed); m1 = np.nanmedian(T1, 1, keepdims=True); base = .4 * 2 * m1; err = .10; z = np.exp(.25 * g.standard_normal(T1.shape)); R = (1 / base - 1 / (2 * m1)) * z; true1 = T1 * np.exp(err * g.standard_normal(T1.shape))
            known = 1 / (1 / (2 * true1) + R); lock = .8 * true1 * np.exp(.10 * g.standard_normal(T1.shape)); free = base * z; pick = g.random((len(q), 1)) < .5
            Y = {'N': free, 'K': known, 'L': np.where(pick, lock, known)}.get(world[0], known) if world != 'LOCKED, ALL' else lock
            X1 = T1
            if world[0] == 'B': sd = np.cumsum(g.standard_normal(T1.shape), 1); sd = sd - sd.mean(1, keepdims=True); sd = np.exp(.25 * sd / sd.std(1, keepdims=True)); X1 = T1 * sd; Y = 1 / (1 / (2 * true1 * sd) + R / sd)
            if world[0] == 'M': e = np.exp(.15 * g.standard_normal(T1.shape)); X1 = T1 * e; Y = known * e
            Y = np.where(np.isfinite(T2), Y * np.exp(err * g.standard_normal(T1.shape)), np.nan); print('  %-24s seed %d ' % (world, seed), end=''); read(c, q, level(X1), level(Y), X1, Y, g, False)
