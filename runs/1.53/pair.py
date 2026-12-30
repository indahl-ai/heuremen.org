# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

None
import sys, json, numpy as np; H = '~/work/clock/sound/q147/'; sys.path[:0] = [H, H[:-6], '~/repo/DISCO/holes', '~/repo/checks/tools']; import shut_runs, qubit_columns as QC, edge as E, fade as F
r = np.random.default_rng(17); Q = F.R0 + 'dd_run/'
for c in E.CH:
    J = json.load(open(Q + 'job_dd_ibm_%s.json' % c)); raw = np.load(Q + 'raw_dd_ibm_%s.npz' % c); QC.check(J, raw); shut = {84, 86} | ({13, 15} if c == 'marrakesh' else set()); S = [q for q in J['info']['S'] if q not in shut]; ix = {q: i for i, q in enumerate(S)}; st = J['info']['L_dt'] * 4e-6; Z, G = F.record(c, 'echo on'); W = [e for e in sorted(Z) if e[0] in ix and e[1] in ix]; z = np.abs([Z[e] for e in W]); good = np.array([G[a] > 0 and G[b] > 0 for a, b in W]); full = {q for e in Z for q in e}
    nb = {q: {a if b == q else b for a, b in Z if q in (a, b)} for q in full}; free = [(a, b) for i, a in enumerate(S) for b in S[i + 1:] if b not in nb[a] and not nb[a] & nb[b]]; free = [free[i] for i in r.choice(len(free), 1000, replace=False)]; B = {}; hit = {}
    for i, m in enumerate(J['meta']):
        x = 1. - 2 * np.unpackbits(raw['fin_%d' % i], axis=1)[:, ::-1][:, S]; B[m['dd'], m['mode'], m['N'], m['copy'], m['setting'][0]] = x
    ks = sorted({k[:3] for k in B}, key=str); print('\n%s | %d wires between waiting names, %d with both ends on record, %d kept apart: %s | %d pairs with no wire and no shared neighbor' % (c, len(W), good.sum(), (~good).sum(), ', '.join('%s-%s' % (E.nm(c, W[i][0]), E.nm(c, W[i][1])) for i in np.where(~good)[0]) or 'none', len(free))); own = {}
    print('  flips, light, steps, us | together less apart, wires: middle, past 3 errors up / down | no wire: middle, up / down of 1,000 | slope on the record (error), luck in 100')
    for dd, md, N in ks:
        t = N * st; L = lambda P: tuple(np.array([[sum((B[dd, md, N, cp, s][:, ix[a]] * B[dd, md, N, cp, s][:, ix[b]]).mean() for s in 'XY') for a, b in P] for cp in (0, 1)]) for _ in (0,))[0]; Ap = lambda P: np.array([[sum(B[dd, md, N, cp, s][:, ix[a]].mean() * B[dd, md, N, cp, s][:, ix[b]].mean() for s in 'XY') for a, b in P] for cp in (0, 1)])
        T, A = L(W), Ap(W); T0, A0 = L(free), Ap(free); n = len(B[dd, md, N, 0, 'X']); e = 1 / np.sqrt(n); X = T - A; sg = lambda T, X: np.where(abs(T.mean(0)) > 0, np.sign(T.mean(0)), 1) * X.mean(0) / e; u, u0 = sg(T, X)[good], sg(T0, T0 - A0)
        def slope(z):
            f = T[:, good] * np.sin(np.pi * z * t) ** 2; return (X[0, good] * f[1] + X[1, good] * f[0]).sum() / (2 * (f[0] * f[1]).sum()), e / np.sqrt((f.mean(0) ** 2).sum())
        hit[dd, md, N] = sg(T, X); s = ''
        if N:
            a, er = slope(z[good]); g = f = None; link = lambda zz: np.corrcoef(X.mean(0)[good], (T.mean(0)[good] * np.sin(np.pi * zz * t) ** 2))[0, 1]; k = link(z[good]); luck = np.mean([link(r.permutation(z[good])) >= k for _ in range(2000)]) * 100; s = '%.2f (%.2f), %.1f' % (a, er, luck); v = np.clip(X.mean(0) / T.mean(0), 0, 1); own[dd, md, N] = np.where(abs(T.mean(0)) > .12, np.arcsin(np.sqrt(v)) / np.pi / t, np.nan)
        print('  %-3s %-4s %2d %4.0f | %+.4f, %d / %d of %d | %+.4f, %d / %d | %s' % (dd, 'lit' if md == 'M' else 'dark', N, t * 1e3, np.median(u) * e, (u > 3).sum(), (u < -3).sum(), good.sum(), np.median(u0) * e, (u0 > 3).sum(), (u0 < -3).sum(), s))
    P = [k for k in hit if k[2] in (8, 16)]; h = np.array([hit[k] for k in P]); show = lambda k: ', '.join('%s-%s (%.1f)' % (E.nm(c, W[i][0]), E.nm(c, W[i][1]), z[i]) for i in np.where(k & good)[0]) or 'none'
    print('  8 and 16 steps, eight looks a wire: past 3 errors in 4 or more %d, in 1 to 3 %d, in none %d of %d' % (((h > 3).sum(0)[good] >= 4).sum(), (((h > 3).sum(0)[good] > 0) & ((h > 3).sum(0)[good] < 4)).sum(), ((h > 3).sum(0)[good] == 0).sum(), good.sum())); print('  IN NONE: ' + show((h > 3).sum(0) == 0)); print('  NO WAIT, past 3 errors: ' + show(np.any([hit[k] > 3 for k in hit if k[2] == 0], axis=0)))
    K = [k for k in own if k[2] in (8, 16)]; print('  BY WIRE: record kHz | own pull from the shots, - where the two together are under .12: ' + ', '.join('%s %s %d' % (d, 'lit' if m == 'M' else 'dark', N) for d, m, N in K))
    for i, w in enumerate(W): print('    %s-%s%s %.1f | %s' % (E.nm(c, w[0]), E.nm(c, w[1]), '' if good[i] else ' NO WORKING RECORD', z[i], ' '.join('%.1f' % own[k][i] if np.isfinite(own[k][i]) else '-' for k in K)))
