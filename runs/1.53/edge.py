# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

"""edge.py (Clock, 26 Dec 2026; LL382, LL383). Is anything left past the edge of the field, and does any of a neighbor's turn come late?
  edge.py timing          from the submit logs: is there any wait before the closing gate? No counts opened.
  edge.py plants          made-up turns on each run's own arrow lengths and shot counts
  edge.py read            the real counts
FAR: reach run (3 layouts) and distance run (corner layout), 22 Oct, 39 qubits read 8 times or left dark, waiting qubits up to 8 and more couplings from the nearest light. turn = arrow after pulses against arrow after the same wait, by copy.
  mean = signed turn, 8 pulses. hidden = copy 0 x copy 1, averaged: shot noise drops out, so it's the size squared of a turn that repeats, whatever its sign. DARK AGAINST DARK: the same two sums on two dark circuits that differ only in name.
LATE: turn(N) = a N - B, B = a T/L. Length run, 4 and 8 pulses, two readout lengths, NO FLIPS in it. a from one copy and B from the other, so their noise can't make a lag.
FRESH: clock started right after 72 pulses, then 9 dark steps: whatever lands is late. Against 72 dark steps. a from the job's own no-preload arms.
q84 and q86 are never read, on any chip."""
import json, os, re, sys, numpy as np
H = os.path.expanduser('~/repo/'); R = H + 'arxiv_one_readout/'; sys.path.insert(0, H + 'DISCO/holes'); import shut_runs, sound_lag as SL
CH = ('fez', 'kingston', 'marrakesh'); HELD = {84, 86}; BLANK = {('marrakesh', q) for q in (111, 113, 115, 119)}; W = lambda x: (x + np.pi) % (2 * np.pi) - np.pi; deg = np.degrees
def nm(c, q): return 'a name kept blank' if (c, q) in BLANK else 'q%d' % q
def exps(Z, i, n):
    wide = Z['fin_%d' % i].shape[1]
    if wide != -(-n // 8): raise SystemExit('STOPPED: fin_%d is %d bytes a shot, and %d qubits need %d. The echo run saves all 156 (bit q = qubit q)' % (i, wide, n, -(-n // 8)))
    return 1 - 2. * np.unpackbits(Z['fin_%d' % i], axis=1)[:, ::-1][:, :n].mean(0)
def arrows(job, raw, ns, key):
    None
    J = json.load(open(R + job)); Z = np.load(R + raw); o = {}
    for i, m in enumerate(J['meta']):
        k = key(m)
        if k is None: continue
        s = m.get('setting', m.get('basis', ''))[0]; o.setdefault((k, m['copy']), {})[s] = exps(Z, i, ns(k) if callable(ns) else ns)
    return J, {k: v['X'] + 1j * v['Y'] for k, v in o.items()}
def far(c):
    None
    U = []; J = json.load(open(R + 'reach_run/job_reach_ibm_%s.json' % c)); L = J['info']['layouts']; _, A = arrows('reach_run/job_reach_ibm_%s.json' % c, 'reach_run/raw_reach_ibm_%s.npz' % c, 117, lambda m: (m['layout'], m['mode']) if m['N'] else None)
    for k, l in enumerate(L):
        for j, (q, d) in enumerate(zip(l['S'], l['d'])):
            other = next((x for x in ((k + 1) % 3, (k + 2) % 3) if q in L[x]['S']), None); X = [A[(other, 'D'), cp][L[other]['S'].index(q)] if other is not None else np.nan for cp in (0, 1)]
            U.append(('reach %d' % l['centre'], q, d, [A[(k, 'M'), cp][j] for cp in (0, 1)], [A[(k, 'D'), cp][j] for cp in (0, 1)], X, J['shots']))
    P = json.load(open(R + 'deciding_runs/job_distance_ibm_%s.json' % c)); I = P['info']; _, A = arrows('deciding_runs/job_distance_ibm_%s.json' % c, 'deciding_runs/raw_distance_ibm_%s.npz' % c, 117, lambda m: (m['layout'], m['mode']) if m['N'] else None)
    E = json.load(open(R + 'reach_run/job_reach_ibm_%s.json' % c))['info']['coupling_edges']; nb = {}
    for a, b in E: nb.setdefault(a, set()).add(b); nb.setdefault(b, set()).add(a)
    dd = {q: 0 for q in I['E_ball']}; todo = list(I['E_ball'])
    for u in todo:
        for v in nb[u]:
            if v not in dd: dd[v] = dd[u] + 1; todo.append(v)
    for j, q in enumerate(I['S_ball']):
        X = [A[('spread', 'D'), cp][I['S_spread'].index(q)] if q in I['S_spread'] else np.nan for cp in (0, 1)]; U.append(('corner', q, dd[q], [A[('ball', 'M'), cp][j] for cp in (0, 1)], [A[('ball', 'D'), cp][j] for cp in (0, 1)], X, P['shots']))
    n = len(U); U = [u for u in U if u[1] not in HELD]
    f = lambda i: np.array([u[i] for u in U]); return dict(run=f(0), q=f(1), d=f(2), M=f(3), D=f(4), X=f(5), shots=f(6), all=n)
def turns(M, D, n):
    g = np.angle(M * np.conj(D)); s = np.sqrt((1 / np.abs(M) ** 2 + 1 / np.abs(D) ** 2) / n[:, None]); return g, s
def summ(g, s, q, r, B=2000):
    None
    ok = np.isfinite(g).all(1) & np.isfinite(s).all(1); g, s, q = deg(g[ok]), deg(s[ok]), q[ok]; w = 1 / (s ** 2).mean(1); u, inv = np.unique(q, return_inverse=True)
    A = np.stack([np.bincount(inv, x, len(u)) for x in (w, w * g.mean(1), w ** 2, w ** 2 * g[:, 0] * g[:, 1])]); f = lambda a: (a[1] / a[0], a[3] / a[2]); b = np.array([f(A[:, r.integers(0, len(u), len(u))].sum(1)) for _ in range(B)]); p = f(A.sum(1)); return p[0], *np.percentile(b[:, 0], [2.5, 97.5]), p[1], *np.percentile(b[:, 1], [2.5, 97.5]), len(g), len(u)
BINS = [('1', 1, 1), ('2', 2, 2), ('3', 3, 3), ('4', 4, 4), ('5', 5, 5), ('6', 6, 6), ('7', 7, 7), ('8 on', 8, 99), ('5 on', 5, 99), ('6 on', 6, 99)]
def ln(M, D): return 100 * (np.abs(M.mean(1)).sum() / np.abs(D.mean(1)).sum() - 1)
def rt(v): return np.sign(v) * abs(v) ** .5
def show(F, r, names=True):
    for c, u in F.items():
        g, s = turns(u['M'], u['D'], u['shots']); gx, sx = turns(u['X'], u['D'], u['shots']); print('\n%s. Degrees over 8 pulses. hidden = root of copy 0 x copy 1, minus sign when the product is under zero' % c); print('  couplings to nearest light | rows, qubits | mean turn [95]          | hidden [95]              | dark against dark: mean, hidden [95] | arrow length, light over dark, in 100')
        for t, a, b in BINS:
            k = (u['d'] >= a) & (u['d'] <= b); x = summ(g[k], s[k], u['q'][k], r); y = summ(gx[k], sx[k], u['q'][k], r); B = [ln(u['M'][k][i], u['D'][k][i]) for i in (r.integers(0, k.sum(), k.sum()) for _ in range(1000))]
            print('  %-26s | %3d, %3d     | %+6.2f [%+6.2f, %+6.2f] | %+5.2f [%+5.2f, %+5.2f]  | %+5.2f, %+5.2f [%+5.2f, %+5.2f] on %d | %+.1f [%+.1f, %+.1f]' % (t, x[6], x[7], *x[:3], rt(x[3]), rt(x[4]), rt(x[5]), y[0], rt(y[3]), rt(y[4]), rt(y[5]), y[6], ln(u['M'][k], u['D'][k]), *np.percentile(B, [2.5, 97.5])))
        if not names: continue
        k = u['d'] >= 5; z = g / s; zx = gx / sx; two = lambda z: (np.sign(z[:, 0]) == np.sign(z[:, 1])) & (np.abs(z).min(1) > 2); hit = np.where(k & two(z))[0]; print('  past the edge, both copies over 2 errors the same way: %d of %d rows (dark against dark %d of %d; luck gives about %.1f)' % (len(hit), k.sum(), (k & two(zx)).sum(), (k & np.isfinite(zx).all(1)).sum(), k.sum() * 2 * .02275 ** 2))
        for i in hit: o = [(u['run'][j], u['d'][j], deg(g[j].mean()), deg(np.hypot(*s[j]) / 2)) for j in np.where(u['q'] == u['q'][i])[0] if j != i]; print('    %-18s %-9s %d away: %+.2f and %+.2f, error %.2f each | same qubit elsewhere: %s' % (nm(c, u['q'][i]), u['run'][i], u['d'][i], *deg(g[i]), deg(s[i].mean()), '; '.join('%s, %d away %+.1f (%.1f)' % x for x in o)))
LEN = [('fez', 'length_run/', 'fez'), ('fez r2', 'length_repeat/r2/fez/', 'fez'), ('kingston', 'length_run/', 'kingston'), ('kingston repeat', 'length_repeat/', 'kingston'), ('kingston r2', 'length_repeat/r2/kingston/', 'kingston'), ('marrakesh', 'length_run/', 'marrakesh')]
DIST = {}
def place(c, S):
    if c not in DIST: DIST[c] = SL.load(c)
    G = DIST[c]; assert list(G['S']) == list(S); return G['d'], SL.line(G['z']['off', 'M'] * np.conj(G['z']['off', 'D']))[0]
def lengthrun(folder, c):
    J, A = arrows(folder + 'job_ibm_%s.json' % c, folder + 'raw_ibm_%s.npz' % c, 117, lambda m: (m['length'], m['mode'], m['N']) if m['arm'] == 'S' else None); S = np.array(J['S']); k = ~np.isin(S, list(HELD))
    return dict(S=S[k], d=place(c, J['S'])[0][k], n=J['shots'], L={x: v * J['dt'] * 1e9 for x, v in J['L_dt'].items()}, A={a: v[k] for a, v in A.items()})
def ab(G, x):
    None
    a, B, e = [], [], []
    for cp in (0, 1):
        g4, g8 = (np.angle(G['A'][(x, 'M', N), cp] * np.conj(G['A'][(x, 'D', N), cp])) for N in (4, 8)); up = g4 + W(g8 - 2 * g4); a.append(up / 4); B.append(up - g4); v = lambda N: sum(1 / np.abs(G['A'][(x, m, N), cp]) ** 2 for m in 'MD') / G['n']; e.append(np.sqrt(v(8) + 4 * v(4)))
    return np.array(a), np.array(B), np.array(e)
def lag(a, B, e, d, L, r, boots=1500):
    None
    w = 1 / (e ** 2).mean(0)
    def f(i):
        X = lambda c: np.stack([a[c][i], a[c][i] * (d[i] - 1)], 1) / L; t = lambda x: sum((w[i] * x[c][i] * B[1 - c][i]).sum() for c in (0, 1)) / (2 * (w[i] * x[0][i] * x[1][i]).sum()) * L; T = (X(0).T * w[i]) @ X(1); T = T + T.T; return np.append([t(a), t(a * d)], np.linalg.solve(T, (X(0).T * w[i]) @ B[1][i] + (X(1).T * w[i]) @ B[0][i])[1])
    n = len(d); b = [f(r.integers(0, n, n)) for _ in range(boots)]; one = [f(np.delete(np.arange(n), i))[0] for i in range(n)]; return f(np.arange(n)), np.percentile(b, [2.5, 97.5], 0), (np.argmin(one), min(one), np.argmax(one), max(one)), np.std(b, 0)
fm = lambda p, b, j: '%+5.0f [%+5.0f, %+5.0f]' % (p[j], b[0][j], b[1][j])
def showlen(GS, r):
    print('\nLATE, the two-length runs, no flips. ns; 95 in 100 from redrawing qubits. 119 ns is sound over a millimeter'); K = {}
    for (t, _, c), G in GS.items():
        for x in ('L1', 'L2'): a, B, e = ab(G, x); p, b, o, sd = lag(a, B, e, G['d'], G['L'][x], r); K[t, x] = p, sd; print('  %-16s %s %4.0f ns | shared lag %s | full trip %s | growth a spacing %s | without one qubit: %+.0f (%s) to %+.0f (%s) | middle turn %+.2f deg a pulse' % (t, x, G['L'][x], fm(p, b, 0), fm(p, b, 1), fm(p, b, 2), o[1], nm(c, G['S'][o[0]]), o[3], nm(c, G['S'][o[2]]), deg(np.median(a.mean(0)))))
    print('  JOINED, each weighed by its own error, shared lag | full trip | growth:')
    for t, ks in [(c, [k for k in K if k[0].startswith(c)]) for c in CH] + [('all long', [k for k in K if k[1] == 'L1']), ('all short', [k for k in K if k[1] == 'L2']), ('all twelve', list(K))]: P = np.array([K[k][0] for k in ks]); s = np.array([K[k][1] for k in ks]); w = 1 / s ** 2; m = (w * P).sum(0) / w.sum(0); E = w.sum(0) ** -.5; print('    %-11s %d reads: ' % (t, len(ks)) + ' | '.join('%+.0f +- %.0f' % v for v in zip(m, E)) + '   (do they agree, shared lag: chi2 %.1f on %d)' % ((w * (P - m) ** 2).sum(0)[0], len(ks) - 1))
def fresh(c):
    J, A = arrows('deciding_runs/job_freshclock_ibm_%s.json' % c, 'deciding_runs/raw_freshclock_ibm_%s.npz' % c, 117, lambda m: (m['pre'], m['win'])); S = np.array(J['info']['S']); d, a0 = place(c, J['info']['S']); k = ~np.isin(S, list(HELD))
    P = json.load(open(SL.D + 'props_dd_ibm_%s.json' % c)); ed = {tuple(sorted(g['qubits'])) for g in P['gates'] if len(g['qubits']) == 2}; wired = np.array([any(tuple(sorted((s, e))) in ed for e in J['info']['E']) for s in S]); return dict(S=S[k], d=d[k], wired=wired[k], a0=a0[k], n=J['shots'], L=J['info']['L_dt'] * 4., A={x: v[k] for x, v in A.items()})
def freshlag(G, r, late=('M72', 'D72'), who=None):
    None
    A = G['A']; pool = lambda k: (A[k, 0] + A[k, 1]) / 2; g = np.angle(pool(('M0', 'M')) * np.conj(pool(('M0', 'D')))); x = (g + 2 * np.pi * np.round((9 * G['a0'] - g) / (2 * np.pi))) / 9; y = np.angle(pool((late[0], 'D')) * np.conj(pool((late[1], 'D')))); e2 = sum(1 / np.abs(pool((k, 'D'))) ** 2 for k in late) / (2 * G['n']); who = np.ones(len(x), bool) if who is None else who; w = 1 / (e2 + np.median(np.abs(y[who])) ** 2); f = lambda i: G['L'] * (w[i] * x[i] * y[i]).sum() / (w[i] * x[i] ** 2).sum(); i = np.where(who)[0]; return f(i), *np.percentile([f(r.choice(i, len(i))) for _ in range(1500)], [2.5, 97.5]), deg(np.median(y[i])), deg(np.median(np.sqrt(e2[i])))
def showfresh(FS, r):
    print('\nFRESH CLOCK, no flips: started right after the last of 72 pulses, then left dark. ns, a = its own turn a pulse. The control has no light in it at all');
    for c, G in FS.items():
        for t, k in (('every waiting qubit', None), ('wired to a light', G['wired']), ('not wired', ~G['wired'])):
            print('  %-10s %-20s %3d | after 72 pulses %+5.0f [%+5.0f, %+5.0f], middle leftover %+.2f deg (error %.2f) | control, 72 dark steps against none %+5.0f [%+5.0f, %+5.0f], middle %+.2f' % (c, t, len(G['S']) if k is None else k.sum(), *freshlag(G, r, who=k), *freshlag(G, r, ('D72', 'M0'), k)[:4]))
def noisy(z, n, r): return z + (r.normal(size=z.shape) * np.sqrt(np.clip(1 - z.real ** 2, 1e-4, 1)) + 1j * r.normal(size=z.shape) * np.sqrt(np.clip(1 - z.imag ** 2, 1e-4, 1))) / np.sqrt(n)
def timing():
    print('Longest and shortest circuit in the submit log, us, beside start gate + steps + closing gate + last readout with NO wait added')
    for t, f, lo, hi in (('length run', 'length_run/fire_ibm_%s.log', 4, 8), ('fresh clock', 'deciding_runs/fire_freshclock_ibm_%s.log', 9, 81), ('distance', 'deciding_runs/fire_distance_ibm_%s.log', 0, 8), ('reach', 'reach_run/fire_reach.log', 0, 8)):
        for c, L1, L2, g in (('fez', 1660, 1340, 24), ('kingston', 2180, 1380, 32), ('marrakesh', 2684, 1884, 36)):
            tx = open(R + (f % c if '%' in f else f)).read(); m = re.findall(r'%s: (?:[^\n]*?)(\d+\.\d)-(\d+\.\d) us' % ('ibm_' + c), tx)[-1]; s = L2 if t == 'length run' else L1; print('  %-11s %-9s log %5s to %5s | no wait %6.2f to %6.2f' % (t, c, *m, (lo * s + 2 * g + L1) / 1e3, (hi * L1 + 2 * g + L1) / 1e3))
def plants():
    F = {c: far(c) for c in CH}; GS = {x: lengthrun(x[1], x[2]) for x in LEN}; r = np.random.default_rng(11); print('FAR PLANTS, 200 worlds each, rows 5 couplings and farther, laid as a steady turn with a random sign on each qubit; degrees over 8 pulses')
    for c, u in F.items():
        k = u['d'] >= 5; n = u['shots'][k]; base = np.abs(u['D'][k].mean(1))[:, None] * np.ones((1, 2)) * np.exp(.7j); q = u['q'][k]; uq, inv = np.unique(q, return_inverse=True)
        for size in (0, .5, 1, 2):
            v = []
            for _ in range(200): t = np.radians(size) * r.choice([-1, 1], len(uq))[inv]; g, s = turns(noisy(base * np.exp(1j * t[:, None]), n[:, None], r), noisy(base, n[:, None], r), n); v.append(summ(g, s, q, r, 200))
            v = np.array(v); print('  %-10s laid %.1f: hidden reads %.2f (root of the average), range holds the truth %.2f, clear of zero %.2f' % (c, size, rt(v[:, 3].mean()), ((v[:, 4] <= size ** 2) & (size ** 2 <= v[:, 5])).mean(), (v[:, 4] > 0).mean()))
    print('LAG PLANTS, 100 worlds each, each run\'s own turns, arrows and shots; ns')
    for (t, _, c), G in GS.items():
        for x in ('L1', 'L2'):
            a = ab(G, x)[0].mean(0)
            for T in (0, 120):
                v = []
                for _ in range(100):
                    Q = dict(G, A={})
                    for N in (4, 8):
                        for cp in (0, 1): D = G['A'][(x, 'D', N), cp]; Q['A'][(x, 'D', N), cp] = noisy(D, G['n'], r); Q['A'][(x, 'M', N), cp] = noisy(np.abs(G['A'][(x, 'M', N), cp]) * np.exp(1j * (np.angle(D) + a * (N - T / G['L'][x]))), G['n'], r)
                    p, b, _, _ = lag(*ab(Q, x), G['d'], G['L'][x], r, 150); v.append((p[0], b[0][0] <= T <= b[1][0], b[0][0] > 0))
                v = np.array(v); print('  %-16s %s laid %3d: reads %+4.0f (spread %3.0f), range holds %.2f, clear of zero %.2f' % (t, x, T, v[:, 0].mean(), v[:, 0].std(), v[:, 1].mean(), v[:, 2].mean()))
if __name__ == '__main__':
    m = sys.argv[1:] or ['']; r = np.random.default_rng(26)
    if m[0] == 'timing': timing()
    elif m[0] == 'plants': plants()
    elif m[0] == 'read':
        F = {c: far(c) for c in CH}; print('ROWS, far: ' + ', '.join('%s %d on file = %d used + %d kept shut (q84, q86)' % (c, u['all'], len(u['q']), u['all'] - len(u['q'])) for c, u in F.items())); show(F, r); showlen({x: lengthrun(x[1], x[2]) for x in LEN}, r); showfresh({c: fresh(c) for c in CH}, r)
    else: sys.exit(__doc__)
