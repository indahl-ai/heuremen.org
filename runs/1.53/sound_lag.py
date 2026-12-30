# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

None
import json, math, os, sys, time
from multiprocessing import Pool
import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); X = os.path.expanduser('~/repo/heuremen.org/experiments/'); D = os.path.expanduser('~/repo/heuremen.org/experiments/2026-10-22-dd-run/'); CH = ('fez', 'kingston', 'marrakesh'); NS = np.array([2, 4, 8, 16]); CG = np.radians(np.arange(-90, 90, .25)); PH = np.exp(-1j * np.outer(NS, CG))
def plan(edges):
    xy = {20 * r + i: (float(i), 2. * r) for r in range(8) for i in range(16)}
    for q in range(156):
        if q not in xy: nb = [a if b == q else b for a, b in edges if q in (a, b)]; lo = min(nb); xy[q] = (xy[lo][0], xy[lo][1] + 1.)
    return np.array([xy[q] for q in range(156)])
def load(c):
    J = json.load(open(D + 'job_dd_ibm_%s.json' % c)); P = json.load(open(D + 'props_dd_ibm_%s.json' % c)); Z = np.load(D + 'raw_dd_ibm_%s.npz' % c); I = J['info']; S = np.array(I['S']); E = np.array(I['E'])
    edges = sorted({tuple(sorted(g['qubits'])) for g in P['gates'] if len(g['qubits']) == 2}); xy = plan(edges); d = np.array([np.hypot(*(xy[E] - xy[s]).T).min() for s in S]); wired = np.array([any((min(s, e), max(s, e)) in set(edges) for e in E) for s in S]); acc = {}
    for i, m in enumerate(J['meta']):
        b = np.unpackbits(Z['fin_%d' % i], axis=1)[:, ::-1][:, :156]; v = 1 - 2. * b.mean(0)[S]; acc.setdefault((m['dd'], m['mode'], m['N'], m['setting']), []).append(v)
    z = {(dd, mo): np.array([np.mean(acc[dd, mo, N, 'XX'], 0) + 1j * np.mean(acc[dd, mo, N, 'YY'], 0) for N in NS]) for dd in ('off', 'on') for mo in 'DM'}; n = J['shots'] * 2
    return dict(c=c, S=S, d=d, wired=wired, z=z, n=n, L=I['L_dt'] * I['dt'] * 1e9)
def night(c):
    None
    G = load(c); P = X + '2026-10-21-control-run/'; J = json.load(open(P + 'job_ibm_%s.json' % c)); Z = np.load(P + 'raw_ibm_%s.npz' % c); acc = {}; assert list(J['S']) == list(G['S'])
    for i, m in enumerate(J['meta']):
        if m['arm'] == 'S' and m['N']: acc.setdefault((m['mode'], m['N'], m['setting']), []).append(1 - 2. * np.unpackbits(Z['fin_%d' % i], axis=1)[:, ::-1][:, :len(J['S'])].mean(0))
    n = 2 * Z['fin_%d' % [i for i, m in enumerate(J['meta']) if m['arm'] == 'S'][0]].shape[0]; z = {('off', mo): np.array([np.mean(acc[mo, N, 'XX'], 0) + 1j * np.mean(acc[mo, N, 'YY'], 0) for N in (2, 4, 8)]) for mo in 'DM'}; return dict(G, z=z, n=n)
def noisy(z, n, r): sd = lambda v: np.sqrt(np.clip(1 - v ** 2, 1e-4, 1) / n); return z + sd(z.real) * r.normal(size=z.shape) + 1j * sd(z.imag) * r.normal(size=z.shape)
def line(g):
    None
    s = np.einsum('nq,ng->qg', g, PH[:len(g)]); k = np.abs(s).argmax(1); q = np.arange(len(k)); return CG[k], -np.angle(s[q, k])
def bits(z, n, r=None): f = (lambda v: v) if r is None else (lambda v: noisy(v, n, r)); o = {dd: line(f(z[dd, 'M']) * np.conj(f(z[dd, 'D']))) for dd in ('off', 'on')}; return o['off'][0], o['off'][1], o['on'][1], o['on'][0]
W = lambda x: (x + np.pi) % (2 * np.pi) - np.pi
def solve(M, B, sd):
    None
    dof = len(B) - M.shape[1]
    def go(x): w = 1 / (sd ** 2 + x ** 2); A = M.T * w; q = np.linalg.solve(A @ M + 1e-12 * np.eye(M.shape[1]), A @ B); return q, (w * (B - M @ q) ** 2).sum()
    if go(0.)[1] <= dof: return go(0.)[0], 0.
    lo, hi = 0., 3.
    for _ in range(22): m = (lo + hi) / 2; lo, hi = (m, hi) if go(m)[1] > dof else (lo, m)
    return go(hi)[0], hi
def pieces(z, n, r, dd, shots=60):
    None
    def one(q=None):
        f = (lambda v: v) if q is None else (lambda v: noisy(v, n, q)); a = line(f(z['off', 'M']) * np.conj(f(z['off', 'D']))); b = a if dd == 'off' else line(f(z['on', 'M']) * np.conj(f(z['on', 'D']))); return a[0], b[1]
    a, B = one(); return a, B, np.sqrt(np.mean([W(one(r)[1] - B) ** 2 for _ in range(shots)], 0)) + 1e-3
KEYS = ('T0 fez', 'T0 kingston', 'T0 marrakesh', 'growth', 'full trip') + tuple('full trip %s %s' % (c, w) for w in ('flips', 'no flips') for c in CH)
def stack(Q):
    None
    M, B, w = [], [], []; k = len(Q); ex = []
    for i, (a, b, sd, d, L) in enumerate(Q): x = solve(np.stack([a, a * (d - 1)], 1) / L, b, sd)[1]; m = np.zeros((len(a), k + 1)); m[:, i] = a / L; m[:, k] = a * (d - 1) / L; M.append(m); B.append(b); w.append(1 / (sd ** 2 + x ** 2)); ex.append(x)
    M, B, w = np.concatenate(M), np.concatenate(B), np.concatenate(w); A = M.T * w; q = np.linalg.solve(A @ M + 1e-12 * np.eye(k + 1), A @ B); f = np.concatenate([a * d / L for a, b, sd, d, L in Q]); return np.append(q, (w * f * B).sum() / (w * f * f).sum()), ex
def nums(on, off): return np.concatenate([stack(on)[0], [stack([x])[0][2] for x in on], [stack([x])[0][2] for x in off]])
cut = lambda Q, J: [tuple(y[i] for y in x[:4]) + (x[4],) for x, i in zip(Q, J)]
def ranges(on, off, r, boots):
    b = []
    for _ in range(boots): J = [r.integers(0, len(x[0]), len(x[0])) for x in on]; b.append(nums(cut(on, J), cut(off, J)))
    return nums(on, off), *np.percentile(b, [2.5, 97.5], 0)
def cost(z, n, r, dd, d, L):
    None
    nn = NS[:len(z[dd, 'M'])]; X_ = np.stack([-nn, np.ones(len(nn))], 1); f = lambda M, D: np.log(np.maximum(np.abs(M), 1e-3) / np.maximum(np.abs(D), 1e-3)); y = f(z[dd, 'M'], z[dd, 'D']); sd = np.sqrt(1 / (n * np.maximum(np.abs(z[dd, 'M']), 1e-2) ** 2) + 1 / (n * np.maximum(np.abs(z[dd, 'D']), 1e-2) ** 2)); g, B, e = [], [], []
    for q in range(y.shape[1]): w = 1 / sd[:, q] ** 2; A = X_.T * w; V = np.linalg.inv(A @ X_); u = V @ A @ y[:, q]; g.append(u[0]); B.append(u[1]); e.append(V[1, 1] ** .5)
    Q = (np.array(g), np.array(B), np.array(e), d, L); one = lambda x: stack([x])[0][2]; b = [one(cut([Q], [r.integers(0, len(d), len(d))])[0]) for _ in range(1000)]; return np.median(g), np.median(B), one(Q), *np.percentile(b, [2.5, 97.5])
def tri(u): u = u % 1.; return np.where(u < .25, u, np.where(u < .75, .5 - u, u - 1.))
def lay(G, a, c, T, extra, r):
    None
    z = {}; u = T / G['L']
    for dd in ('off', 'on'):
        e = r.normal(size=len(a)) * extra[dd == 'on']; ph = np.outer(NS, a) - a * u + e if dd == 'off' else np.outer(NS, c) - a * tri(u) + e
        D_ = G['z'][dd, 'D']; z[dd, 'D'] = noisy(D_, G['n'], r); z[dd, 'M'] = noisy(np.abs(G['z'][dd, 'M']) * np.exp(1j * (np.angle(D_) + ph)), G['n'], r)
    return z
SELF = [H + '/sound_lag.py', H + '/sound_lag_set.json']; SET = 'sound_lag_set.json'; TRUTH = ((0, 0), (150, 0), (120, 120), (240, 240)); READER = 'sound-lag-%s'
def start():
    global GG, AA; GG = [load(c) for c in CH]; AA = []
    for G in GG: r = np.random.default_rng(23); a, B, sd = pieces(G['z'], G['n'], r, 'on'); c = line(G['z']['on', 'M'] * np.conj(G['z']['on', 'D']))[0]; _, Bo, so = pieces(G['z'], G['n'], r, 'off'); m = np.stack([a, a * (G['d'] - 1)], 1) / G['L']; AA.append((a, c, (solve(m, Bo, so)[1], solve(m, B, sd)[1])))
def one(j):
    seed, i, T0, s = j; r = np.random.default_rng([seed, i, T0, s]); Z = [lay(G, a, c, T0 + s * (G['d'] - 1), x, r) for G, (a, c, x) in zip(GG, AA)]; on, off = ([(*pieces(z, G['n'], r, dd, 30), G['d'], G['L']) for G, z in zip(GG, Z)] for dd in ('on', 'off')); q, lo, hi = ranges(on, off, r, 200); return j, q, lo, hi
if __name__ == '__main__':
    mode = sys.argv[1]
    if mode in ('practice', 'cover'):
        C = {'__file__': H + '/h2/coverage.py', '__name__': 'x'}; exec(compile(open(H + '/h2/coverage.py').read(), 'coverage.py', 'exec'), C); seeds = (1, 2) if mode == 'practice' else (5, 6); cnt = 150 if mode == 'practice' else 300; t = time.time(); R = []; good = lambda k, u: 'full trip' not in k or u[0] == u[1]
        if mode == 'cover':
            for k in KEYS: C['plan'](READER % k.replace(' ', '-'), SELF, [('T0 %d growth %d' % u, sd) for u in TRUTH if good(k, u) for sd in seeds], 'sound_lag_cover_out.txt')
        with Pool(4, start) as P:
            for k, x in enumerate(P.imap_unordered(one, [(sd, i, *u) for sd in seeds for u in TRUTH for i in range(cnt)], 4)):
                R.append(x)
                if k % 400 == 0: print(k, '%.0f s' % (time.time() - t), file=sys.stderr, flush=True)
        R.sort(key=lambda x: x[0]); wd = {k: 1. for k in KEYS} if mode == 'practice' else json.load(open(H + '/' + SET)); new = {}
        for m, k in enumerate(KEYS):
            need = []
            for u in TRUTH:
                if not good(k, u): continue
                tr = u[0] if k.startswith('T0') else u[1]
                for sd in seeds:
                    x = [y for y in R if y[0][0] == sd and y[0][2:] == u]; q, lo, hi = (np.array([y[i][m] for y in x]) for i in (1, 2, 3)); lo, hi = q - wd[k] * (q - lo), q + wd[k] * (hi - q); hit = (lo <= tr) & (tr <= hi); f = np.where(tr < q, (q - tr) / np.maximum(q - lo, 1e-9), (tr - q) / np.maximum(hi - q, 1e-9)); need.append(np.percentile(f, 95))
                    print('%-28s laid T0 %3d growth %3d, seed %d: reads %+.0f (sd %.0f), range holds %.3f of %d, clear of zero %.2f' % (k, *u, sd, q.mean(), q.std(), hit.mean(), len(x), ((lo > 0) | (hi < 0)).mean()))
                    if mode == 'cover': C['record'](READER % k.replace(' ', '-'), SELF, .95, 'T0 %d growth %d' % u, int(hit.sum()), len(x), sd, 'sound_lag_cover_out.txt', widths=list(hi - lo))
            new[k] = round(max(1., max(need)), 3)
        for u in TRUTH: q = np.array([y[1][4] for y in R if y[0][2:] == u]); print('full-trip slope when T0 %d, growth %d is laid: %+.0f (sd %.0f)' % (*u, q.mean(), q.std()))
        if mode == 'practice': json.dump(new, open(H + '/' + SET, 'w')); print('factors', new)
        else: print('standing: ' + ' | '.join('%s: %s' % (k, C['standing'](READER % k.replace(' ', '-'), SELF)[0]) for k in KEYS))
    else:
        C = {'__file__': H + '/h2/coverage.py', '__name__': 'x'}; exec(compile(open(H + '/h2/coverage.py').read(), 'coverage.py', 'exec'), C); wd = json.load(open(H + '/' + SET)); G = [load(c) for c in CH]; N = [night(c) for c in CH]
        for g in G: print('%-10s readout %.0f ns; %d untouched qubits, every one in; nearest reader at %s pitches; turn a readout, degrees: middle %+.2f, 5 to 95 in 100 %+.1f to %+.1f' % (g['c'], g['L'], len(g['d']), ', '.join('%.2f (%d)' % (x, k) for x, k in zip(*np.unique(g['d'].round(2), return_counts=True))), *np.degrees(np.percentile(line(g['z']['off', 'M'] * np.conj(g['z']['off', 'D']))[0], [50, 5, 95]))))
        ok = {k: C['proven'](READER % k.replace(' ', '-'), SELF) for k in KEYS}; bar = lambda k, q, lo, hi: '%-28s %+.0f [%+.0f, %+.0f]%s' % (k, q, q - wd[k] * (q - lo), q + wd[k] * (hi - q), '' if ok[k] else ' (not proven)')
        for sd in (23, 24):
            r = np.random.default_rng(sd); on, off = ([(*pieces(g['z'], g['n'], r, dd, 200), g['d'], g['L']) for g in G] for dd in ('on', 'off')); q, lo, hi = ranges(on, off, r, 2000); print('\n22 Oct, seed %d. T0 in ns, growth and full trip in ns a pitch' % sd)
            for i, k in enumerate(KEYS): print('  ' + bar(k, q[i], lo[i], hi[i]))
            for w, i in (('flips', 5), ('no flips', 8)): e = np.array([wd[KEYS[m]] * (hi[m] - lo[m]) / 3.92 for m in range(i, i + 3)]); v = q[i:i + 3]; m = (v / e ** 2).sum() / (1 / e ** 2).sum(); print('  do the three chips agree, %s: chi2 %.1f on 2' % (w, (((v - m) / e) ** 2).sum()))
            for i, c in enumerate(CH): e = [wd[KEYS[m]] * (hi[m] - lo[m]) / 3.92 for m in (5 + i, 8 + i)]; print('  do the two rulers agree on %s: apart by %+.0f, %.1f of their joint widths' % (c, q[5 + i] - q[8 + i], abs(q[5 + i] - q[8 + i]) / np.hypot(*e)))
            if sd == 23:
                for w, Q in (('flips', on), ('no flips', off)):
                    for g, x in zip(G, Q): f = [stack([tuple(np.delete(y, i) for y in x[:4]) + (x[4],)])[0][2] for i in range(117)]; m = x[3] < 1.1; print('  %-10s %-8s left out once each: full trip %+.0f (without q%d) to %+.0f (without q%d) | constant on the late side %d, early side %d; at 1 pitch %d and %d, farther %d and %d' % (g['c'], w, min(f), g['S'][int(np.argmin(f))], max(f), g['S'][int(np.argmax(f))], (x[0] * x[1] > 0).sum(), (x[0] * x[1] < 0).sum(), (x[0] * x[1] > 0)[m].sum(), (x[0] * x[1] < 0)[m].sum(), (x[0] * x[1] > 0)[~m].sum(), (x[0] * x[1] < 0)[~m].sum()))
        r = np.random.default_rng(23); print('\n21 Oct, no flips, N = 2, 4, 8, ns a pitch, not proven, never scored')
        for g in N: x = (*pieces(g['z'], g['n'], r, 'off', 200), g['d'], g['L']); b = [stack(cut([x], [r.integers(0, 117, 117)]))[0][2] for _ in range(1000)]; print('  %-10s full trip %+.0f [%+.0f, %+.0f]' % (g['c'], stack([x])[0][2], *np.percentile(b, [2.5, 97.5])))
        print('\nTHE COHERENCE COST, same form, ns a pitch, not proven, never scored (ln contrast; g lost a readout; the constant is what the line leaves at N = 0)')
        for g in G:
            for dd, w in (('on', 'flips'), ('off', 'no flips')): print('  %-10s %-8s middle g %+.4f, middle constant %+.4f | full trip %+.0f [%+.0f, %+.0f]' % (g['c'], w, *cost(g['z'], g['n'], r, dd, g['d'], g['L'])))
        print('\nSound at 8.4 km/s is 119 ns a mm. If a share h of the turn comes by sound, the full trip reads h x 119 x pitch in mm.'); print('ROWS: 351 on file = 351 used + 0 kept apart. LOOKS: 42 (11 numbers, 3 on 21 Oct, 6 on the coherence cost, 11 with a second seed, 11 in the first look)')
