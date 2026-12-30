# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

None
import json, os, sys
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS', 'MKL_NUM_THREADS'): os.environ[_k] = '1'
import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); mode = (sys.argv[1:] or ['read'])[0]; A = H + '/raw/ah46/'; COV = {'__file__': H + '/h2/coverage.py', '__name__': 'x'}; exec(open(H + '/h2/coverage.py').read(), COV)
D = {'__file__': H + '/ah46_data.py', '__name__': 'x'}; exec(compile(open(H + '/ah46_data.py').read(), 'd', 'exec'), D); LEG = D['legs'](); SET = H + '/ah46_ledger_set.json'; SELF = [H + '/ah46_ledger.py', H + '/ah46_data.py', SET]; OUT = 'ah46_ledger_cover_out.txt'; SIG = np.geomspace(.01, .4, 24); lg = np.log10; Q = (.5, .025, .975)
def lit(x, t, gap=10):
    a, v = x[0], lg(np.maximum(x[1], 1e-9)); k = x[1] > 0; a, v = a[k], v[k]; j = np.clip(np.searchsorted(a, t), 1, len(a) - 1); w = (t - a[j - 1]) / (a[j] - a[j - 1]); return np.where((a[j] - a[j - 1] <= gap) & (t >= a[0]) & (t <= a[-1]), v[j - 1] * (1 - w) + v[j] * w, np.nan)
KIN = lambda n: [m for m in LEG if m[:8] == n[:8] and (n.startswith('GX') or m[:14] == n[:14])]
def rise(n, band, own=False):
    out = []; G = [n] if own else KIN(n)
    for i, m in enumerate(G):
        d = LEG[m]
        if band not in d['x']: continue
        r = d['radio']; k = (r[0] >= d['up'][0]) & (r[0] <= d['up'][1]) & (r[3] == 0); x = lit(d['x'][band], r[0, k]); q = np.isfinite(x); out += [(a, lg(b), c / b / np.log(10), i, t) for a, b, c, t in zip(x[q], r[1, k][q], r[2, k][q], r[0, k][q])]
    return np.array(out).T, G.index(n)
def line(v, me, g, K, how='curve'):
    x0 = np.median(v[0]); out = []; long_ = np.ptp(v[4][v[3] == me]) > 60 and (v[3] == me).sum() > 40; rep = 12 if long_ else 1
    for _ in range(rep):
        w = v
        if long_: b = np.floor(v[4] / 5) + 1e6 * v[3]; w = v[:, [g.choice(np.where(b == c)[0]) for c in np.unique(b)]]
        I = sorted(set(w[3])); x = w[0] - x0; M = np.column_stack([np.ones(len(x)), x, x ** 2] + [(w[3] == i) * 1. for i in I]); P = np.diag([1e-6, 1e-6, 1. if how == 'curve' else 1e9] + [(.15 if how == 'curve' else 3.) ** -2] * len(I)); L, B, C = [], [], []
        for s in SIG: z = 1 / (w[2] ** 2 + s ** 2); F = (M.T * z) @ M + P; c = np.linalg.inv(F); b = c @ (M.T @ (z * w[1])); L.append(.5 * np.log(z).sum() - .5 * np.linalg.slogdet(F)[1] - .5 * (z * w[1] ** 2).sum() + .5 * b @ F @ b); B.append(b); C.append(c)
        L = np.array(L); p = np.exp(L - L.max()); p /= p.sum(); j = g.choice(len(SIG), K // rep, p=p); e = 3 + I.index(me)
        for i in j: q = g.multivariate_normal(B[i], C[i]); out.append((q[0] + q[e], q[1], q[2], SIG[i]))
    return np.array(out).T, x0
def on_line(ab, X): (l, m, c, _), x0 = ab; u = X - x0; return l[:, None] + m[:, None] * u + c[:, None] * u ** 2
def beat(d, t):
    if d['beat'] is None: return None
    return 86.4 * 10 ** np.interp(t, d['beat'][0], lg(d['beat'][1]))
T0 = {'GX 339-4 2010/11': (55593.3, 55594.7), 'MAXI J1820+070 2018': (58386.44, 58387.24), 'MAXI J1348-630 2019': (58597.5, 58603.2)}
def book(n, band, rt, ry, ab, wide=1., g=None, re=None):
    None
    d = LEG[n]; x = d['x'][band]; t1 = min(rt[rt <= d['down'][1]].max(), x[0][(x[0] <= d['down'][1])].max()); t = np.arange(d['down'][0] - 3.2, t1, .05); K = ab[0].shape[1]; X = lit(x, t, 15); X = np.interp(t, t[np.isfinite(X)], X[np.isfinite(X)]); lin = on_line(ab, X); due = 10 ** lin; f = beat(d, t); t0 = d['down'][0] * np.ones(K)
    if g is None: ro = np.interp(t, rt, ry) - lin; tc = np.array([t[np.argmax((r >= -1e-3) & (t >= a - 1e-6))] if ((r >= -1e-3) & (t >= a - 1e-6)).any() else t1 for r, a in zip(ro, t0)])
    else:
        t0 = g.uniform(*T0.get(n, (d['down'][0], d['down'][0] + .01)), K); Y = ry + g.normal(0, 1, (K, len(rt))) * np.hypot(re, ab[0][3][:, None]); at = on_line(ab, np.interp(rt, t, X)); rr = Y - at; ro = np.empty((K, len(t))); tc = np.empty(K)
        for k in range(K):
            back = np.where((rt >= t0[k]) & (rr[k] >= -2 * ab[0][3][k]))[0]; i = back[0] if len(back) else len(rt) - 1; low = np.interp(t, rt, Y[k]) - lin[k]
            if k % 2 and i > 0: tc[k] = g.uniform(rt[i - 1], rt[i]); u = t < tc[k]; low = np.where(t >= rt[i - 1], Y[k, i - 1] - lin[k], low); ro[k] = np.where(u, low, np.interp(t, rt[i:], rr[k, i:]))
            else: ro[k] = low; q = np.where((t >= t0[k]) & (low >= 0))[0]; tc[k] = min(t[q[0]] if len(q) else t1, rt[i])
    got = due * 10 ** ro; on = t >= t0[:, None]; pre = on & (t < tc[:, None]); post = on & ~pre; R = []
    for w in [np.ones(len(t))] + ([f] if f is not None else []): a = ((due - got) * pre * w).sum(1) * .05; b = ((got - due) * post * w).sum(1) * .05; A_ = (due * on * w).sum(1) * .05; R += [a, b, b / np.maximum(a, 1e-3 * A_), a / A_, a / (got * on * w).sum(1) / .05, (pre * w).sum(1) * .05, b / A_, 10 ** ((ro * post * w).sum(1) / np.maximum((post * w).sum(1), 1e-9))]
    R = np.array(R); m = np.median(R, 1, keepdims=True); return m + (R - m) * wide
BIG = {'GX 339-4 2010/11': '4 to 9 keV', 'MAXI J1820+070 2018': '1 to 10 keV (share of its top)', 'MAXI J1348-630 2019': '2 to 12 keV'}
def fall(n, off=None):
    d = LEG[n]; r = d['radio']; k = (r[0] >= d['down'][0] - 12) & (r[0] <= d['down'][1]); a, b, c = r[0, k], lg(r[1, k]), r[2, k] / r[1, k] / np.log(10)
    return (a, b, c) if off is None else (np.append(d['down'][0], a), np.append(off, b), np.append(.3, c))
def plants(n, w, f, seed, N, wides, K=240):
    band = BIG[n]; g = np.random.default_rng([seed, list(BIG).index(n), w, int(10 * f)]); v, me = rise(n, band); l_, x0 = line(v, me, g, 240); ab = np.median(l_, 1); cur = lambda X: ab[0] + ab[1] * (X - x0) + ab[2] * (X - x0) ** 2; rt, _, re = fall(n); d = LEG[n]; t0 = d['down'][0]; x = d['x'][band]; s = ab[3]
    def spring(t): X = lambda u: np.interp(u, x[0][x[1] > 0], lg(x[1][x[1] > 0])); now = 10 ** cur(X(t)); then = 10 ** cur(X(np.maximum(t - w, t0))); return np.where(t < t0 + w, .03 * now, now + f * (then - now))
    fine = np.arange(rt[0], rt[-1] + .01, .05); T = book(n, band, fine, lg(np.maximum(spring(fine), 1e-9)), (ab[:, None], x0))[:, 0]; Tb = T[[10, 11]] if len(T) > 8 else None; T = T[[2, 3]]; k = np.zeros((len(wides), 2), int); mid = []
    for _ in range(N):
        y = lg(np.maximum(spring(rt), 1e-9)) + g.normal(0, np.hypot(re, s)); u = v.copy(); u[1] = cur(v[0]) + np.array([0 if i == me else np.median((v[1] - cur(v[0]))[v[3] == i]) for i in v[3]]) + g.normal(0, np.hypot(v[2], s)); R = book(n, band, rt, y, line(u, me, g, K), 1., g, re); mid.append(np.median(R[[2, 3]], 1))
        for i, c in enumerate(wides): m = np.median(R, 1, keepdims=True); q = np.quantile((m + (R - m) * c)[[2, 3]], Q[1:], 1); k[i] += (q[0] <= T) & (T <= q[1])
    return k, T, np.median(mid, 0), Tb
NAME = lambda n: 'ah46-ledger-%s' % n.replace(' ', '-').replace('/', '-').replace('+', 'p'); CASE = [(w, f) for w in (4, 8, 12) for f in (1., .5, 0.)]; WIDE = (1, 1.3, 1.7, 2.2, 3, 4)
def one(a): return plants(*a)
def main():
    from concurrent.futures import ProcessPoolExecutor
    if mode == 'practice':
        S = {}; print('PLANTS: a hold of w days that gives back a share f. True and read (b)/(a), true and read held share (middle of 100)')
        with ProcessPoolExecutor(4) as ex:
            for n in BIG:
                P = list(ex.map(one, [(n, w, f, 46, 100, WIDE) for w, f in CASE])); K = np.min([p[0] for p in P], 0).min(1); ok = [c for c, k in zip(WIDE, K) if COV['verdict'](int(k), 100, .95) == 'PASS']; S[n] = ok[0] if ok else None
                for (w, f), p in zip(CASE, P): print('  %-22s hold %2d days, gives back %.1f: (b)/(a) true %.2f read %.2f | held share true %.3f read %.3f%s' % (n, w, f, p[1][0], p[2][0], p[1][1], p[2][1], '' if p[3] is None else ' | the same plant weighed by beats: (b)/(a) %.2f, held share %.3f' % tuple(p[3])))
                print('  %-22s lowest practice coverage by widening %s -> %s' % (n, ' '.join('x%g %.2f' % (c, k / 100) for c, k in zip(WIDE, K)), S[n]))
        json.dump(S, open(SET, 'w'), indent=1, sort_keys=True)
    if mode == 'cover':
        S = json.load(open(SET))
        with ProcessPoolExecutor(4) as ex:
            for n in BIG:
                if S[n] is None: print('  %-22s no widening passed practice: not proven' % n); continue
                cs = [('hold %d days, gives back %.1f, %s' % (w, f, q), w, f, i, s) for w, f in CASE for s in (3, 4) for i, q in enumerate(('returned over missing', 'held share'))]; COV['plan'](NAME(n), SELF, [(c[0], c[4]) for c in cs], OUT); jobs = [(w, f, s) for w, f in CASE for s in (3, 4)]; P = dict(zip(jobs, ex.map(one, [(n, w, f, s, 200, (S[n],)) for w, f, s in jobs]))); low = 1
                for lab, w, f, i, s in cs: k = int(P[(w, f, s)][0][0, i]); low = min(low, k / 200); COV['record'](NAME(n), SELF, .95, lab, k, 200, s, OUT)
                print('  %-22s x%g lowest %.3f of 0.95 over %d cells, %s' % (n, S[n], low, len(cs), 'proven' if COV['proven'](NAME(n), SELF) else 'NOT PROVEN'))
    if mode == 'read':
        S = json.load(open(SET)) if os.path.exists(SET) else {}; g = np.random.default_rng(5); q3 = lambda v, f='%.2f': ' '.join([f % np.median(v), '[' + f % np.quantile(v, .025) + ',', f % np.quantile(v, .975) + ']'])
        for n in LEG:
            d = LEG[n]; print('\n%s (radio in %s)' % (n, d['unit']))
            for band in d['x']:
                for how in ('curve', 'shared', 'own'):
                    v, me = rise(n, band, how == 'own')
                    if (v[3] == me).sum() < 2 or len(v[0]) < 5 or (how == 'own' and (v[3] == me).sum() < 4): continue
                    ab = line(v, me, g, 1200, how); main_ = band == BIG.get(n) and how == 'curve'; c = (S.get(n) or 1) if main_ else 1; ok = main_ and S.get(n) and COV['proven'](NAME(n), SELF); late = n in ('GX 339-4 2004/05', 'GX 339-4 2006/07')
                    rt, ry, re = fall(n)
                    if late: k0 = rt >= d['down'][0]; rt, ry, re = rt[k0], ry[k0], re[k0]; off = np.median(on_line(ab, lit(d['x'][band], np.array([d['down'][0]]), 15))) - 1.5; rt, ry, re = np.append(d['down'][0] - .01, rt), np.append(off, ry), np.append(.3, re)
                    R = book(n, band, rt, ry, ab, c, g, re); xf = lit(d['x'][band], rt[rt >= d['down'][0]], 15); low = v[0].min()
                    print('  %-30s %-6s slope %s bend %s scatter x%.2f; rises cover light from %.2f, the fall %.2f to %.2f%s' % (band, how, q3(ab[0][1]), q3(ab[0][2]), 10 ** np.median(ab[0][3]), low, np.nanmin(xf), np.nanmax(xf), '' if ok else ' (not proven)'))
                    print('      our days : back on the line after %s | missing %s of all due, returned %s of all due, returned/missing %s | then the radio runs x%s of the line | held share of all given %s' % (q3(R[5], '%.1f'), q3(R[3]), q3(R[6]), q3(R[2]), q3(R[7]), q3(R[4])))
                    if len(R) > 8: print('      own beats: back on the line after %s thousand | missing %s of all due, returned %s, returned/missing %s | x%s of the line | of all given %s' % (q3(R[13], '%.0f'), q3(R[11]), q3(R[14]), q3(R[10]), q3(R[15]), q3(R[12])))
if __name__ == '__main__': main()
