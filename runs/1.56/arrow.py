# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

None
import sys, os, re, glob, json, collections, hashlib, multiprocessing, numpy as np; from scipy.stats import t as student
H = os.path.dirname(os.path.abspath(__file__)) + '/'; sys.path[:0] = [os.path.expanduser('~/repo/DISCO/holes'), os.path.expanduser('~/repo/checks/tools')]; import shut_runs, true_looks, per_unit
F = os.path.expanduser('~/repo/parallax/out/qubit_fifth_run/data/fire/'); CATF = os.path.expanduser('~/repo/checks/layout_catalog.json'); LEAD_CHIPS = ('kingston', 'pittsburgh'); BESIDE = ('fez', 'aachen'); LOUD = {'kingston': 129, 'pittsburgh': 83}
def xy(q): r, m = divmod(q, 20); return (2 * r, m) if m < 16 else (2 * r + 1, (3 if r % 2 == 0 else 1) + 4 * (m - 16))
def runs(chip):
    cat = json.load(open(CATF))
    for p in sorted(glob.glob(F + 'ibm_%s/run*_results.npz' % chip), key=lambda p: int(re.search(r'run(\d+)', p)[1])):
        run = int(re.search(r'run(\d+)', p)[1])
        if shut_runs.why(p): yield run, None, None, 'shut, not opened'; continue
        z = np.load(p); rows = sorted(int(m[1]) for m in (re.fullmatch(r'S1(\d+)\|X__L1', k) for k in z.files) if m)
        if not rows: continue
        e = next((x for x in cat if 'ibm_' + chip in x['chips'] and run in x['runs']), None)
        if not e: yield run, None, None, 'S1 rows but no layout in the catalog'; continue
        true_looks.ours(chip, run); yield run, z, e, rows
def lit_records(chip, want_neighbors=False):
    None
    R, notes, AR = [], [], collections.defaultdict(list)
    for run, z, e, rows in runs(chip):
        if z is None: notes.append((run, rows)); continue
        lit = sorted(e['looked_at']); adj = collections.defaultdict(set); [(adj[a].add(b), adj[b].add(a)) for a, b in e['edges']]; f0, f1 = (z['%s__L1' % a] for a in ('F0', 'F1')); c = f0[:, lit].mean(0); d = f1[:, lit].mean(0) - c; sep = abs(d) / np.sqrt((abs(f0[:, lit] - c) ** 2).mean(0) / 2)
        nb = {w: sorted(adj[w] & set(lit)) for w in map(int, e['clock_to_witness']) if w not in lit}; nb = {w: v for w, v in nb.items() if v}
        up = lambda k: ((z[k][:, lit] - c) * np.conj(d)).real / abs(d) ** 2 > .5
        for N in sorted(int(m[1]) for m in (re.fullmatch(r'A(\d+)__L1', k) for k in z.files) if m):
            a = dict(N=N, lit=lit, up=np.stack([up('A%d__L%d' % (N, i)) for i in range(1, N + 2)]))
            if want_neighbors: ws = sorted(nb); g0 = f0[:, ws].mean(0); dd = f1[:, ws].mean(0) - g0; a['end'] = dict(zip(ws, (((z['A%d__L%d' % (N, N + 1)][:, ws] - g0) * np.conj(dd)).real / abs(dd) ** 2 > .5).T))
            AR[run].append(a)
        for N in rows:
            for ax in 'XY':
                b = np.stack([((z['S1%d|%s__L%d' % (N, ax, i)][:, lit] - c) * np.conj(d)).real / abs(d) ** 2 > .5 for i in range(1, N + 2)]); r = dict(run=run, set=e['name'], N=N, ax=ax, lit=lit, sep=sep, nb=nb, up=b)
                if want_neighbors:
                    ws = sorted(nb); g0 = f0[:, ws].mean(0); dd = f1[:, ws].mean(0) - g0; r['end'] = dict(zip(ws, (((z['S1%d|%s__L%d' % (N, ax, N + 1)][:, ws] - g0) * np.conj(dd)).real / abs(dd) ** 2 > .5).T)); r['nsep'] = dict(zip(ws, abs(dd) / np.sqrt((abs(f0[:, ws] - g0) ** 2).mean(0) / 2)))
                R.append(r)
    return R, notes, AR
def sort_falls(b):
    None
    N = len(b) - 1; up = b.cumprod(0).sum(0); back = np.array([b[u:, s].any() for s, u in enumerate(up)]); kind = np.where(up == N + 1, 0, np.where(back, 4, np.where(up == N, 2, np.where(up == 0, 3, 1))))

    left = np.where(kind == 0, 0., np.where(kind == 2, .25, np.where(kind == 3, N - .25, np.where(kind == 4, (~b[:-1]).sum(0), N - up)))); return kind, left
def miss_rate(R, chip_lit):
    None
    n, k = collections.Counter(), collections.Counter()
    for r in R:
        b = r['up']
        if len(b) < 3: continue
        mid = b[:-2] & b[2:]
        for i, q in enumerate(r['lit']): n[q] += int(mid[:, i].sum() if mid.ndim == 2 else mid[:, :, i].sum()); k[q] += int((mid[..., i] & ~b[1:-1][..., i]).sum())
    return {q: k[q] / max(n[q], 1) for q in n}
def units(R):
    None
    U, two = collections.defaultdict(list), collections.defaultdict(list)
    for i, r in enumerate(R):
        for w, qs in r['nb'].items(): (U if len(qs) == 1 else two)[(r['set'], w, tuple(qs))].append(i)
    return U, two
def design(R, idx, w, q, last_in):
    None
    lit = R[idx[0]]['lit']; near = [j for j in lit if j != q and np.hypot(*np.subtract(xy(j), xy(w))) <= 4.5]; G = []
    for n, i in enumerate(idx):
        r = R[i]; b = r['up']; a = r['lit'].index(q); kind, left = sort_falls(b[:, :, a]); S = b.shape[1]; t = np.linspace(-1, 1, S); oth = [(~b[:-1, :, r['lit'].index(j)]).sum(0) for j in near]; fell = np.isin(kind, (1, 2) if last_in else (1,)); ar = around(kind)
        keep = np.ones(S, bool); G.append((i, r['ax'], r['run'], r['N'], np.column_stack([left, fell * 1., (kind == 2) * (0. if last_in else 1.), (kind == 3) * 1., (kind == 4) * 1., *oth, ar]).astype(float), t, kind))
    return near, G
def around(kind): f = (kind > 0) * 1.; n = np.convolve(np.ones(len(f)), np.ones(41), 'same') - 1; a = (np.convolve(f, np.ones(41), 'same') - f) / n; return (a - a.mean()) / max(a.std(), 1e-6)
def resting(AR, runs, q, bit):
    None
    x = []
    for run in runs:
        for a in AR.get(run, []):
            k = sort_falls(a['up'][:, :, a['lit'].index(q)])[0]
            if (k == 1).sum() < 5: continue
            v = 2. * bit(a, k) - 1; m, n = v[k == 1], v[k == 0]; p = (v.mean() + 1) / 2; x.append((m.mean() - n.mean(), 4 * max(p * (1 - p), .005) * (1 / len(m) + 1 / len(n))))
    if not x: return np.nan, np.nan
    d, var = np.array(x).T; return (d / var).sum() / (1 / var).sum(), (1 / var).sum() ** -.5
def fit(G, bits, half=None, only=False):
    None
    rows = sorted({(g[2], g[3]) for g in G}); at = {k: n for n, k in enumerate(rows)}; X, T, I, Yax, V, K, SH = [], [], [], [], [], [], []
    for g, v in zip(G, bits):
        s = np.arange(len(v)); m = np.ones(len(v), bool) if half is None else s % 2 == half; m = m & (g[6] == 1) if only else m; X.append(g[4][m]); T.append(g[5][m]); I.append(np.full(m.sum(), at[g[2], g[3]])); Yax.append(np.full(m.sum(), g[1] == 'Y')); V.append(2. * v[m] - 1); K.append(g[6][m])
    X, T, I, Yax, V, K = (np.concatenate(a) for a in (X, T, I, Yax, V, K)); n, nx = len(rows), X.shape[1]; Z = np.column_stack([X[:, 0]] + [(K == k) * 1. for k in (1, 2, 3, 4)]); p = nx + 6; down = np.isin(K, (1, 3)) * 1.; use = np.concatenate([X.any(0), Z.any(0), [down.any()]]); A, ph = np.zeros(n), np.zeros(n)
    for k in range(n): m = (I == k) & ((K == 0) | only); zx, zy = V[m & ~Yax].mean() if (m & ~Yax).any() else 0., -V[m & Yax].mean() if (m & Yax).any() else 0.; A[k], ph[k] = max(np.hypot(zx, zy), .05), np.arctan2(zy, zx)
    th = np.concatenate([A, ph, np.zeros(2 * n), np.zeros(p)]); ridge = np.concatenate([np.full(n, 1e-6), np.full(n, 1e-6), np.full(2 * n, 25.), np.where(use, 1e-6, 1e6)]); ridge[4 * n + nx:4 * n + p - 1] = np.where(use[nx:-1], 1., 1e6); settled = False
    for it in range(60):
        A, ph, d1, d2, be = th[:n], th[n:2 * n], th[2 * n:3 * n], th[3 * n:4 * n], th[4 * n:]; q2 = T * T - 1 / 3; a = ph[I] + d1[I] * T + d2[I] * q2 + X @ be[:nx]; h = np.exp(np.clip(Z @ be[nx:-1], -3, .7)); c, s = np.cos(a), np.sin(a); m0 = np.where(Yax, -A[I] * s, A[I] * c) * h; da = np.where(Yax, -A[I] * c, -A[I] * s) * h; dA = np.where(Yax, -s, c) * h; e = V - m0 - be[-1] * down
        M = np.zeros((4 * n + p, 4 * n + p)); B = [dA, da, da * T, da * q2]; XD = np.column_stack([X * da[:, None], Z * m0[:, None], down])
        for i in range(4):
            for j in range(4): M[i * n + np.arange(n), j * n + np.arange(n)] = np.bincount(I, B[i] * B[j], n)
            for j in range(p): M[i * n:(i + 1) * n, 4 * n + j] = M[4 * n + j, i * n:(i + 1) * n] = np.bincount(I, B[i] * XD[:, j], n)
        Xd = XD; M[4 * n:, 4 * n:] = Xd.T @ Xd; g = np.concatenate([np.bincount(I, b * e, n) for b in B] + [Xd.T @ e]); M[np.diag_indices(len(M))] += ridge; st = np.linalg.solve(M, g - ridge * np.where(ridge > 1e-5, th, 0)); st[n:] = np.clip(st[n:], -.5, .5); th = th + st; th[:n] = np.clip(th[:n], .02, 1.2)

        if abs(st[4 * n:][use]).max() < 2e-5: settled = True; break
    C = np.linalg.inv(M) * (e @ e) / max(len(e) - 4 * n - p, 1); b = slice(4 * n, 4 * n + 2); return np.degrees(be), np.degrees(np.sqrt(np.diag(C)[4 * n:])), np.degrees(np.degrees(C[b, b])), settled, (rows, th[:n], th[n:2 * n], th[2 * n:3 * n], th[3 * n:4 * n])
def alone(G, bits, base, last_in, half=None):
    None
    rows, A0, p0, d1, d2 = base; at = {k: n for n, k in enumerate(rows)}; P = []
    for g, v in zip(G, bits):
        s = np.arange(len(v)); m = np.isin(g[6], (1, 2) if last_in else (1,)) & (True if half is None else s % 2 == half); k = at[g[2], g[3]]; left = g[4][:, 0] if last_in else np.where(g[6] == 2, 0, g[4][:, 0]); t = g[5][m]; mm = g[3] - left[m]
        P.append((np.full(m.sum(), k), np.full(m.sum(), g[1] == 'Y'), 2. * v[m] - 1, p0[k] + d1[k] * t + d2[k] * (t * t - 1 / 3), np.full(m.sum(), A0[k]), np.column_stack([left[m], np.maximum(4 - mm, 0) / 3, np.ones(m.sum()), g[4][m][:, 5:]])))
    I, Yax, V, ph, A, X = (np.concatenate(z) for z in zip(*P)); n, p = len(rows), X.shape[1] + 1; use = np.append(X.any(0), True); th = np.zeros(n + p); ridge = np.concatenate([np.full(n, 25.), np.where(use, 1e-6, 1e6)]); ridge[n:n + 2] = 5.; ok = False
    cost = lambda th: (lambda a: ((V - np.where(Yax, -A * np.sin(a), A * np.cos(a)) - th[-1]) ** 2).sum())(ph + th[I] + X @ th[n:-1]) + (np.where(ridge > 1e-5, ridge, 0) * th * th).sum(); now = cost(th)
    for it in range(60):
        a = ph + th[I] + X @ th[n:-1]; c, s = np.cos(a), np.sin(a); da = np.where(Yax, -A * c, -A * s); e = V - np.where(Yax, -A * s, A * c) - th[-1]; J = np.column_stack([X * da[:, None], np.ones(len(V))]); M = np.zeros((n + p, n + p)); M[np.arange(n), np.arange(n)] = np.bincount(I, da * da, n)
        for j in range(p): M[:n, n + j] = M[n + j, :n] = np.bincount(I, da * J[:, j], n)
        M[n:, n:] = J.T @ J; g = np.concatenate([np.bincount(I, da * e, n), J.T @ e]) - ridge * np.where(ridge > 1e-5, th, 0); M[np.diag_indices(n + p)] += ridge; st = np.clip(np.linalg.solve(M, g), -.3, .3); f = next((f for f in .5 ** np.arange(12) if cost(th + f * st) <= now), 0.); th = th + f * st; was, now = now, cost(th)
        if f == 0 or abs(f * st[n:]).max() < 2e-5 or was - now < 1e-7: ok = True; break
    C = np.linalg.inv(M) * (e @ e) / max(len(e) - p, 1); f = np.diag([1., -1.]); return np.degrees(th[n:n + 2]) * [1, -1], np.degrees(np.sqrt(np.diag(C)[n:n + 2])), f @ np.degrees(np.degrees(C[n:n + 2, n:n + 2])) @ f, ok, th[-1]
def read_unit(R, idx, w, q, bits, rest0):
    near, G = design(R, idx, w, q, False); full = fit(G, bits); out = {}
    for li in (False, True):
        a, h = alone(G, bits, full[4], li), [alone(G, bits, full[4], li, k) for k in (0, 1)]
        ct = np.radians(full[0][-1]) - rest0[0]; ct_se = np.hypot(np.radians(full[1][-1]), rest0[1])
        out[li] = dict(w=w, q=q, contrast=ct, contrast_se=ct_se, true_cut=np.radians(full[0][-5]) - ct, true_cut_se=np.hypot(np.radians(full[1][-5]), ct_se), slope=a[0][0], gap=a[0][1], se=a[1], sA=h[0][0][0], gA=h[0][0][1], sB=h[1][0][0], gB=h[1][0][1], vA=h[0][2], vB=h[1][2], step=full[0][1], step_se=full[1][1], line=full[0][0], cut=np.radians(full[0][-5]), cut_se=np.radians(full[1][-5]), last_step=full[0][2], last_step_se=full[1][2], last_cut=np.radians(full[0][-4]), last_cut_se=np.radians(full[1][-4]), lean=np.radians(full[0][-1]), n=np.bincount(np.concatenate([g[6] for g in G]), minlength=5), others=near, ok=full[3] and a[3] and h[0][3] and h[1][3])
    return out
def lead(U, g, draws=1000):
    None
    if len(U) < 3: return None
    a = np.array([[u['sA'], u['gA'], u['sB'], u['gB'], u['se'][1]] for u in U]); wt = 1 / np.maximum(a[:, 4], .5) ** 2 / (1 + (np.array([u['se'][0] for u in U]) / .5) ** 2); L = lambda a, k: (k * wt * (a[:, 0] * a[:, 3] + a[:, 2] * a[:, 1])).sum() / max((k * wt * 2 * a[:, 0] * a[:, 2]).sum(), 1e-9); S = lambda a, k: (k * wt * a[:, 0] * a[:, 2]).sum(); one = np.ones(len(a)); nm = sorted({u['w'] for u in U}); at = [np.array([u['w'] == n for u in U]) for n in nm]; byn, bys, sl = [], [], []
    ch = [(np.linalg.cholesky(u['vA'] + 1e-9 * np.eye(2)), np.linalg.cholesky(u['vB'] + 1e-9 * np.eye(2))) for u in U]
    for _ in range(draws):
        k = np.zeros(len(a)); [k.__iadd__(at[i]) for i in g.integers(0, len(nm), len(nm))]; byn.append(L(a, k)); b = a.copy()
        for i, (ca, cb) in enumerate(ch): b[i, :2] += ca @ g.normal(size=2); b[i, 2:4] += cb @ g.normal(size=2)
        bys.append(L(b, one)); sl.append(S(b, one))
    lo, hi = min(np.percentile(byn, 2.5), np.percentile(bys, 2.5)), max(np.percentile(byn, 97.5), np.percentile(bys, 97.5)); return dict(L=L(a, one), lo=lo, hi=hi, line=S(a, one) / max(np.std(sl), 1e-9), names=len(nm), up=sum(u['gap'] * u['slope'] > 0 for u in U), units=len(U))
def cut(U, g, draws=1000):
    None
    nm = sorted({u['w'] for u in U}); at = [[i for i, u in enumerate(U) if u['w'] == n] for n in nm]; t, ts, l, ls = (np.array([u[k] for u in U]) for k in ('step', 'step_se', 'true_cut', 'true_cut_se')); has = np.isfinite(l) & np.isfinite(ls); l, ls = np.where(has, l, 0), np.where(has, ls, 1e3); wt, wl = 1 / np.maximum(ts, .5) ** 4, 1 / np.maximum(ls, .005) ** 2; f = lambda i: (wt[i] * (t[i] ** 2 - ts[i] ** 2)).sum() / wt[i].sum(); h = lambda i: (wl[i] * l[i]).sum() / wl[i].sum(); al = np.arange(len(U)); D = np.array([(f(i), h(i)) for i in (np.concatenate([at[j] for j in g.integers(0, len(nm), len(nm))]).astype(int) for _ in range(draws))]); lo, hi = np.percentile(D, [.5, 99.5], axis=0); less = np.array([h(np.array([i for i in al if i not in at[j]])) for j in range(len(nm))]); wide = student.ppf(.995, max(len({u['w'] for u, y in zip(U, has) if y}) - 1, 1)) * np.sqrt((len(nm) - 1) / len(nm) * ((less - less.mean()) ** 2).sum()); lo[1], hi[1] = min(lo[1], h(al) - wide), max(hi[1], h(al) + wide); q = lambda x: np.sign(x) * np.sqrt(abs(x))
    return dict(turn=q(f(al)), tlo=q(lo[0]), thi=q(hi[0]), length=h(al), llo=lo[1], lhi=hi[1], word=('A CUT IN TURN' if lo[0] > 0 else '') + (' AND IN LENGTH' if lo[0] > 0 and (lo[1] > 0 or hi[1] < 0) else 'A CUT IN LENGTH' if lo[1] > 0 or hi[1] < 0 else '') or 'NO CUT SEEN')
def chip_cut(U, loud, g):
    None
    a = cut(U, g); b = cut([u for u in U if u['q'] != loud and loud not in u['others']], g) if loud else a; a['without'] = b; a['word'] = a['word'] if a['word'] == b['word'] else "CAN'T TELL, the loud light decides"; return a
def word(x):
    if x is None: return "CAN'T TELL, too few names"
    if x['line'] < 3: return "CAN'T TELL, the line itself isn't seen"
    return 'TOWARD A LEAD' if x['lo'] > 0 else 'NO 4-PULSE LEAD' if x['hi'] < 3 and x['lo'] > -3 else "CAN'T TELL"
def chip_word(U_in, U_out, loud, g):
    None
    w = {}
    for lab, U in (('last-pulse falls out', U_out), ('last-pulse falls in', U_in)):
        for l2, V in (('every name', U), ('without q%s' % loud, [u for u in U if u['q'] != loud and loud not in u['others']])):
            if loud is None and l2 != 'every name': continue
            x = lead(V, g); w[lab + ', ' + l2] = (word(x), x)
    s = {v[0] for v in w.values()}; return (s.pop() if len(s) == 1 else "CAN'T TELL, the ways differ"), w
RULED = "CAN'T TELL, a cut in length could make it"
def after_rule(lead_word, cut_word):
    None
    return RULED if lead_word == 'TOWARD A LEAD' and cut_word == 'A CUT IN LENGTH' else lead_word
WORLDS = ('LINE', 'LINE, SMALL PULL', 'NO PULL', 'WANDERS', 'WANDERS WITH THE FALLS', 'END READING LEANS', 'OTHERS PULL TOO', 'FALL SEEN HALF A PULSE LATE', 'MARKED FROM THE START', 'FIXED STEP', 'CUT LENGTH', 'CONTRAST SHIFT', 'LEAD 1', 'LEAD 2', 'LEAD 4', 'LEAD 8', 'WANDERS WITH THE FALLS AROUND IT', 'CUT LENGTH AND LEAD 4', 'FIXED STEP AND CUT LENGTH', 'WANDERS WITH THE FALLS AND CUT LENGTH', 'MARKED FROM THE START AND CUT LENGTH')
BOTH = 'CUT LENGTH AND LEAD 4'; STEPCUT = 'FIXED STEP AND CUT LENGTH'; LATER = WORLDS[WORLDS.index(BOTH):]; PAIRS = [(k, c) for k in ('CUT LENGTH', 'LEAD 2', 'LEAD 4', 'LEAD 8') for c in ('kingston', 'pittsburgh')] + [('FALL SEEN HALF A PULSE LATE', 'kingston')] + [(BOTH, c) for c in ('kingston', 'pittsburgh', 'fez', 'aachen')] + [(STEPCUT, c) for c in ('kingston', 'pittsburgh', 'fez', 'aachen')] + [(k, 'kingston') for k in LATER[2:]]
START = json.load(open(H + 'start_angles.json')) if os.path.exists(H + 'start_angles.json') else {}; WAY = ['real', 'every row']; SHORT_ROW = .1
def bunched(chip, R, idx, w):
    None
    v = np.array([START[chip][k] for k in sorted({'%d,%d,%d' % (R[i]['run'], R[i]['N'], w) for i in idx})]); return abs(np.exp(1j * np.radians(v[:, 0])).mean()), np.median(v[:, 1])
def made_bits(kind, R, idx, w, q, near, G, miss, g, pull, chip=None):
    out = []; L = float(kind.split('LEAD ')[1][0]) if 'LEAD' in kind else 0.; base = {}; mark = g.normal(0, 8) if 'MARKED' in kind else 0.; tau, b = g.uniform(60, 160), g.uniform(1, 1.6); op = {j: .5 * pull[j, w] for j in near}
    for gr in G:
        i, ax, run, N, X, t, kd = gr; S = len(t); ph = base.setdefault((run, N), (g.uniform(0, 360), g.normal(0, 25), g.normal(0, 15))); at, long = (ph[0], .92 * np.exp(-(N * 2.2 / tau) ** b)) if WAY[0] == 'random' else (START[chip]['%d,%d,%d' % (run, N, w)][0], min(START[chip]['%d,%d,%d' % (run, N, w)][1], .98)); true = X[:, 0] + np.where(kd == 1, g.uniform(-.5, .5, S), 0) + (.5 if 'HALF' in kind else 0) * (kd == 1); fell = np.isin(kd, (1, 2, 3)); mis = (kd == 2) & (g.random(S) < min(1., miss[q] * S * .7 / max((kd == 2).sum(), 1))); true = np.where(mis, 0., true); real = fell & ~mis
        ahead = np.where(real, np.minimum(L, np.maximum(N - true, 0)), 0.); hz = max((kd == 1).mean() / max(N, 1), 1e-4); fut = g.exponential(1 / hz, S); ahead = np.where((kd == 0) | mis, np.maximum(L - fut, 0), ahead); a = at + pull[q, w] * (true + ahead) + mark * real + (4 * pull[q, w] * real if 'FIXED' in kind else 0)
        if 'OTHERS' in kind: a = a + X[:, 5:5 + len(near)] @ np.array([op[j] for j in near]) if near else a
        if 'WANDERS' in kind: a = a + ph[1] * t + ph[2] * np.sin(5 * t + ph[0])
        if 'WITH' in kind: f = np.convolve((kd > 0) * 1., np.ones(41) / 41, 'same') - ((kd > 0) / 41 if 'AROUND' in kind else 0); a = a + 60 * (f - f.mean()) / max(f.std(), 1e-6) / 3
        A = long * np.where(real & ('CUT LENGTH' in kind), .9, 1.); mu = A * np.where(ax == 'Y', -np.sin(np.radians(a)), np.cos(np.radians(a))); pr = (1 + mu) / 2
        if 'LEANS' in kind: pr = pr + .03 * ((kd == 0) | mis | (kd == 4))
        if 'CONTRAST' in kind: pr = np.where(real, .5 + .94 * (pr - .5), pr)
        out.append(g.random(S) < pr)
    return out
def once(a):
    kind, chip, i = a; R, U, miss, AR = STORE[chip]; g = np.random.default_rng([43, i, WORLDS.index(kind), len(chip)]); size = 0. if kind == 'NO PULL' else .6 if 'SMALL' in kind else 1.7; pull = {}
    for r in R:
        for w in r['nb']:
            for q in r['lit']: pull.setdefault((q, w), size * g.lognormal(0, .5) * (1 if g.random() < .8 else -1))
    O = {True: [], False: []}
    for (s, w, qs), idx in U.items():
        if WAY[1] != 'every row': idx = [i for i in idx if START[chip]['%d,%d,%d' % (R[i]['run'], R[i]['N'], w)][1] >= SHORT_ROW]
        if len({R[i]['run'] * 100 + R[i]['N'] for i in idx}) < 3: GONE.add((chip, w, qs[0])); continue
        q = qs[0]; near, G = design(R, idx, w, q, False); rest0 = resting(AR, sorted({R[i]['run'] for i in idx}), q, lambda a, k: g.random(len(k)) < .02 + (.03 if 'CONTRAST' in kind else -.0) * (k == 1) + (.03 if 'LEANS' in kind else 0) * (k != 1)); u = read_unit(R, idx, w, q, made_bits(kind, R, idx, w, q, near, G, miss, g, pull, chip), rest0); [O[li].append(u[li]) for li in O]
    f, ways = chip_word(O[True], O[False], LOUD.get(chip), g); x = ways['last-pulse falls out, every name'][1]; y = ways['last-pulse falls in, every name'][1]; V = O[False]; k = np.array([1 / max(u['step_se'], .5) ** 2 for u in V]); st = (k * [u['step'] * u['line'] for u in V]).sum() / max((k * [u['line'] ** 2 for u in V]).sum(), 1e-9)
    wild = max(abs(x['lo']), abs(x['hi'])) > 100 if x['line'] >= 3 else False
    if x['line'] < 3: x = dict(x, L=np.nan, lo=np.nan, hi=np.nan)
    return f, x['L'], x['lo'], x['hi'], x['line'], y['L'] if y['line'] >= 3 else np.nan, sum(not u['ok'] for u in V), st, chip_cut(V, LOUD.get(chip), g), wild
STORE = {}; GONE = set()
def load_store(chips):
    for c in chips: R, notes, AR = lit_records(c); U, two = units(R); STORE[c] = (R, U, miss_rate(R, None), AR); yield c, notes, two
def count():
    print('COUNTS ONLY: the lit qubits\' own reads. No neighbor is read.')
    for c, notes, two in load_store(LEAD_CHIPS + BESIDE):
        R, U, miss, AR = STORE[c]; print('\n===== %s: %d rows from runs %s | %s' % (c, len(R), sorted({r['run'] for r in R}), '; '.join('%s %s' % n for n in notes) or 'nothing left shut or unplaced')); st = collections.defaultdict(list); [st[q].append(r['up'][0][:, i].mean()) for r in R for i, q in enumerate(r['lit'])]
        print('  start state, share up at the first read, by lit name: ' + ', '.join('q%d %.2f' % (q, np.mean(v)) for q, v in sorted(st.items())))
        print('  each light\'s own miss rate (a lone 0 between two 1s): ' + ', '.join('q%d %.4f' % x for x in sorted(miss.items()))); weak = sorted({(q, round(float(r['sep'][i]), 1)) for r in R for i, q in enumerate(r['lit']) if r['sep'][i] < 3}); print('  lit qubits whose 0 and 1 sit under 3 sigma apart: ' + (', '.join('q%d %.1f' % x for x in weak) or 'none'))
        for (s, w, qs), idx in sorted(U.items(), key=lambda x: (x[0][1], x[0][0])): near, G = design(R, idx, w, qs[0], False); k = np.bincount(np.concatenate([g[6] for g in G]), minlength=5); print('  q%d beside q%d, %s, %d rows, longest %d pulses: never fell %d, fell and stayed down %d, down only at the very end %d, down from the first read %d, came back %d | others in reach %s' % (w, qs[0], s, len(idx) // 2, max(R[i]['N'] for i in idx), *k, near))
        print('  beside TWO lit qubits, kept apart: ' + (', '.join('q%d by %s' % (w, '+'.join('q%d' % q for q in qs)) for (s, w, qs) in sorted(two, key=lambda x: x[1])) or 'none'))
def made(reps):
    if WAY[0] == 'real':
        print('REAL LENGTHS THE MADE SHOTS START FROM. Over .98 is held at .98 (over 1 is scatter in the reads). Under .1 an arrow is so short that its angle is close to a guess and its length reads a bit long; %s' % ('every one stays in' if WAY[1] == 'every row' else 'THIS TABLE LEAVES THEM OUT, to stand beside the one with every row in'))
        for c, T in START.items(): v = np.array([x[1] for x in T.values()]); print('  %s: %d rows, over .98 %d (over 1: %d), under .1 %d: %s' % (c, len(v), (v > .98).sum(), (v > 1).sum(), (v < SHORT_ROW).sum(), ', '.join('q%d %d' % x for x in sorted(collections.Counter(int(k.split(',')[2]) for k, x in T.items() if x[1] < SHORT_ROW).items())) or 'none'))
    print('MADE NEIGHBORS ON THE REAL FALLS. The lit qubits\' reads are real, every neighbor\'s bit is made up. %d made chips a line. Starting angles: %s' % (reps, 'random, one length for all' if WAY[0] == 'random' else 'the real ones, with the real lengths'))
    for c, notes, two in load_store(LEAD_CHIPS + BESIDE): print('  %s: %d neighbors beside one lit qubit, %d units' % (c, len({k[1] for k in STORE[c][1]}), len(STORE[c][1])))
    J = [(k, c) for k in WORLDS for c in LEAD_CHIPS + BESIDE if k not in LATER and (WAY[1] == 'every row' or k in ('LINE', 'FIXED STEP', 'CUT LENGTH', 'LEAD 4') and c != 'aachen')]
    if PAIR[0]: J = PAIRS; print('BOTH WORDS, CHIP BY CHIP, and the lead rule. The first part of each line is the line in made_real_out.txt, made again')
    with multiprocessing.get_context('fork').Pool(4) as pool:
        for n, z in enumerate(pool.imap(run_line, [(k, c, reps) for k, c in J])): print(z, flush=True)
PAIR = [False]
def pairs_part(z):
    None
    n = collections.Counter((x[0], x[8]['word']) for x in z); r = collections.Counter(after_rule(*p) for p in n.elements()); took = [x[1] for x in z if after_rule(x[0], x[8]['word']) == RULED]
    return ' || BOTH WORDS: ' + '; '.join('%s + %s %d' % (*p, v) for p, v in n.most_common()) + ' || AFTER THE RULE: ' + '; '.join('%s %d' % x for x in r.most_common()) + ' || SHORT where the rule took the word: ' + (' '.join('%+.2f' % v for v in sorted(took)) or 'none') + ' || SHORT on the chips still TOWARD A LEAD: ' + (' '.join('%+.2f' % v for v in sorted(x[1] for x in z if after_rule(x[0], x[8]['word']) == 'TOWARD A LEAD')) or 'none')
def run_line(a):
    k, c, reps = a; z = [once((k, c, i)) for i in range(reps)]; W = collections.Counter(x[0] for x in z); f = lambda j: np.nanpercentile([x[j] for x in z] if np.isfinite([x[j] for x in z]).any() else [0.], [16, 50, 84]); return '%-28s %-10s | %s | SHORT %+.2f (%+.2f to %+.2f), last falls in %+.2f | range low %+.2f high %+.2f | line %.1f | fits not settled %d | the step beside, in pulses %+.2f' % (k, c, ', '.join('%s %d' % x for x in W.most_common()), *(f(1)[[1, 0, 2]]), f(5)[1], f(2)[1], f(3)[1], f(4)[1], sum(x[6] for x in z), np.median([x[7] for x in z])) + ' | SHORT ranges past 100 pulses %d of %d with a line' % (sum(x[9] for x in z), sum(x[4] >= 3 for x in z)) + ' | CUT: ' + ', '.join('%s %d' % x for x in collections.Counter(x[8]['word'] for x in z).most_common()) + ', turn %.1f degrees, length %+.3f' % (np.median([x[8]['turn'] for x in z]), np.median([x[8]['length'] for x in z])) + (pairs_part(z) if PAIR[0] else '')
FILES = [(f, H + f) for f in ('ARROW_PLAN.md', 'arrow.py', 'start_angles.json', 'made_real_out.txt', 'made_pairs_out.txt')] + [('layout_catalog.json', CATF), ('true_looks.py', true_looks.__file__), ('shut_runs.py', shut_runs.__file__), ('per_unit.py', per_unit.__file__)]
def seen_here(chip):
    None
    if not os.path.exists(H + 'made_real_out.txt'): return 'the made table is not here yet'
    T = {m[1]: m[2] for m in (re.match(r'(.+?)\s+%s\s*\| (.+)' % chip, l) for l in open(H + 'made_real_out.txt')) if m}; n = lambda k, w: sum(int(x) for x in re.findall(re.escape(w) + r' (\d+)', T[k])) if k in T else 'not run'
    two = lambda k, w: n(k, w) + n(k, 'A CUT IN TURN AND IN LENGTH') if k in T else 'not run'; return 'of 80 made chips each: a step in turn found on %s, a tenth off the length on %s, a 4-pulse lead on %s' % (two('FIXED STEP', 'A CUT IN TURN'), two('CUT LENGTH', 'A CUT IN LENGTH'), n('LEAD 4', 'TOWARD A LEAD')) + '. With nothing planted: a step in turn on %s, a cut in length on %s, a lead on %s' % (two('LINE', 'A CUT IN TURN'), two('LINE', 'A CUT IN LENGTH'), n('LINE', 'TOWARD A LEAD'))
def seen_rule(chip):
    None
    if not os.path.exists(H + 'made_pairs_out.txt'): return 'the pairs table is not here yet'
    T = {m[1]: m[2] for m in (re.match(r'(.+?)\s+%s\s*\| .+ \|\| AFTER THE RULE: (.+?) \|\|' % chip, l) for l in open(H + 'made_pairs_out.txt')) if m}; n = lambda k, w: 'not run' if k not in T else sum(int(x) for x in re.findall(re.escape(w) + r' (\d+)', T[k]))
    return 'after the rule, TOWARD A LEAD on: a 4-pulse lead %s, a cut in length with no lead %s, both together %s (the rule took %s)' % (n('LEAD 4', 'TOWARD A LEAD'), n('CUT LENGTH', 'TOWARD A LEAD'), n(BOTH, 'TOWARD A LEAD'), n(BOTH, RULED))
def beside_lead(chip, lead_word, cut_word):
    None
    if lead_word != 'TOWARD A LEAD' or cut_word not in ('A CUT IN TURN AND IN LENGTH', "CAN'T TELL, the loud light decides"): return ''
    T = {m[1]: m[2] for m in (re.match(r'(.+?)\s+%s\s*\| (.+)' % chip, l) for l in open(H + 'made_pairs_out.txt')) if m} if os.path.exists(H + 'made_pairs_out.txt') else {}; out = []
    for k, lab in ((STEPCUT, 'a step and a cut with no lead'), (BOTH, 'a cut with a real lead of 4')):
        if k not in T: out.append(lab + ': not run'); continue
        v = [float(x) for x in re.search(r'SHORT on the chips still TOWARD A LEAD: (.+)', T[k])[1].split() if x != 'none']; out.append('%s give this lead word on %d of 80 made chips, SHORT there %s' % (lab, len(v), '%+.2f to %+.2f, middle %+.2f' % (min(v), max(v), np.median(v)) if v else 'none'))
    return ' BESIDE THE LEAD WORD: ' + '; '.join(out)
def locks(): return {f: hashlib.sha256(open(p, 'rb').read()).hexdigest()[:16] for f, p in FILES}
def show(made_kind=None):
    None
    for chip in LEAD_CHIPS + BESIDE:
        R, notes, AR = lit_records(chip, want_neighbors=made_kind is None); U, two = units(R); miss = miss_rate(R, None); g = np.random.default_rng([43, len(chip)]); pull = {(q, w): 1.7 * g.lognormal(0, .5) for r in R for w in r['nb'] for q in r['lit']} if made_kind else None; O = {True: [], False: []}; aside = []
        print('\n===== %s%s: runs %s%s' % (chip, ', LEADS' if chip in LEAD_CHIPS else ', beside', sorted({r['run'] for r in R}), ''.join(' | %s %s' % n for n in notes)))
        for vote, V in ((True, U), (False, two)):
            for (st, w, qs), idx in sorted(V.items(), key=lambda x: (x[0][1], x[0][0])):
                for q in qs:
                    near, G = design(R, idx, w, q, False); runs_ = sorted({R[i]['run'] for i in idx})
                    if made_kind: bits = made_bits(made_kind, R, idx, w, q, near, G, miss, g, pull, chip); r0 = resting(AR, runs_, q, lambda a, k: g.random(len(k)) < .02)
                    else: bits = [R[i]['end'][w] for i in idx]; r0 = resting(AR, runs_, q, lambda a, k: a['end'][w])
                    u = read_unit(R, idx, w, q, bits, r0); raw = fit([(*x[:4], np.column_stack([0 * x[4][:, 0], x[4][:, 1:]]), *x[5:]) for x in G], bits); lab = 'q%d by q%d, %s' % (w, q, st.split('_')[0]); sepn = min(R[i]['nsep'][w] for i in idx) if made_kind is None else np.nan
                    for li in O: u[li].update(lab=lab, sep=sepn, set=st, raw=raw[0][1], raw_se=raw[1][1], raw_len=np.radians(raw[0][-5]), raw_len_se=np.radians(raw[1][-5]), bunch=bunched(chip, R, idx, w))
                    if vote: [O[li].append(u[li]) for li in O]
                    else: aside.append(u[False])
        def rows(L):
            for u in L: print('  %-26s stayed %6d fell %5d last pulse only %5d | FALLEN ALONE: line %+6.2f +- %.2f | FELL AGAINST STAYED: turn %+6.1f +- %4.1f, length %+.3f +- %.3f | THE CUT, holding off: turn %+6.1f +- %4.1f, length %+.3f +- %.3f, readout off %+.3f +- %.3f | LAST PULSE ONLY, no vote: turn %+6.1f +- %4.1f, length %+.3f +- %.3f | holding, degrees a pulse %+.2f | light misses %.4f | others in reach %s | start angles bunched %.2f, middle length %.2f%s' % (u['lab'], u['n'][0], u['n'][1], u['n'][2], u['slope'], u['se'][0], u['raw'], u['raw_se'], u['raw_len'], u['raw_len_se'], u['step'], u['step_se'], u['cut'], u['cut_se'], u['true_cut'], u['true_cut_se'], u['last_step'], u['last_step_se'], u['last_cut'], u['last_cut_se'], u['line'], miss[u['q']], ' '.join('q%d' % j for j in u['others']) or 'none', *u['bunch'], '' if u['ok'] else ' | THE FIT DID NOT SETTLE'))
        print(' BY NAME, neighbor by its light. Turns in degrees, lengths in ln, + means the neighbor kept more'); rows(O[False]); print(' BESIDE TWO LIT QUBITS, once by each, no vote:'); rows(aside)
        V = O[False]; f, ways = chip_word(O[True], V, LOUD.get(chip), g); c = chip_cut(V, LOUD.get(chip), g)
        for k, (wd, x) in ways.items(): print(' LEAD, %s: %s' % (k, wd) + (' | SHORT %+.2f [%+.2f, %+.2f] pulses, line %.1f, %d names' % (x['L'], x['lo'], x['hi'], x['line'], x['names']) if x and x['line'] >= 3 else ''))
        for k, x in (('every name', c),) + ((('without q%d' % LOUD[chip], c['without']),) if chip in LOUD else ()): print(' CUT, %s: turn, whatever its direction %.1f [%.1f, %.1f] degrees | length %+.3f [%+.3f, %+.3f]' % (k, x['turn'], x['tlo'], x['thi'], x['length'], x['llo'], x['lhi']))
        print(' CUT by name: turn over 2 errors on %d of %d, length down on %d and up on %d' % (sum(abs(u['step']) > 2 * u['step_se'] for u in V), len(V), sum(u['true_cut'] < 0 for u in V), sum(u['true_cut'] > 0 for u in V)) + ' | no A arm in the job, so no readout check and no say in length: %s' % (', '.join(u['lab'] for u in V if not np.isfinite(u['true_cut'])) or 'none'))
        if made_kind is None: per_unit.beside([u['true_cut'] for u in V if np.isfinite(u['true_cut'])], [u['sep'] for u in V if np.isfinite(u['true_cut'])], '  length cut', ids=[u['lab'] for u in V if np.isfinite(u['true_cut'])])
        print(' WHAT %s CAN SEE, %s. So a word that nothing was seen says no more than that' % (chip.upper(), seen_here(chip) + '. ' + seen_rule(chip)))
        x = ways['last-pulse falls out, every name'][1]; print('WORD, %s | LEAD: %s | SHORT beside it: %s | CUT: %s%s' % (chip, after_rule(f, c['word']), '%+.2f [%+.2f, %+.2f] pulses' % (x['L'], x['lo'], x['hi']) if x and x['line'] >= 3 else 'no reading, the line is not seen', c['word'], ' | before the rule the lead word was ' + f if after_rule(f, c['word']) != f else ''), flush=True); b = beside_lead(chip, f, c['word']); b and print(b, flush=True)
def real():
    have = dict(l.split()[1:3][::-1] for l in open(H + 'ARROW_PASS.txt') if l.startswith('PASSED ')); bad = [f for f, h in locks().items() if have.get(f) != h]; assert not bad, 'changed since the pass, or never passed: ' + ', '.join(bad); show()
if __name__ == '__main__':
    a = sys.argv[1]
    if a == 'count': count()
    elif a == 'made': PAIR[0] = 'pairs' in sys.argv; WAY[:] = ['random' if 'random' in sys.argv else 'real', 'short rows out' if 'noshort' in sys.argv else 'every row']; made(int(sys.argv[2]) if len(sys.argv) > 2 else 40)
    elif a == 'rehearse': print('REHEARSAL, every neighbor made up: ' + sys.argv[2]); show(sys.argv[2])
    elif a == 'names': print('\n'.join('PASSED %s %s' % (h, f) for f, h in locks().items()))
    elif a == 'real': real()
