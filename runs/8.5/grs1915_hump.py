# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

None
import collections, functools, os, sys, warnings; warnings.filterwarnings('ignore')
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS'): os.environ.setdefault(_k, '1')
from concurrent.futures import ProcessPoolExecutor
import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); W = H + '/raw/grs1915/xte/'; PD = W + 'pieces/'; OUTF = H + '/grs1915_hump.tsv'; mode = sys.argv[1] if __name__ == '__main__' and len(sys.argv) > 1 else ''; CORES = int(sys.argv[2]) if __name__ == '__main__' and len(sys.argv) > 2 else 4
def lib(f): a = sys.argv; sys.argv = ['x', 'none', '']; N = {'__file__': H + '/' + f, '__name__': 'x'}; exec(compile(open(H + '/' + f).read(), f, 'exec'), N); sys.argv = a; return N
@functools.lru_cache(None)
def SP(): return lib('grs1915_split.py')
def SI(): return SP()['SI']()
ledger = lib('nodrop.py')['ledger']
FS, SEG = 128, 8; F0 = np.arange(1, 161) / 8.
JOIN = [[i] for i in range(16)] + [[i, i + 1] for i in range(16, 128, 2)] + [list(range(i, i + 4)) for i in range(128, 160, 4)]; FR = np.array([F0[j].mean() for j in JOIN]); NB = np.array([len(j) for j in JOIN]); START = np.array([j[0] for j in JOIN])
join = lambda P: np.add.reduceat(P, START, axis=-1) / NB
def powers(x): y = np.vstack([x, x.sum(0)]); n = y.sum(1); t = np.fft.rfft(y, axis=1)[:, 1:161]; return join(2 * np.abs(t) ** 2 / n[:, None]), join(2 * t[0] * np.conj(t[1]) / np.sqrt(n[0] * n[1])), join(2 * t[0] * np.conj(t[2]) / np.sqrt(n[0] * n[2])), n[:3]
LONG = 32; FL0 = np.arange(1, 8 * LONG + 1) / LONG; EDGE = np.exp(np.arange(np.log(.08), np.log(8.2), .05)); IN = np.searchsorted(EDGE, FL0, 'right') - 1; OK_ = (IN >= 0) & (IN < len(EDGE) - 1); HAS = np.unique(IN[OK_]); NL = np.bincount(IN[OK_])[HAS]; FL = np.bincount(IN[OK_], FL0[OK_])[HAS] / NL
def longpower(x): return np.bincount(IN[OK_], (2 * np.abs(np.fft.rfft(x)[1:8 * LONG + 1]) ** 2 / x.sum())[OK_])[HAS] / NL
def mend(x, ok):
    None
    if ok.all(): return x
    s = ok.reshape(-1, FS); m = s.sum(1)
    if ok.mean() < .9 or (m < FS / 4).any(): return None
    y = x.reshape(len(x), -1, FS).copy(); f = (y * s).sum(2) / m; y[:, ~s] = np.broadcast_to(f[:, :, None], y.shape)[:, ~s]; return y.reshape(x.shape)
def cut(a):
    None
    fold, obs, runs, rows = a; f = W + fold + 'cache/' + obs + '.npz'
    if not os.path.exists(f): return obs, None, None, {}
    z = np.load(f); X, ok = z['fast'], z['ok']; O, Z = [], []; whole = X.sum(0)[None]; bad = np.r_[0, np.cumsum(~ok)]; N = len(ok); st = lambda i, j: np.clip((np.arange(i, j) - 2) * FS + FS // 2, 0, N - 4 * FS); R = {t: float(np.mean(bad[(q := st(i, j)) + 4 * FS] == bad[q])) for t, i, j in rows if j > i and N >= 4 * FS}
    for r, i, j in runs:
        for k in range(i, j - SEG + 1, SEG):
            u = slice(k * FS, (k + SEG) * FS); x = mend(X[:, u].astype(float), ok[u])
            if x is None or (x.sum(1) < 5 * SEG).any(): O.append((r, k, None)); continue
            O.append((r, k, powers(x)))
    for t, i, j in rows:
        for k in range(i, j - LONG + 1, LONG):
            u = slice(k * FS, (k + LONG) * FS)
            x = mend(whole[:, u].astype(float), ok[u])
            if x is None or x.sum() < 100: Z.append((t, k, None)); continue
            Z.append((t, k, longpower(x[0])))
    return obs, O, Z, R
inside = lambda t: (int(t['a']) + 3, int(t['b']) - (6 if t['end'] else 0))
if mode == 'make':
    Q = SI()['EV']()['every'](); T = SI()['table'](); J = collections.OrderedDict(); [J.setdefault((q['fold'], q['obs']), ([], []))[0].append((i, int(q['a']), int(q['b']))) for i, q in enumerate(Q)]; [J[Q[t['run']]['fold'], Q[t['run']]['obs']][1].append((i, *inside(t))) for i, t in enumerate(T)]; os.makedirs(PD, exist_ok=True); n = sum((b - a) // SEG for v, _ in J.values() for _, a, b in v); P = np.lib.format.open_memmap(PD + 'power.npy', 'w+', np.float16, (n, 4, len(FR))); C = np.lib.format.open_memmap(PD + 'tie.npy', 'w+', np.float16, (n, 4, len(FR))); run, sec, cnt = np.zeros(n, np.int32), np.zeros(n, np.int32), np.zeros((n, 3), np.float32); at = 0; gone, gaps, lgap = {}, 0, 0; S = []; could = np.zeros(len(T), np.float32)
    with ProcessPoolExecutor(CORES) as p:
        for (key, v), (obs, O, Z, R) in zip(J.items(), p.map(cut, [(*k, *v) for k, v in J.items()], chunksize=2)):
            if O is None: gone.update({'%s@%d' % (obs, a): '%d s, no fast light file on this machine' % (b - a) for _, a, b in v[0]}); continue
            for r, k, z in O:
                if z is None: gaps += 1; continue
                P[at], C[at, 0], C[at, 1], C[at, 2], C[at, 3] = z[0], z[1].real, z[1].imag, z[2].real, z[2].imag; run[at], sec[at], cnt[at] = r, k, z[3]; at += 1
            for t, x in R.items(): could[t] = x
            lgap += sum(z is None for _, _, z in Z); S += [z for z in Z if z[2] is not None]
    P.flush(); C.flush(); np.savez(PD + 'index.npz', run=run[:at], sec=sec[:at], cnt=cnt[:at], n=at); S.sort(key=lambda z: (z[0], z[1])); np.savez(PD + 'slow.npz', row=np.array([z[0] for z in S], np.int32), sec=np.array([z[1] for z in S], np.int32), power=np.array([z[2] for z in S], np.float32), could=could); import hashlib; w = hashlib.sha256(); [w.update(np.ascontiguousarray(x).tobytes()) for x in (P[:at], C[:at], run[:at], sec[:at], cnt[:at], np.array([z[0] for z in S], np.int32), np.array([z[2] for z in S], np.float32), could)]; open(PD + 'content.txt', 'w').write(w.hexdigest() + '\n'); print('content of the pieces %s (goes into every receipt of this script)' % w.hexdigest()[:16]); print('pieces of 8 s: %d in whole views, %d read, %d with a hole of more than a tenth or a color with no light, %d views with no fast light file here' % (n, at, gaps, len(gone))); print('pieces of 32 s: %d in %d of %d stretches, %d more with a gap' % (len(S), len({z[0] for z in S}), len(T), lgap)); [print('   %s: %s' % x) for x in list(gone.items())[:40]]
@functools.lru_cache(None)
def pieces():
    z = np.load(PD + 'index.npz'); n = int(z['n']); return np.load(PD + 'power.npy', mmap_mode='r')[:n], np.load(PD + 'tie.npy', mmap_mode='r')[:n], z['run'], z['sec'], z['cnt']
USE = (FR >= 1) & (FR <= 20); FU = FR[USE]; NU = NB[USE]; FALL = np.linalg.qr(np.column_stack([np.ones(USE.sum()), FU ** -.5, 1 / FU, FU ** -2.]))[0]
lor = lambda f, f0, q: 2 * q / np.pi / f0 / (1 + (2 * q * (f - f0) / f0) ** 2)
@functools.lru_cache(None)
def back():
    None
    O, X, at = SP()['read'](); e = np.searchsorted(SP()['GAIN'], X[:, 0]); return {int(k): np.median(X[e == k][:, 12:15], 0) for k in set(e)}
STEP = .04; PITCH = np.exp(np.arange(np.log(2), np.log(13.05), STEP)); SHARP = (1.5, 3., 6., 12.); HG = np.array([lor(FU, f, q) for q in SHARP for f in PITCH]); BLOCK = 8
squares = lambda F: ((F[:, :, None] * F[:, None, :]).reshape(len(FU), -1), (HG.T[:, :, None] * F[:, None, :]).reshape(len(FU), -1)); FF, HF = squares(FALL)
LOW = .3
def level(P, w0, FALL=FALL, FF=FF, LOW=LOW):
    None
    M = np.repeat(((P * w0).sum(1) / w0.sum(1))[:, None], P.shape[1], 1)
    for _ in range(6): w = w0 / M ** 2; c = np.linalg.solve((w @ FF).reshape(-1, *[FALL.shape[1]] * 2), ((w * P) @ FALL)[..., None])[..., 0]; M = np.maximum(c @ FALL.T, LOW)
    return M
def tabled(P, n, FALL=FALL, FF=FF, HF=HF, LOW=LOW):
    None
    A, E, L = [], [], []
    for i in range(0, len(P), 3000): p, w0 = P[i:i + 3000], n[i:i + 3000, None] * NU; M = level(p, w0, FALL, FF, LOW); w = w0 / M ** 2; hF = (w @ HF).reshape(len(p), len(HG), -1); s = np.linalg.solve((w @ FF).reshape(-1, *[FALL.shape[1]] * 2), np.concatenate([((w * p) @ FALL)[..., None], hF.transpose(0, 2, 1)], 2)); zz = w @ (HG.T ** 2) - np.einsum('bhk,bkh->bh', hF, s[:, :, 1:]); A.append(((w * p) @ HG.T - np.einsum('bhk,bk->bh', hF, s[:, :, 0])) / zz); E.append(zz ** -.5); L.append(M)
    f = lambda v: np.concatenate(v).reshape(len(P), len(SHARP), -1); return f(A), f(E), np.concatenate(L)
@functools.lru_cache(None)
def sights():
    None
    Q = SI()['EV']()['every'](); V_ = collections.defaultdict(list); [V_[q['obs']].append((q['a'], q['b'], i)) for i, q in enumerate(Q)]; one = {}
    for v in V_.values():
        v.sort()
        for k, (a, b, i) in enumerate(v): one[i] = one[v[k - 1][2]] if k and a - v[k - 1][1] <= 60 else i
    end = {}; [end.__setitem__(one[i], max(end.get(one[i], 0), Q[i]['b'])) for i in one]; return dict(V_), one, end
def spots(t):
    None
    Q = SI()['EV']()['every'](); a, b = inside(t); b = max(b, a + 1); o = [np.arange(Q[i]['at'] + max(a, x) - x, Q[i]['at'] + min(b, y) - x) for x, y, i in sights()[0][t['obs']] if min(b, y) > max(a, x)]; return np.concatenate(o) if o else np.array([Q[t['run']]['at'] + min(max(a, Q[t['run']]['a']), Q[t['run']]['b'] - 1) - Q[t['run']]['a']])
def lightledger(kinds, say=print):
    None
    T = SI()['table'](); _, _, run, sec, _ = pieces(); have = set(zip(run.tolist(), sec.tolist())); hold = read = 0
    for t in T:
        if t['kind'] not in kinds: continue
        a, b = inside(t); k = [(i, s) for x, y, i in sights()[0][t['obs']] if min(b, y) > max(a, x) for s in range(x, y - SEG + 1, SEG) if s >= a and s + SEG <= b]; hold += len(k); read += sum(z in have for z in k)
    say('LEDGER of their light: %d whole pieces of 8 s in their views, %d read, %d apart (a gap inside the 8 s, or a color with no light)' % (hold, read, hold - read)); assert read >= .98 * hold, 'light of these stretches is being passed over'; return hold, read
@functools.lru_cache(None)
def blocks(kinds=('silent',), size=BLOCK):
    None
    S = SI(); T = S['table'](); Q = S['EV']()['every'](); A = S['LI']()['whole']()[1]; _, _, run, sec, cnt = pieces(); V_, one, _ = sights(); obs = {o: k for k, o in enumerate(V_)}; code = np.array([obs[q['obs']] for q in Q])[run]; o = np.lexsort((sec, code)); lo, hi = np.searchsorted(code[o], np.arange(len(obs))), np.searchsorted(code[o], np.arange(len(obs)), 'right'); place = np.array([q['at'] - q['a'] for q in Q])[run] + sec; M = SP()['maps'](); bk = back(); rel = collections.defaultdict(list); K3 = kindof()[0]; B = collections.defaultdict(list); [B[one[t['run']]].append((i, t)) for i, t in enumerate(T)]; O, none = [], {}
    for p in S['pairs_'](): rel[p['day']].append(p['rel'])
    rel = {d: float(np.median(v)) for d, v in rel.items()}
    for r, v in B.items():
        v.sort(key=lambda z: z[1]['b']); c = obs[Q[r]['obs']]; I = o[lo[c]:hi[c]]; s = sec[I]
        for j, (row, t) in enumerate(v):
            if t['kind'] not in kinds: continue
            k = I[(s >= inside(t)[0]) & (s + SEG <= inside(t)[1])]; past = [w for _, w in v[:j] if w['kind'] == 'deep' and w['fired']]; idn = '%s@%d' % (t['obs'], t['a'])
            if not len(k): none[idn] = 'no whole 8 s with light in it on this machine, or none at all'; continue
            for u in range(0, max(len(k) - size // 2, 1), size):
                e = k[u:u + size] if u + size + size // 2 <= len(k) else k[u:]; x = sec[e]; on = float(np.mean([np.mean(A['on'][z:z + SEG]) for z in place[e]])); g = cnt[e].mean(0) / SEG / on; m = M[t['ep']]; E = m[:, 0] + m[:, 1:] @ g
                O.append(dict(id=idn, row=row, k3=K3[row], run=r, day=t['day'], ep=t['ep'], kind=t['kind'], new=t['new'], k=e, n=len(e), at=float(x.mean() + 4), into=float(x.mean() + 4 - t['a']), on=on, gross=g, net=g - bk[t['ep']], E=E, light=float(E.sum()), hard=float(E[2] / E.sum()), after='nothing' if not j or t['a'] - v[j - 1][1]['b'] > 30 else 'tick' if v[j - 1][1]['kind'] == 'deep' and v[j - 1][1]['fired'] else 'other', since=float(x.mean() + 4 - past[-1]['b']) if past else np.nan, rel=rel.get(t['day'], np.nan), low=float(t['low'])))
                if u + size + size // 2 > len(k): break
    return O, none
def unit(b, j=3): g, n = (b['gross'].sum(), b['net'].sum()) if j == 3 else (b['gross'][j], b['net'][j]); return 1e4 * g / max(n, .05) ** 2 / b['on']
def powered(B, j=3): P = pieces()[0]; return np.array([np.asarray(P[np.sort(b['k']), j][:, USE], np.float64).mean(0) for b in B])
def tables(B, j=3):
    None
    A, E, M = tabled(powered(B, j), np.array([b['n'] for b in B], float)); u = np.array([unit(b, j) for b in B])[:, None, None]; return A * u, E * u, M
def gains(a, e): return np.where(a > 0, (a / e) ** 2, 0)
def at(G, lf):
    None
    x = np.clip((lf - np.log(PITCH[0])) / STEP, 0, len(PITCH) - 1.001); i = x.astype(int); f = x - i; r = np.arange(len(G)); return G[r, i] * (1 - f) + G[r, i + 1] * f
def inday(G, X, d, PP):
    None
    U, at_ = np.unique(d, return_inverse=True); o = np.argsort(at_, kind='stable'); st = np.searchsorted(at_[o], np.arange(len(U))); X = X - (np.array([np.bincount(at_, x) for x in X.T]) / np.bincount(at_)).T[at_]; G, X = np.asarray(G, np.float32)[o], X[o]; c = np.arange(len(PITCH)); O = np.empty((len(PP), len(U))); r = np.arange(len(G))[:, None]
    for i, p in enumerate(PP): z = np.clip(c[None] + (X @ np.atleast_1d(p) / STEP)[:, None], 0, len(PITCH) - 1.001); k = z.astype(np.int32); f = (z - k).astype(np.float32); Y = G[r, k] * (1 - f) + G[r, k + 1] * f; O[i] = np.add.reduceat(Y, st, axis=0).max(1)
    return O, U
W6 = 2; P0 = .6; TEN = np.log(10.); LP = np.log(PITCH); INP = np.round(np.arange(-2, 2.01, .05), 2); ROUGH = np.round(np.arange(-1.6, 1.61, .1), 2)
logs = lambda B: dict(soft=np.log(np.clip([b['E'][0] for b in B], .1, None)), middle=np.log(np.clip([b['E'][1] for b in B], .1, None)), hardlight=np.log(np.clip([b['E'][2] for b in B], .05, None)), light=np.log([b['light'] for b in B]), hard=np.log(np.clip([b['hard'] for b in B], .01, 1)), into=np.log([b['into'] for b in B]), since=np.log([max(b['since'], 1) if np.isfinite(b['since']) else np.nan for b in B]), day=np.array([b['day'] for b in B]))
CALL = (('soft', 'soft light'), ('middle', 'middle light'), ('hardlight', 'hard light'), ('light', 'all light'), ('hard', 'hard share'), ('into', 'seconds into the silence'))
def moods(U): return SI()['RE']()['seasons'](np.asarray(U, float))
def again(U, g, n=1000):
    None
    m = moods(U); K = m.max() + 1; return np.array([np.bincount(g.integers(0, K, K), minlength=K)[m] for _ in range(n)])
def best(G, x, d, g=None, PP=INP):
    None
    O, U = inday(G, x[:, None], d, PP[:, None]); t = O.sum(1); i = int(t.argmax()); z = int(np.argmin(abs(PP))); r = [float(PP[i]), float(t[i] - t[z]), int((O[i] > O[z] + .5).sum()), float(np.maximum(O[i] - O[z], 0).sum()), int((O[i] < O[z] - .5).sum()), float(np.maximum(O[z] - O[i], 0).sum()), len(U), float(t[z])]
    if g is not None: r += list(np.quantile(PP[(again(U, g) @ O.T).argmax(1)], [.025, .975]))
    return r
def lined(G, S, p, d, k=None):
    None
    U, i = np.unique(d, return_inverse=True); T = np.zeros((len(U), len(LP)))
    for c, l in enumerate(LP): np.add.at(T[:, c], i, at(G, np.clip(l + p * (S - TEN), LP[0], LP[-1])))
    return U, T
def signed(a, e, lf):
    None
    lf = np.clip(lf, LP[0], LP[-1]); return at(a, lf), at(e, lf)
root = lambda x: float(np.sign(x) * np.sqrt(abs(x)))
def mean(A, E, d, g=None):
    None
    U, i = np.unique(d, return_inverse=True); w = 1 / E ** 2; n, m = np.bincount(i, A * w), np.bincount(i, w); v = n / m; g = g or np.random.default_rng(5); q = [root(np.median(v[k])) for k in g.integers(0, len(U), (1000, len(U)))]; return root(np.median(v)), *np.quantile(q, [.025, .975]), len(A), len(U), root(n.sum() / m.sum())
SLOW = np.exp(np.arange(np.log(.25), np.log(6.05), .05)); SQ = (3., 6., 12.); EDGE16 = .16; TOPSLOW, SWING, SURE, HARDEST = 2.6, 5., 50., .25
def near(P, n):
    None
    G, A = np.zeros((len(P), len(SLOW), len(SQ))), np.zeros((len(P), len(SLOW), len(SQ)))
    for i, f in enumerate(SLOW):
        k = (FL >= f / 3) & (FL <= f * 3); x = f / FL[k]; B = np.linalg.qr(np.column_stack([np.ones(len(x)), x, x ** 2]))[0]; Z = np.array([lor(FL[k], f, q) for q in SQ]); y = P[:, k]; l = np.pad(np.log(np.maximum(y, 1e-3)), ((0, 0), (2, 2)), 'edge'); w = n[:, None] * NL[k] / np.exp(2 * sum(l[:, j:j + len(x)] for j in range(5)) / 5)
        s = np.linalg.solve((w @ (B[:, :, None] * B[:, None, :]).reshape(len(x), -1)).reshape(-1, 3, 3), np.concatenate([((w * y) @ B)[..., None], (w @ (Z.T[:, :, None] * B[:, None, :]).reshape(len(x), -1)).reshape(len(P), len(SQ), 3).transpose(0, 2, 1)], 2)); hF = (w @ (Z.T[:, :, None] * B[:, None, :]).reshape(len(x), -1)).reshape(len(P), len(SQ), 3); zz = w @ (Z.T ** 2) - np.einsum('bhk,bkh->bh', hF, s[:, :, 1:]); a = ((w * y) @ Z.T - np.einsum('bhk,bk->bh', hF, s[:, :, 0])) / zz; A[:, i] = a; G[:, i] = np.where(a > 0, a * a * zz, 0)
    return G, A
def lit(t):
    None
    A = SI()['LI']()['whole']()[1]; u = spots(t); c = np.array([np.nanmean(A[x][u]) for x in ('b0', 'b1', 'b2')]); on = float(np.nanmean(A['on'][u])); m = SP()['maps']()[t['ep']]; return m[:, 0] + m[:, 1:] @ c, 1e4 * c.sum() / max((c - back()[t['ep']]).sum(), .05) ** 2 / on
def topped(P, n, u):
    None
    G, A = near(P, n); k = G.reshape(len(P), -1).argmax(1); i, j = np.unravel_index(k, G.shape[1:]); r = np.arange(len(P)); a = A[r, i, j] * u; return np.column_stack([SLOW[i], np.sign(a) * np.sqrt(abs(a)), G[r, i, j]])
@functools.lru_cache(None)
def longs():
    None
    z = np.load(PD + 'slow.npz'); R, at_, n = np.unique(z['row'], return_index=True, return_counts=True); return R, np.add.reduceat(z['power'].astype(float), at_, axis=0) / n[:, None], n.astype(float)
@functools.lru_cache(None)
def slowest():
    None
    T = SI()['table'](); O = np.full((len(T), 8), np.nan); l = [lit(t) for t in T]; O[:, 4:7], O[:, 7] = np.array([x[0] for x in l]), [x[1] for x in l]; O[:, 3] = 0; R, P, n = longs(); O[R, :3] = topped(P, n, O[R, 7]); O[R, 3] = LONG * n; return O
isslow = lambda f, s, g, h=1.: (f < TOPSLOW) & (s >= SWING) & (g >= SURE) & (h >= HARDEST)
READ = .75
def could(): return np.load(PD + 'slow.npz')['could']
@functools.lru_cache(None)
def kindof():
    None
    S = slowest(); h = S[:, 6] / S[:, 4:7].sum(1); return np.where(could() < READ, 'unread', np.where(isslow(S[:, 0], S[:, 1], S[:, 2], h), 'slow', np.where(h >= EDGE16, 'hard', 'soft'))), h
def multi(): import multiprocessing as m; return m.current_process().name != 'MainProcess'
def load(kinds, k3=('hard', 'soft'), j=3):
    None
    B, none = blocks(kinds); I = [i for i, b in enumerate(B) if b['k3'] in k3]; C = [B[i] for i in I]; a, e, M = tables(C, j); apart, odd = {}, {}; [(odd if b['k3'] == 'unread' else apart).setdefault(b['id'], 'a slow beat: read by mode slow' if b['k3'] != 'unread' else 'listed by mode three') for b in B if b['k3'] not in k3]; lightledger(kinds) if kinds == ('silent',) and not multi() else None; return C, a, e, gains(a, e), logs(C), M, (sorted({b['id'] for b in B} | set(none)), sorted({b['id'] for b in C}), {w: v for w, v in {'a slow beat, read by its own reader in mode slow': apart, 'never read by the first tracker (holes in the light), listed one by one in mode three': odd, 'no whole 8 s with light in it': dict(none)}.items() if v})
OWN, SLOWDAY = .69, 3.5
def turned(a):
    None
    G, x, d, seeds = a; o = []
    for s in seeds:
        g = np.random.default_rng(s); y = x.copy()
        for D in np.unique(d): k = np.flatnonzero(d == D); z = np.roll(x[k], g.integers(len(k))); y[k] = z[::-1] if g.random() < .5 else z
        o.append(best(G, y, d, PP=ROUGH)[1])
    return o
def same(T, U, T2, U2):
    None
    K = np.arange(-24, 13); D = sorted(set(U) & set(U2)); O = np.zeros((len(K), len(D)))
    for j, D_ in enumerate(D): r, c = T[list(U).index(D_)], int(T2[list(U2).index(D_)].argmax()); O[:, j] = r[np.clip(c + K, 0, len(LP) - 1)]
    return np.exp(K * STEP), O, np.array(D)
def dealt(T, U, T2, U2, g, n=2000):
    None
    K = np.arange(-24, 13); D = np.array(sorted(set(U) & set(U2))); R = np.array([T[list(U).index(x)] for x in D]); c = np.array([int(T2[list(U2).index(x)].argmax()) for x in D]); r = np.arange(len(D))[:, None]; f = lambda c: R[r, np.clip(c[:, None] + K[None], 0, len(LP) - 1)].sum(0).max(); se = SI()['RE']()['seasons'](D); M = [np.flatnonzero(se == k) for k in range(se.max() + 1)]
    a = np.array([f(g.permutation(c)) for _ in range(n)]); b = np.array([f(np.roll(c[np.concatenate([M[k] for k in g.permutation(len(M))])], g.integers(len(c)))) for _ in range(n)]); return f(c), a, b, len(M)
def within(x, Z, n, cut, d):
    None
    from scipy.optimize import minimize
    from scipy.special import log_ndtr
    S = SI(); NODE, WEIGHT = S['NODE'], S['WEIGHT']; Z = np.asarray(Z, float).reshape(len(x), -1); i = np.argsort(d, kind='stable'); x, Z, y, cut = x[i], Z[i], np.log(np.asarray(n, float)[i]), cut[i]; U, st, k = np.unique(d[i], return_index=True, return_inverse=True); m = np.bincount(k); mid = lambda v: (np.bincount(k, v) / m)[k]; xb = mid(x); X = np.column_stack([xb - xb.mean()] + [z - mid(z) for z in Z.T]); lo = np.log(S['FEWEST']); q = X.shape[1]
    def cost(p): mu = p[0] + X @ p[1:1 + q] + np.exp(p[-2]) * NODE[:, None]; z = (y - mu) / np.exp(p[-1]); l = np.where(cut, log_ndtr(-z), -.5 * z * z - p[-1] - .9189385) - log_ndtr((mu - lo) / np.exp(p[-1])); L = np.add.reduceat(l, st, 1) + WEIGHT[:, None]; t = L.max(0); return -float((t + np.log(np.exp(L - t).sum(0))).sum())
    out = None
    for w in (0., -.5) if q > 1 else (0.,):
        p = np.r_[np.median(y), -.6, [w] * (q - 1), np.log(.5), np.log(.3)]; F = cost(p)
        for _ in range(8):
            r = minimize(cost, p, method='L-BFGS-B', bounds=[(1, 12)] + [(-9, 9)] * q + [(-4, 1.5)] * 2); gained = F - r.fun; p, F = (r.x, r.fun) if gained > 0 else (p, F)
            if gained < 1e-5: break
        if out is None or F < out[0]: out = (F, p)
    return -2 * out[0], out[1][2:1 + q], (out[1][0], out[1][1], *np.exp(out[1][-2:]))
def lengths(a):
    None
    law, seed, x, ramp, d, left, W, p = a; g = np.random.default_rng(seed); U, i = np.unique(d, return_inverse=True); xb = (np.bincount(i, x) / np.bincount(i))[i]; Z = {'slope': x, 'ramp': ramp, 'none': 0 * x}[law]; mu = p[0] + p[1] * (xb - xb.mean()) + g.normal(0, p[2], len(U))[i] + W * (Z - (np.bincount(i, Z) / np.bincount(i))[i]); y = np.full(len(x), -1.); lo = np.log(SI()['FEWEST'])
    for _ in range(200): k = y < lo; y[k] = mu[k] + g.normal(0, p[3], k.sum())
    y = np.maximum(y, lo + .01); c = y > np.log(left - 9); n = np.minimum(np.exp(y), left - 9); s, r = within(x, x, n, c, d), within(x, ramp, n, c, d); return law, r[0] - s[0], s[1][0], r[1][0]
if mode == 'three':
    S = SI(); T = S['table'](); L = slowest(); K3, h = kindof(); looked = 0; d = np.array([t['day'] for t in T]); kd = np.array([t['kind'] for t in T]); low = np.array([t['low'] for t in T]); n = np.array([t['n'] for t in T]); sil = kd == 'silent'; ids = ['%s@%d' % (t['obs'], t['a']) for t in T]; V = S['V']; md = lambda v, k, q=.5: float(np.quantile(V(v[k], d[k]), q))
    ledger('stretches', ids, [i for i, k in zip(ids, L[:, 3] > 0) if k], {'no whole 32 s in it: named by its light alone, never slow': {i: '%d s, %s' % (t['n'], t['kind']) for i, t, k in zip(ids, T, L[:, 3] > 0) if not k}}, show=False)
    print('THE SILENT STRETCHES ARE THREE KINDS. Light in 1e-12 J a square meter a second, background off, one vote a day'); prev = {}; [prev.setdefault(t['run'], []).append((i, t)) for i, t in enumerate(T)]; bef = {}
    for v in prev.values():
        for (i, t), (j, z) in zip(v, v[1:]): bef[j] = 'after a tick' if t['kind'] == 'deep' and t['fired'] and z['a'] - t['b'] <= 30 else 'after another stretch' if z['a'] - t['b'] <= 30 else 'nothing in 30 s before'
    for nm in ('soft', 'hard', 'slow'):
        k = sil & (K3 == nm); c = collections.Counter(bef.get(i, 'nothing in 30 s before') for i in np.flatnonzero(k)); looked += 5; print('   %-4s %4d stretches, %7.0f s (%2.0f of 100 of the silent seconds), %3d days | hard share %2.0f of 100 | light soft %.1f, middle %.1f, hard %.1f | %s' % (nm.upper(), k.sum(), n[k].sum(), 100 * n[k].sum() / n[sil].sum(), len(set(d[k])), 100 * md(h, k), md(L[:, 4], k), md(L[:, 5], k), md(L[:, 6], k), ', '.join('%s %d' % (w, c[w]) for w in ('after a tick', 'after another stretch', 'nothing in 30 s before'))))
    rd = could(); k = sil & (K3 == 'unread'); sh_ = np.array([t['share'] for t in T]); st_ = k & (sh_ >= .6 * rd) & (rd > .05); looked += 1; print('   UNREAD %d stretches, %.0f s, %d days: holes in the light left the first tracker no whole 4 s on a quarter or more of their seconds, and it counted those as seconds without a beat. On the seconds it could read, the beat stands on 60 of 100 or more in %d of them:' % (k.sum(), n[k].sum(), len(set(d[k])), st_.sum()))
    for i in np.flatnonzero(k): print('      %d %-16s @%5d %4d s | readable %3.0f of 100 of its seconds, beat on %3.0f of 100 of those, tracked at %5.2f | hard share %2.0f | this reader %s' % (d[i], T[i]['obs'], T[i]['a'], n[i], 100 * rd[i], min(100 * sh_[i] / max(rd[i], 1e-9), 100) if rd[i] > .05 else 0, low[i], 100 * h[i], '%.2f a second, %.1f in 100, gain %.0f' % tuple(L[i, :3]) if L[i, 3] else 'no whole 32 s'))
    print('   standing stretches with as many holes: %d' % (~sil & (K3 == 'unread')).sum()); looked += 1
    k = sil & (K3 == 'slow'); print('\nTHE SLOW ONES: %.2f a second on the middle day (half between %.2f and %.2f, all between %.2f and %.2f), swinging %.1f in 100 of all the light (half between %.1f and %.1f); %d of %d last 10 minutes or more. My first tracker read %.2f to %.2f there, %d of them on its floor of 1.5' % (md(L[:, 0], k), md(L[:, 0], k, .25), md(L[:, 0], k, .75), L[k, 0].min(), L[k, 0].max(), md(L[:, 1], k), md(L[:, 1], k, .25), md(L[:, 1], k, .75), (n[k] >= 600).sum(), k.sum(), low[k].min(), low[k].max(), (low[k] <= 1.55).sum())); looked += 3
    print('   what the same reader finds elsewhere, swing of the strongest hump from a quarter to 6 a second: SOFT %.1f in 100, HARD %.1f, standing beats under 5.5 a second %.1f' % (md(L[:, 1], sil & (K3 == 'soft') & (L[:, 3] > 0)), md(L[:, 1], sil & (K3 == 'hard') & (L[:, 3] > 0)), md(L[:, 1], ~sil & (L[:, 0] < 5.5) & (L[:, 3] > 0)))); looked += 3
    print('\nTHE OLD FLOOR: stretches whose tracked beat sits on 1.5 a second, where that tracker starts, and what this reader finds there')
    for nm, q in (('silent', sil), ('standing', ~sil)):
        k = q & (low <= 1.55); s = k & (L[:, 0] < 1.5) & (L[:, 1] >= SWING) & (L[:, 2] >= SURE); u = q & ~(low <= 1.55) & (L[:, 0] < 1.5) & (L[:, 1] >= SWING) & (L[:, 2] >= SURE); looked += 2; print('   %-8s %3d of %d sit there, %d of them deep dips that fired; %d hold a beat under 1.5 a second (middle %s). %d more hold one that slow while the tracker followed something else' % (nm, k.sum(), q.sum(), sum(T[i]['fired'] and T[i]['kind'] == 'deep' for i in np.flatnonzero(k)), s.sum(), '%.2f' % np.median(L[s, 0]) if s.any() else '-', u.sum()))
    ix = {(t['run'], t['a']): i for i, t in enumerate(T)}; g = np.random.default_rng(9); print('\nF534 AGAIN WITH THE KINDS APART, on its own fair count (silence_check.py): a jump with more than 80 s of view after it; of those whose light goes quiet within 30 s, how many are silent. Pooled, then one vote a day [days drawn again, not proven]'); nxt = {}
    for v in prev.values():
        for (i, t), (j, z) in zip(v, v[1:]): nxt[i] = j if z['a'] - t['b'] <= 30 else None
    for nm, q in (('after a deep dip that fired', 'deep'), ('after a stretch that never sank', 'quiet')):
        I = [i for i, t in enumerate(T) if t['kind'] == q and t['fired'] and t['left'] > 80]; J = [nxt.get(i) for i in I]; x = np.array(['no quiet light' if j is None else K3[j] if kd[j] == 'silent' else 'beat stands' for j in J]); D = d[I]; k = x != 'no quiet light'; looked += 4; sh = lambda y, k: '%d of %d, %.0f in 100; a vote a day %.0f [%.0f, %.0f]' % (y[k].sum(), k.sum(), 100 * y[k].mean(), *[100 * z for z in SP()['share_of'](y[k], D[k])[:3]])
        print('   %s: %d jumps on %d days, light quiet after %d: soft %d, hard %d, slow %d, the beat stands %d' % (nm, len(I), len(set(D)), k.sum(), *[(x == w).sum() for w in ('soft', 'hard', 'slow', 'beat stands')])); print('      silent %s | the soft ones alone %s | silent of ALL the jumps %s' % (sh(np.isin(x, ('soft', 'hard', 'slow')), k), sh(x == 'soft', k), sh(np.isin(x, ('soft', 'hard', 'slow')), k | True)))
    J = [o for o in SP()['jumps']() if not o['why']]; rb = collections.defaultdict(list); [rb[o['day']].append(o['rel']) for o in J]; rb = {u: np.median(v) for u, v in rb.items()}; I = [i for i, t in enumerate(T) if t['kind'] in ('deep', 'quiet') and t['fired'] and t['left'] > 80 and t['day'] in rb]; sunk = np.array([low[i] / rb[d[i]] for i in I]) < OWN; dp = np.array([kd[i] == 'deep' for i in I]); x = np.array(['no quiet light' if nxt.get(i) is None else K3[nxt[i]] if kd[nxt[i]] == 'silent' else 'beat stands' for i in I]); D = d[I]; k = x != 'no quiet light'; y = np.isin(x, ('soft', 'hard', 'slow'))
    print('   THE SAME JUMPS BY THE DAY\'S OWN LINE (sunk = its lowest beat under x%.2f of the day\'s release beat, grs1915_split.py age), not by the fixed 5.5 a second that F522 to F534 use:' % OWN)
    slow = np.array([rb[u] for u in D]) < SLOWDAY; looked += 1
    for nm, q in (('sunk', sunk & ~slow), ('not sunk', ~sunk & ~slow), ('   filed as deep, but not sunk by its day\'s beat', dp & ~sunk & ~slow), ('   filed as never sank, but sunk by its day\'s beat', ~dp & sunk & ~slow), ('THE SLOW DAYS, releasing under %.1f a second, apart' % SLOWDAY, slow)): looked += 1; print('      %-54s %4d jumps on %3d days: silent %s' % (nm, q.sum(), len(set(D[q])), sh(y, k & q)))
    print('      (the slow days are a kind of their own, second check, age_check.py: the whole day beats slowly, the jump is about as bright as elsewhere, and none of them ever turns the light over)')
    _, one, end = sights(); wide = collections.defaultdict(list); [wide[one[t['run']]].append((i, t)) for i, t in enumerate(T)]; more = {'deep': [], 'quiet': []}; far = {}
    for r, v in wide.items():
        v.sort(key=lambda z: z[1]['b']); far.update({i: j if z['a'] - t['b'] <= 30 else None for (i, t), (j, z) in zip(v, v[1:])})
    for q in ('deep', 'quiet'): I = [i for i, t in enumerate(T) if t['kind'] == q and t['fired'] and end[one[t['run']]] - t['b'] > 80]; J_ = [far.get(i) for i in I]; more[q] = (len(I), sum(j is not None for j in J_), sum(j is not None and kd[j] == 'silent' for j in J_)); looked += 1
    print('   stepping over breaks of up to a minute in the view (F534 stopped at them): after a deep dip silent %d of %d (%d jumps), after a stretch that never sank %d of %d (%d jumps)' % (more['deep'][2], more['deep'][1], more['deep'][0], more['quiet'][2], more['quiet'][1], more['quiet'][0]))
    O = [o for o in S['pairs_']() if o['tock']]; kk = np.array([K3[ix[o['tock']['run'], o['tock']['a']]] for o in O]); print('   how long the silence after a deep dip lasts, against its lowest beat (power, a silence cut by the view counted as at least that long): day to day (chance) | inside a day (chance)')
    for nm, q in (('all of them', kk != ''), ('the slow ones out', kk != 'slow'), ('only the soft ones', kk == 'soft'), ('sunk by the day\'s own line', np.array([o['low'] / rb.get(o['day'], np.nan) < OWN for o in O])), ('not sunk by it', np.array([o['low'] / rb.get(o['day'], np.nan) >= OWN for o in O]))): U = [o for o, z in zip(O, q) if z]; r = S['atleast']([np.log(o['low']) for o in U], [o['tock']['n'] for o in U], [not o['tock']['end'] for o in U], np.array([o['day'] for o in U])); looked += 2; print('      %-28s %3d silences on %3d days: %+.2f (%.4f) | %+.2f (%.4f)' % (nm, len(U), len({o['day'] for o in U}), *r[:4]))
    x, n_, c_, dd, lf_ = np.log([o['low'] for o in O]), np.array([o['tock']['n'] for o in O]), np.array([not o['tock']['end'] for o in O]), np.array([o['day'] for o in O]), np.array([o['left'] for o in O], float); r_ = x - np.log([rb[o['day']] for o in O]); ramp = np.maximum(r_ - np.log(OWN), 0); over = r_ >= np.log(OWN); base = within(x, np.empty((len(x), 0)), n_, c_, dd); X_ = (('one slope on the lowest beat', x), ('a step at the day\'s line', 1. * over), ('a ramp over the day\'s line, flat under it', ramp), ('the seconds of the dip before', np.log([o['t']['n'] for o in O])), ('the slope and the ramp together', np.column_stack([x, ramp]))); looked += len(X_)
    print('   WHAT SHAPE, INSIDE A DAY? 2 x log likelihood gained over no rule, the same silences, days and views (the line at x%.2f is the light\'s own, from grs1915_split.py, not fitted here):' % OWN); W_ = {nm: within(x, z, n_, c_, dd) for nm, z in X_}
    for nm, _ in X_: print('      %-46s %+6.1f, power %s' % (nm, W_[nm][0] - base[0], ' and '.join('%+.2f' % v for v in W_[nm][1])))
    for nm, u in (('inside one pointing', np.unique([o['t']['obs'] for o in O], return_inverse=True)[1]), ('inside one unbroken view', np.array([o['t']['run'] for o in O]))): z = [within(x, q, n_, c_, u) for q in (np.empty((len(x), 0)), x, ramp, np.log([o['t']['n'] for o in O]))]; looked += 3; print('      held %-25s (%d hold two or more): slope %+.1f, power %+.2f | ramp %+.1f, power %+.2f | seconds of the dip %+.1f, power %+.2f' % (nm, sum(v > 1 for v in collections.Counter(u.tolist()).values()), *[w for q in z[1:] for w in (q[0] - z[0][0], q[1][0])]))
    s_, m_ = W_[X_[0][0]], W_[X_[2][0]]; real = m_[0] - s_[0]; days_ = sorted(set(dd[over])); one_ = [within(x[k], ramp[k], n_[k], c_[k], dd[k])[0] - within(x[k], x[k], n_[k], c_[k], dd[k])[0] for k in (dd != u for u in days_)]; print('      the %d that stopped short of the line sit on %d days: %s. With each of those days left out in turn the ramp still leads the slope by %.1f to %.1f' % (over.sum(), len(days_), ', '.join('%d (%d of %d; %.0f s against %.0f)' % (u, over[dd == u].sum(), (dd == u).sum(), np.median(n_[(dd == u) & over]), np.median(n_[(dd == u) & ~over])) if (~over[dd == u]).any() else '%d (all %d; %.0f s)' % (u, (dd == u).sum(), np.median(n_[dd == u])) for u in days_), min(one_), max(one_)))
    with ProcessPoolExecutor(CORES) as p: Y_ = list(p.map(lengths, [(k, 100 * j + i, x, ramp, dd, lf_, w, q) for j, (k, w, q) in enumerate((('slope', s_[1][0], s_[2]), ('ramp', m_[1][0], m_[2]), ('none', 0., base[2]))) for i in range(60)], chunksize=5))
    print('      planted, 60 worlds each on the same dips, days and views; the hole: the ramp leads by %.1f' % real)
    for k, nm in (('slope', 'one slope, power %+.2f' % s_[1][0]), ('ramp', 'flat under the line, power %+.2f over it' % m_[1][0]), ('none', 'no rule inside a day')): v = np.array([r[1:] for r in Y_ if r[0] == k]); print('         %-42s the ramp leads by %+.1f (%+.1f to %+.1f), as far as in the hole in %.0f of 100; slope read %+.2f, ramp read %+.2f' % (nm, np.median(v[:, 0]), *np.quantile(v[:, 0], [.025, .975]), 100 * np.mean(v[:, 0] >= real), np.median(v[:, 1]), np.median(v[:, 2])))
    print('\nthings looked at: %d' % looked)
if mode == 'pitch':
    g = np.random.default_rng(1); B, a, e, G, L, M, led = load(('silent',)); d = L['day']; B2, a2, e2, G2, L2, M2, led2 = load(('deep', 'quiet'), ('soft', 'hard', 'slow', 'unread')); d2 = L2['day']; looked = 0; ledger('silent stretches of the record', *led, show=False); hd = np.array([b['hard'] for b in B]); af = np.array([b['after'] for b in B]); print('SILENT BLOCKS OF 64 S: %d, %.0f s, on %d days (%d of them also hold a standing beat). Standing blocks beside: %d on %d days' % (len(B), 8 * sum(b['n'] for b in B), len(set(d)), len(set(d) & set(d2)), len(B2), len(set(d2))))
    print('\nWHAT THE HUMP\'S PITCH GOES WITH INSIDE A DAY (pitch = the day\'s own number x caller to a power). Gain = 2 x log likelihood over a pitch that stands still in the day')
    for q in (2, 0, 1, 3):
        print('  hump %g of its pitch wide' % round(1 / SHARP[q], 2))
        for k, nm in CALL: r = best(G[:, q], L[k], d, g if q == W6 else None, INP if q == W6 else ROUGH); looked += 1; print('    %-24s power %+.2f%s, gain %6.0f; helps on %d days by %.0f, hurts on %d by %.0f, of %d' % (nm, r[0], ' [%+.2f, %+.2f]' % tuple(r[8:]) if q == W6 else '', *r[1:7]))
    B3, a3, e3, G3, L3, M3, _ = load(('silent',), ('soft', 'hard', 'slow')); print('  EVERY SILENT STRETCH IN, the slow beats too (a sixth wide; %d blocks, %d days)' % (len(B3), len(set(L3['day']))))
    for k, nm in CALL: r = best(G3[:, W6], L3[k], L3['day'], None, ROUGH); looked += 1; print('    %-24s power %+.2f, gain %6.0f; helps on %d days by %.0f, hurts on %d by %.0f, of %d' % (nm, r[0], *r[1:7]))
    Gq = G[:, W6]; k = np.isfinite(L['since']); print('\nSECONDS SINCE THE LAST TICK, on the %d blocks (%d days) that have a tick before them in the same view, beside the others on the same blocks:' % (k.sum(), len(set(d[k]))))
    for c, nm in CALL[:1] + CALL[4:] + (('since', 'seconds since the tick'),): r = best(Gq[k], L[c][k], d[k], g); looked += 1; print('    %-24s power %+.2f [%+.2f, %+.2f], gain %6.0f; helps on %d days by %.0f, hurts on %d by %.0f, of %d' % (nm, r[0], *r[8:], *r[1:7]))
    print('\nTWO CALLERS TOGETHER, over the soft light alone:'); PP = np.array([(p, r) for p in np.arange(0, 1.21, .1) for r in np.arange(-1.2, 1.21, .2)]); O, U = inday(Gq, L['soft'][:, None], d, ROUGH[:, None]); alone = O.sum(1).max()
    for c, nm in CALL[2:]: O, U = inday(Gq, np.column_stack([L['soft'], L[c]]), d, PP); t = O.sum(1); i = t.argmax(); looked += 1; print('    soft light %+.1f with %-24s %+.1f: gain %+.0f' % (PP[i][0], nm, PP[i][1], t[i] - alone))
    seeds = np.arange(200).reshape(8, 25); real = best(Gq, L['soft'], d, PP=ROUGH)[1]
    with ProcessPoolExecutor(CORES) as p: z = np.concatenate(list(p.map(turned, [(Gq, L['soft'], d, s) for s in seeds])))
    print('\nCHANCE: the soft light handed round inside each day (200 times) gains %.0f in the middle and %.0f at most; the real one %.0f' % (np.median(z), z.max(), real)); print('\nBY KIND OF SILENCE, soft light as the caller:')
    for nm, k in (('HARD, 16 of 100 or more', hd >= EDGE16), ('SOFT, under 16', hd < EDGE16), ('after a tick', af == 'tick'), ('after another stretch', af == 'other'), ('nothing in the 30 s before', af == 'nothing')): r = best(Gq[k], L['soft'][k], d[k], g); looked += 1; print('    %-28s %5d blocks on %3d days: power %+.2f [%+.2f, %+.2f], gain %6.0f over steady\'s %.0f; helps on %d days by %.0f, hurts on %d by %.0f' % (nm, k.sum(), len(set(d[k])), r[0], *r[8:], r[1], r[7], *r[2:6]))
    print('\nTHE STANDING BEAT BY THE SAME READER:')
    for lo, hi in ((0, 99), (0, 6), (6, 10), (10, 99)): k = (np.exp(L2['soft']) >= lo) & (np.exp(L2['soft']) < hi); r = best(G2[k][:, W6], L2['soft'][k], d2[k], g); looked += 1; print('    soft light %2d to %2d: %5d blocks on %3d days: power %+.2f [%+.2f, %+.2f], gain %.0f over steady\'s %.0f' % (lo, hi, k.sum(), len(set(d2[k])), r[0], *r[8:], r[1], r[7]))
    p = P0; near_ = np.exp(L2['soft']) >= 6; U2, T2 = lined(G2[near_][:, W6], L2['soft'][near_], p, d2[near_]); print('\nIS IT THE SAME CLOCK? the silent hump\'s pitch over the pitch of the same day\'s standing beat at the same soft light (power %.2f, standing blocks with soft light 6 or more)' % p)
    for nm, k in (('HARD, 16 of 100 or more', hd >= EDGE16), ('SOFT, under 16', hd < EDGE16), ('after a tick', af == 'tick'), ('no tick before', af != 'tick')):
        U1, T1 = lined(Gq[k], L['soft'][k], p, d[k]); K, O, D = same(T1, U1, T2, U2); t = O.sum(1); i = t.argmax(); w = K[(again(D, g) @ O.T).argmax(1)]; free = sum(T1[list(U1).index(x)].max() for x in D); looked += 1; print('    %-28s x%.2f [%.2f, %.2f] on %d days with both; gain %.0f there, %.0f at x1.00, %.0f with every day\'s pitch free' % (nm, K[i], *np.quantile(w, [.025, .975]), len(D), t[i], t[np.argmin(abs(K - 1))], free))
    k = hd >= EDGE16; U1, T1 = lined(Gq[k], L['soft'][k], p, d[k]); t0, ta, tb, m = dealt(T1, U1, T2, U2, g); looked += 1; print('    HARD, with another day\'s standing beat in place of its own, best factor found again, 2000 deals: %.0f in the middle, %.0f at most, as much as its own (%.0f) in %.4f; whole moods of days dealt (%d of them): %.0f, %.0f at most, %.4f' % (np.median(ta), ta.max(), t0, np.mean(ta >= t0), m, np.median(tb), tb.max(), np.mean(tb >= t0)))
    own = {u: LP[T2[i].argmax()] for i, u in enumerate(U2)}; rl = {b['day']: b['rel'] for b in B}; z = LP[T1.argmax(1)]; x1 = np.array([own.get(u, np.nan) for u in U1]); x2 = np.array([np.log(rl[u]) for u in U1]); from_ = SI()['rank']; print('\nFROM DAY TO DAY, one vote a day, the pitch at soft light 10 in the HARD silences (%d days, no day left out for being faint): with the day\'s standing beat at soft light 10 rank %+.2f (%.4f) on %d days; with the day\'s release beat %+.2f (%.4f) on %d' % (len(U1), *from_(x1, z, U1, g), *from_(x2, z, U1, g))); looked += 2
    print('\n    day by day (gain 20 or more is printed, the rest summed; all are in the file of mode stretch)'); rest = []
    for i, u in enumerate(U1):
        j = T1[i].argmax()
        if T1[i][j] < 20: rest.append(T1[i][j]); continue
        print('    %d: %5.2f a second at soft light 10, gain %5.0f, %3d blocks; standing beat %s; release beat %s' % (u, PITCH[j], T1[i][j], (d[k] == u).sum(), '%.2f' % np.exp(own[u]) if u in own else 'none that day', '%.2f' % rl[u] if np.isfinite(rl[u]) else 'none'))
    print('    %d more days with gains of %s' % (len(rest), ' '.join('%.0f' % v for v in rest))); print('\nthings looked at: %d' % looked)
def called(B, L, B2, L2, G2):
    None
    k = np.exp(L2['soft']) >= 6; U2, T2 = lined(G2[k][:, W6], L2['soft'][k], P0, L2['day'][k]); n = {u: (L2['day'][k] == u).sum() for u in U2}; c = {u: LP[T2[i].argmax()] for i, u in enumerate(U2) if n[u] >= 5}; all_ = LP[T2.sum(0).argmax()]; f = lambda L: np.array([c.get(x, all_) for x in L['day']]) + P0 * (L['soft'] - TEN); return f(L), f(L2), float(np.exp(all_)), len(c)
say = lambda r: '%+.2f [%+.2f, %+.2f], %4d blocks, %3d days (pooled %+.2f)' % r
SHARE = (0, .06, .08, .09, .10, .11, .12, .13, .14, .15, .16, .17, .18, .19, .20, .22, .24, .27, .31, .36, .6)
def two():
    None
    B, a, e, G, L, M, led = load(('silent',)); B2, a2, e2, G2, L2, M2, _ = load(('deep', 'quiet'), ('soft', 'hard', 'slow', 'unread')); lf, lf2, all_, own = called(B, L, B2, L2, G2); return B, a, e, G, L, M, led, lf, B2, a2, e2, G2, L2, M2, lf2, all_, own
if mode == 'strength':
    g = np.random.default_rng(2); B, a, e, G, L, M, led, lf, B2, a2, e2, G2, L2, M2, lf2, all_, own = two(); A, E = signed(a[:, W6], e[:, W6], lf); A2, E2 = signed(a2[:, W6], e2[:, W6], lf2); d, d2 = L['day'], L2['day']; hd, hd2 = np.array([b['hard'] for b in B]), np.array([b['hard'] for b in B2]); af = np.array([b['after'] for b in B]); so, so2 = np.exp(L['soft']), np.exp(L2['soft']); looked = 0
    print('HOW BIG THE BEAT IS, in 100 parts of the light, at the pitch its soft light calls for (%.2f a second at soft light 10 when the day has no standing beat of its own, the day\'s own number on %d days). Sign kept: below zero = nothing there. One vote a day; brackets are days redrawn, not proven' % (all_, own)); ledger('silent stretches of the record', *led, show=False)
    print('\nBY HARD SHARE: silent | standing')
    for lo, hi in zip(SHARE, SHARE[1:]): k, k2 = (hd >= lo) & (hd < hi), (hd2 >= lo) & (hd2 < hi); looked += 2; print('    %2.0f to %2.0f of 100: %s | %s' % (100 * lo, 100 * hi, say(mean(A[k], E[k], d[k])) if k.sum() > 2 else '%d blocks' % k.sum(), say(mean(A2[k2], E2[k2], d2[k2])) if k2.sum() > 2 else '%d blocks' % k2.sum()))
    print('\nTHE TICK OR THE LIGHT? silences after a tick, after another stretch, after nothing, side by side at the same hard share')
    for lo, hi in ((0, .16), (.16, 1), (0, .08), (.08, .10), (.10, .12), (.12, .14), (.14, .16), (.16, .20), (.20, .24), (.24, 1)):
        o = []
        for w in ('tick', 'other', 'nothing'): k = (hd >= lo) & (hd < hi) & (af == w); looked += 1; o.append(w + ' ' + (say(mean(A[k], E[k], d[k])) if k.sum() > 2 else '%d blocks' % k.sum()))
        print('    %2.0f to %3.0f of 100: ' % (100 * lo, 100 * hi) + ' | '.join(o))
    st = {}; [st.setdefault(b['id'], []).append((b['hard'], b['after'], b['day'])) for b in B]; hs = {i: (np.median([x[0] for x in v]), v[0][1], v[0][2]) for i, v in st.items()}
    print('\nHOW MANY SILENCES ARE WHICH: '); [print('    %-22s %4d stretches, %4d of them with 16 of 100 or more of their light hard (%d days)' % (nm, sum(v[1] == w for v in hs.values()), sum(v[1] == w and v[0] >= EDGE16 for v in hs.values()), len({v[2] for v in hs.values() if v[1] == w and v[0] >= EDGE16}))) for w, nm in (('tick', 'after a tick'), ('other', 'after another stretch'), ('nothing', 'nothing in 30 s before'))]
    print('\nTHE SAME PITCH, THE SAME HARD SHARE: silent | standing, soft light 6 or more')
    for f0, f1 in ((4, 5), (5, 6), (6, 7), (7, 8), (8, 9), (9, 13)):
        for lo, hi in ((.16, .20), (.20, .24), (.24, .30)): k, k2 = (np.exp(lf) >= f0) & (np.exp(lf) < f1) & (hd >= lo) & (hd < hi) & (so >= 6), (np.exp(lf2) >= f0) & (np.exp(lf2) < f1) & (hd2 >= lo) & (hd2 < hi) & (so2 >= 6); looked += 2; print('    %2d to %2d a second, hard %2.0f to %2.0f: %s | %s' % (f0, f1, 100 * lo, 100 * hi, say(mean(A[k], E[k], d[k])) if k.sum() > 2 else '%d blocks' % k.sum(), say(mean(A2[k2], E2[k2], d2[k2])) if k2.sum() > 2 else '%d blocks' % k2.sum()))
    print('\nWHERE THE CLOCK STOPS. Squared swing = slope x (hard share - edge) above the edge and nothing below it, one edge for every day, soft light 6 or more, one vote a block with 4 in 100 of day-to-day scatter allowed')
    ED = np.arange(.08, .26, .005)
    for nm, (Y, S_, H_, D_) in (('silent and standing together', [np.concatenate([p[so >= 6], q[so2 >= 6]]) for p, q in ((A, A2), (E, E2), (hd, hd2), (d, d2))]), ('silent alone', [p[so >= 6] for p in (A, E, hd, d)]), ('standing alone', [p[so2 >= 6] for p in (A2, E2, hd2, d2)])):
        U, i = np.unique(D_, return_inverse=True); w = 1 / np.hypot(S_, 4) ** 2; q = [np.clip(H_ - x, 0, .12) for x in ED]; xy, xx, yy = np.array([np.bincount(i, w * z * Y) for z in q]), np.array([np.bincount(i, w * z * z) for z in q]), np.bincount(i, w * Y * Y); lossf = lambda m: (yy @ m) - (xy @ m) ** 2 / np.maximum(xx @ m, 1e-9); t = lossf(np.ones(len(U))); b_ = ED[np.array([lossf(m).argmin() for m in again(U, g)])]; j = t.argmin(); looked += 1; print('    %-28s edge at %.1f of 100 of the light hard [%.1f, %.1f]; 4 points above it the beat holds %.1f in 100' % (nm, 100 * ED[j], *(100 * np.quantile(b_, [.025, .975])), root(.04 * (xy[j].sum() / xx[j].sum()))))
    print('\nBY COLOR: the swing of each band at the same pitch, 16 of 100 or more hard, soft light 6 or more')
    for j, nm in ((0, 'soft'), (1, 'middle'), (2, 'hard'), (3, 'all light')):
        x, y = tables(B, j)[:2] if j < 3 else (a, e), tables(B2, j)[:2] if j < 3 else (a2, e2); o = []
        for (u, v), l, k, dd in ((x, lf, (hd >= EDGE16) & (so >= 6), d), (y, lf2, (hd2 >= EDGE16) & (hd2 < .27) & (so2 >= 6), d2), (x, lf, (hd < EDGE16) & (af == 'tick'), d), (x, lf, (hd < EDGE16) & (af != 'tick'), d)): p, s = signed(u[:, W6], v[:, W6], l); looked += 1; o.append(say(mean(p[k], s[k], dd[k])))
        print('    %-9s hard silences %s | standing %s | soft silences after a tick %s | other soft silences %s' % (nm, *o))
    print('\nthings looked at: %d' % looked)
if mode == 'slow':
    g = np.random.default_rng(6); S = SI(); T = S['table'](); L = slowest(); K3, h = kindof(); d = np.array([t['day'] for t in T]); kd = np.array([t['kind'] for t in T]); n = np.array([t['n'] for t in T]); lg = lambda v: np.log(np.clip(v, .05, None)); f = lg(L[:, 0]); C = (('soft light', lg(L[:, 4])), ('middle light', lg(L[:, 5])), ('hard light', lg(L[:, 6])), ('all light', lg(L[:, 4:7].sum(1))), ('hard share', lg(h)), ('its own swing', lg(L[:, 1]))); looked = 0; V = S['V']; sil = kd == 'silent'; ids = ['%s@%d' % (t['obs'], t['a']) for t in T]
    print('THE SLOW BEAT, one strongest hump a stretch, read in pieces of 32 s'); ledger('stretches with a beat under %.1f a second' % TOPSLOW, [i for i, k in zip(ids, L[:, 0] < TOPSLOW) if k], [i for i, k in zip(ids, K3 == 'slow') if k], {'swings under %d in 100 or gains under %d: the slow side of a smooth flicker, read below too' % (SWING, SURE): {i: '%.2f a second, %.1f in 100, gain %.0f' % tuple(x[:3]) for i, k, x in zip(ids, (L[:, 0] < TOPSLOW) & ~isslow(*L.T[:3]), L) if k}, 'as strong, but in softer light: listed below': {i: '%.2f a second, %.1f in 100, hard share %.2f' % (*x[:2], s) for i, k, x, s in zip(ids, isslow(*L.T[:3]) & (K3 != 'slow'), L, h) if k}}, show=False); ODD = isslow(*L.T[:3]) & (K3 != 'slow')
    for nm, k in (('SLOW and filed as silent', (K3 == 'slow') & sil), ('SLOW and followed by the first tracker', (K3 == 'slow') & ~sil), ('both', K3 == 'slow'), ('under %.1f a second but fainter (left out above)' % TOPSLOW, (L[:, 0] < TOPSLOW) & ~isslow(*L.T[:3])), ('all of them and the fainter too', L[:, 0] < TOPSLOW)):
        print('\n%s: %d stretches on %d days, %.2f a second on the middle day (%.2f to %.2f)' % (nm, k.sum(), len(set(d[k])), np.exp(np.median(V(f[k], d[k]))), L[k, 0].min(), L[k, 0].max())); print('   its pitch from day to day: rank (chance, moods handed round), power [moods drawn again, not proven] | inside a day: power (chance)')
        for c, x in C:
            r = S['rank'](x[k], f[k], d[k], g); b = lambda i, x=x, k=k: float(np.polyfit(V(x[k][i], d[k][i]), V(f[k][i], d[k][i]), 1)[0]); m = S['redrawn'](b, d[k], g, 400); q = S['RE']()['shuffledin'](f[k], x[k][:, None], 0, d[k], g, 1000); looked += 2; print('      %-14s %+.2f (%.4f), %+.2f [%+.2f, %+.2f] | %+.2f (%.4f) on %d days' % (c, *r[:2], b(np.arange(k.sum())), *m, q[0][0], q[1], q[2]))
    k = (K3 == 'slow') & sil; print('\nEVERY DAY WITH A SLOW BEAT FILED AS SILENT: day, stretches, seconds, pitch, swing, light soft / middle / hard, what the first tracker said'); low = np.array([t['low'] for t in T])
    for u in sorted(set(d[k])): q = k & (d == u); print('   %d  %2d  %6.0f s  %.2f a second  %4.1f in 100  %.1f / %.1f / %.1f  %.2f' % (u, q.sum(), n[q].sum(), np.exp(np.median(f[q])), np.median(L[q, 1]), *np.median(L[q, 4:7], 0), np.median(low[q])))
    print('\nAS STRONG, BUT IN SOFTER LIGHT (under %d of 100 hard), one by one: slow waves of short bright stretches, and slow companions under a faint fast beat' % (100 * HARDEST)); [print('   %d %-20s %5d s, %-8s hard share %2.0f | %.2f a second, %.1f in 100, gain %.0f' % (d[i], T[i]['obs'], n[i], T[i]['kind'], 100 * h[i], *L[i, :3])) for i in np.flatnonzero(ODD)]
    print('\nthings looked at: %d' % looked)
def ties(B, lf, half=1 / 6., col=2):
    None
    C = pieces()[1]; O = np.zeros((len(B), 2), complex)
    for i, b in enumerate(B): z = np.asarray(C[np.sort(b['k'])][:, col:col + 2], np.float64).sum(0); z = (z[0] + 1j * z[1]) * NB; f = np.exp(lf[i]); r = FR / f; m, s = abs(r - 1) <= half, ((r >= .55) & (r <= .8)) | ((r >= 1.25) & (r <= 1.8)); O[i] = z[m].sum(), z[s].sum() * NB[m].sum() / max(NB[s].sum(), 1)
    return O
def lag(z, d, f, g):
    None
    U, i = np.unique(d, return_inverse=True); v = np.bincount(i, z.real, len(U)) + 1j * np.bincount(i, z.imag, len(U)); p = lambda x: -100 * np.angle(x) / 2 / np.pi; m = float(np.exp(np.average(np.log(f)))); q = [p(v[k].sum()) for k in g.integers(0, len(U), (1000, len(U)))]; return p(v.sum()), *np.quantile(q, [.025, .975]), 10 * p(v.sum()) / m, m, len(z), len(U)
if mode == 'tie':
    g = np.random.default_rng(3); B, a, e, G, L, M, led, lf, B2, a2, e2, G2, L2, M2, lf2, all_, own = two(); hd, hd2 = np.array([b['hard'] for b in B]), np.array([b['hard'] for b in B2]); looked = 0; f, f2 = np.exp(lf), np.exp(lf2); ledger('silent stretches of the record', *led, show=False); SLOWS = [b for b in blocks(('silent',))[0] if b['k3'] == 'slow']; SL = slowest(); lf3 = np.log(SL[[b['row'] for b in SLOWS], 0]); d3 = np.array([b['day'] for b in SLOWS])
    print('SOFT LIGHT BEHIND THE OTHER LIGHT at the beat\'s pitch, 100 parts of a beat (minus = soft first). The beat\'s own = what stands over the flicker either side of it. Brackets are days redrawn, not proven')
    def one(z, k, d, x):
        if k.sum() < 3: return '%d blocks' % k.sum()
        r, s = lag(z[k, 0] - z[k, 1], d[k], x[k], g), lag(z[k, 0], d[k], x[k], g); return '%+5.1f [%+.1f, %+.1f] = %+.1f ms (with the flicker in %+.1f), %4d blocks on %3d days' % (*r[:4], s[0], *r[5:])
    for col, nm in ((2, 'hard'), (0, 'middle')):
        Z, Z2, Z3 = ties(B, lf, col=col), ties(B2, lf2, col=col), ties(SLOWS, lf3, col=col); print('  against the %s light' % nm)
        for lo, hi in ((2, 3), (3, 4), (4, 5), (5, 6), (6, 7), (7, 8), (8, 9), (9, 13)): looked += 2; print('    %2d to %2d a second: HARD silences %s | standing %s' % (lo, hi, one(Z, (hd >= EDGE16) & (f >= lo) & (f < hi), L['day'], f), one(Z2, (f2 >= lo) & (f2 < hi) & (hd2 >= EDGE16), L2['day'], f2)))
        for lo, hi in ((.35, .7), (.7, 1), (1, 1.5), (1.5, 2.6)): looked += 1; print('    %.2f to %.2f a second: SLOW silences %s' % (lo, hi, one(Z3, (np.exp(lf3) >= lo) & (np.exp(lf3) < hi), d3, np.exp(lf3))))
    print('\nthings looked at: %d' % looked)
def topline(P, n, s, draws, g):
    None
    A, E, M = tabled(P, n); sh = n[:, None] * NU; c = np.clip((LP[None] + P0 * (s - np.average(s, weights=n))[:, None] - LP[0]) / STEP, 0, len(LP) - 1.001); i = c.astype(int); f = c - i; r = np.arange(len(n))[:, None]; tot = lambda G: (G[..., r, i] * (1 - f) + G[..., r, i + 1] * f).sum(-2)
    T = tot(gains(A, E).transpose(1, 0, 2)); q, j = np.unravel_index(T.argmax(), T.shape); p = np.clip(LP[j] + P0 * (s - np.average(s, weights=n)), LP[0], LP[-1]); X = (M[None] * g.gamma(sh, size=(draws,) + M.shape) / sh).reshape(-1, len(FU)); a, e, _ = tabled(X, np.tile(n, draws)); W_ = gains(a, e).reshape(draws, len(n), len(SHARP), -1).transpose(0, 2, 1, 3); return T[q, j], int(q), int(j), at(A[:, q], p), at(E[:, q], p), float(np.mean(tot(W_).reshape(draws, -1).max(1) >= T[q, j]))
def lines(a): return [topline(P, n, s, 100, np.random.default_rng(seed)) for P, n, s, seed in a]
if mode == 'stretch':
    B, a, e, G, L, M, led, lf, B2, a2, e2, G2, L2, M2, lf2, all_, own = two(); ledger('silent stretches of the record', *led, show=False); A, E = signed(a[:, W6], e[:, W6], lf); I = collections.OrderedDict(); [I.setdefault(b['id'], []).append(i) for i, b in enumerate(B)]; pw = powered(B); jobs = [(pw[v], np.array([B[i]['n'] for i in v], float), L['soft'][v], j) for j, v in enumerate(I.values())]
    with ProcessPoolExecutor(CORES) as p: R = [r for c in p.map(lines, [jobs[i:i + 40] for i in range(0, len(jobs), 40)]) for r in c]
    T = {'%s@%d' % (t['obs'], t['a']): t for t in SI()['table']() if t['kind'] == 'silent'}; SL = slowest(); K3 = kindof()[0]; row = {'%s@%d' % (t['obs'], t['a']): i for i, t in enumerate(SI()['table']())}; SB = {}; [SB.setdefault(b['id'], b) for b in blocks(('silent',))[0]]; O = []; sl = lambda i: (K3[row[i]],) + tuple('' if not np.isfinite(v) else '%.2f' % v for v in SL[row[i], :2]) + ('' if not np.isfinite(SL[row[i], 2]) else '%.0f' % SL[row[i], 2],)
    h = ('pointing', 'day', 'from_s', 'seconds', 'kind', 'slow_pitch', 'slow_swing_in_100', 'slow_gain', 'before', 'seconds_since_the_tick', 'soft_light', 'middle_light', 'hard_light', 'hard_share', 'hump_pitch', 'hump_width_over_pitch', 'hump_swing_in_100', 'gain', 'chance_with_no_hump', 'pitch_its_soft_light_calls_for', 'swing_there_in_100', 'error_squared_swing_there', 'pieces_of_8s')
    with open(OUTF, 'w') as f:
        f.write('# GRS 1915+105: every silent stretch of the record and the beat in it, by grs1915_hump.py stretch. kind: soft = no beat of size, hard = the faint beat, slow = a beat under 2.6 a second that the first tracker could not follow, unread = holes in the light left the first tracker nothing to read. Light in 1e-12 J a square meter a second, background off. Swing: with its sign, below zero = nothing there\n' + '\t'.join(h) + '\n')
        for (i, v), r in zip(I.items(), R):
            t, n = T[i], np.array([B[j]['n'] for j in v]); m = lambda f_: float(np.average([f_(B[j]) for j in v], weights=n)); w = 1 / E[v] ** 2; u = np.array([unit(B[j]) for j in v]); x, y = r[3] * u, r[4] * u; hs = m(lambda b: b['E'][2]) / m(lambda b: b['light']); q = root((x / y ** 2).sum() / (1 / y ** 2).sum()); O.append((hs, B[v[0]]['after'], r[5], r[0], PITCH[r[2]], q, float(np.exp(np.mean(lf[v]))), t['day'], n.sum(), i))
            f.write('\t'.join(map(str, (t['obs'], t['day'], t['a'], '%d' % t['n'], *sl(i), B[v[0]]['after'], '%.0f' % (B[v[0]]['since'] - B[v[0]]['into']) if np.isfinite(B[v[0]]['since']) else '', *['%.2f' % m(lambda b, k=k: b['E'][k]) for k in range(3)], '%.3f' % hs, '%.2f' % PITCH[r[2]], '%.2f' % (1 / SHARP[r[1]]), '%.2f' % q, '%.1f' % r[0], '%.2f' % r[5], '%.2f' % np.exp(np.mean(lf[v])), '%.2f' % root((A[v] * w).sum() / w.sum()), '%.2f' % w.sum() ** -.5, int(n.sum())))) + '\n')
        for i in sorted(set(T) - set(I)): t, b = T[i], SB.get(i); f.write('\t'.join(map(str, (t['obs'], t['day'], t['a'], '%d' % t['n'], *sl(i), b['after'] if b else '', '', *['%.2f' % v for v in SL[row[i], 4:7]], '%.3f' % kindof()[1][row[i]]) + ('',) * 8 + (0 if not b else '',))) + '\n')
    print('written: grs1915_hump.tsv, %d rows: %d read by the faint reader, %d slow beats, %d never read by the first tracker, and %d with no whole 8 s of light at its end' % (len(T), len(O), *[(K3[[row[i] for i in T]] == w).sum() for w in ('slow', 'unread')], len(blocks(('silent',))[1]))); hs, cc, gn = np.array([o[0] for o in O]), np.array([o[2] for o in O]), np.array([o[3] for o in O]); af = np.array([o[1] for o in O]); r = np.array([o[4] / o[6] for o in O])
    print('\nSTRETCHES WITH A HUMP NO EMPTY DRAW OF 100 REACHES, whatever its pitch (chance gives about 1 in 100), by hard share and by what came before:')
    for lo, hi in ((0, .08), (.08, .10), (.10, .12), (.12, .14), (.14, .16), (.16, .18), (.18, .20), (.20, .24), (.24, 1)):
        k = (hs >= lo) & (hs < hi); s_ = k & (cc == 0); print('    hard %2.0f to %3.0f of 100: %4d of %4d (%s) | at the pitch its soft light calls for, within a tenth: %d; slower: %d; faster: %d' % (100 * lo, 100 * hi, s_.sum(), k.sum(), ', '.join('%s %d of %d' % (w, (s_ & (af == w)).sum(), (k & (af == w)).sum()) for w in ('tick', 'other', 'nothing')), (s_ & (abs(np.log(r)) <= .1)).sum(), (s_ & (r < .9)).sum(), (s_ & (r > 1.1)).sum()))
    print('\nTHE 40 THAT GAIN MOST'); [print('    %-24s day %d, %4d s, after %-7s hard share %2.0f | hump %5.2f a second, %.1f in 100, gain %5.0f; its soft light calls for %5.2f' % (o[9], o[7], 8 * o[8], o[1], 100 * o[0], o[4], o[5], o[3], o[6])) for o in sorted(O, key=lambda o: -o[3])[:40]]
MORE = np.linalg.qr(np.column_stack([np.ones(len(FU)), FU ** -.5, 1 / FU, FU ** -2., FU ** .5]))[0]
MORES = lambda more: (MORE, *squares(MORE), 1.2) if more else ()
def perday(G, d): U, i = np.unique(d, return_inverse=True); T = np.zeros((len(U),) + G.shape[1:]); np.add.at(T, i, G); return T
def halves(a, e, d, pick=None, read=None):
    None
    O = []
    for u in np.unique(d):
        j = np.flatnonzero(d == u); W_ = [(j[s::2], j[1 - s::2]) for s in (0, 1)] if pick is None else [(j[pick[j]], j[read[j]])]
        for x, y in W_:
            if not len(x) or not len(y): continue
            C = gains(a[x], e[x]).sum(0); q, p = np.unravel_index(C.argmax(), C.shape); w = 1 / e[y, q, p] ** 2; O.append((u, q, p, (a[y, q, p] * w).sum() / w.sum(), w.sum() ** -.5, len(j)))
    return np.array(O)
def voted(O, g):
    None
    U, i = np.unique(O[:, 0], return_inverse=True); v = np.bincount(i, O[:, 3]) / np.bincount(i); z = np.bincount(i, O[:, 3] / O[:, 4]) / np.bincount(i); q = [root(np.median(v[k])) for k in g.integers(0, len(U), (1000, len(U)))]; return '%+.2f in 100 [%+.2f, %+.2f] on the middle one of %d days; over 3 errors on %d of them' % (root(np.median(v)), *np.quantile(q, [.025, .975]), len(U), (z > 3).sum())
def empty(a):
    None
    seed, M, n, u, d, more, s, tick = a; g = np.random.default_rng(seed); X = M
    if s: U, i = np.unique(d, return_inverse=True); X = M + (s ** 2 / u)[:, None] * lor(FU[None], np.exp(g.uniform(np.log(3), np.log(9), len(U)))[i][:, None], 3.)
    sh = n[:, None] * NU; A, E, _ = tabled(X * g.gamma(sh) / sh, n, *MORES(more)); T = perday(gains(A, E), d); A, E = A * u[:, None, None], E * u[:, None, None]; return T.reshape(len(T), -1).max(1), T.max(2).sum(0), halves(A, E, d), halves(A, E, d, ~tick, tick), halves(A[tick], E[tick], d[tick])
def agree(p, v, d, g, n=2000):
    None
    f = lambda x: int((abs(np.log(p / x)) < .1).sum()); se = SI()['RE']()['seasons'](d); M = [np.flatnonzero(se == k) for k in range(se.max() + 1)]; r = [f(np.roll(v[np.concatenate([M[k] for k in g.permutation(len(M))])], g.integers(len(v)))) for _ in range(n)]; return f(v), np.median(r), np.mean(np.array(r) >= f(v))
if mode == 'soft':
    g = np.random.default_rng(8); B, a, e, G, L, M, led, lf, B2, a2, e2, G2, L2, M2, lf2, all_, own = two(); ledger('silent stretches of the record', *led, show=False); hd = np.array([b['hard'] for b in B]); k = np.flatnonzero(hd < EDGE16); K = [B[i] for i in k]; d = L['day'][k]; n = np.array([b['n'] for b in K], float); u = np.array([unit(b) for b in K]); P = powered(K); U = np.unique(d); m = lambda v: np.array([np.median(v[d == x]) for x in U]); tick = np.array([b['after'] for b in K]) == 'tick'; looked = 0; N = 60; OUT = {}
    print('IS ANYTHING LEFT IN THE SOFT SILENCES (under %d of 100 hard)? %d blocks on %d days. One hump a day, its pitch standing still whatever the light does, any pitch from 2 to 13 a second and any of four widths' % (100 * EDGE16, len(K), len(U)))
    for more, nm in ((False, '4 parts, as everywhere above'), (True, '5 parts, so that a bend of the fall is not called a hump')):
        A, E, X = tabled(P, n, *MORES(more)); T_ = perday(gains(A, E), d); t = T_.reshape(len(U), -1).max(1); q, p = np.unravel_index(T_.reshape(len(U), -1).argmax(1), T_.shape[1:])
        with ProcessPoolExecutor(CORES) as z: R = list(z.map(empty, [(j, X, n, u, d, more, 0, tick) for j in range(N)])); H1 = list(z.map(empty, [(500 + j, X, n, u, d, more, s, tick) for s in (1., 2.) for j in range(12)]))
        c = np.mean([r[0] >= t for r in R], 0); au, eu = A * u[:, None, None], E * u[:, None, None]; O = halves(au, eu, d); looked += 8; OUT[more] = (c, q, p, t, O)
        print('\n  THE SMOOTH FALL IN %s' % nm); print('    gain by width (%s of the pitch): %s; the same blocks drawn again with no hump, %d times: %s, at most %s' % (', '.join('%.2f' % (1 / s) for s in SHARP), ' '.join('%.0f' % x for x in T_.max(2).sum(0)), N, ' '.join('%.0f' % x for x in np.median([r[1] for r in R], 0)), ' '.join('%.0f' % x for x in np.max([r[1] for r in R], 0))))
        print('    days whose hump no empty draw reaches: %d of %d, where chance gives %.0f; %s' % ((c == 0).sum(), len(U), len(U) / (N + 1), ', '.join('%d of them %.2f wide' % (((c == 0) & (q == j)).sum(), 1 / s) for j, s in enumerate(SHARP))))
        print('    CHOSEN ON HALF A DAY, READ ON THE OTHER HALF, every day with two blocks or more: %s' % voted(O, g)); print('       in the empty draws: %s' % voted(np.concatenate([r[2] for r in R[:1]]), g)); [print('       planted %d in 100, a third of its pitch wide, one pitch a day: %s' % (s, voted(H1[j][2], g))) for s, j in ((1, 0), (2, 12))]
        for j, s in enumerate(SHARP): z = O[:, 1] == j; print('       chosen %.2f wide: %s' % (1 / s, voted(O[z], g))) if z.sum() > 5 else None
        print('    THE TICK: chosen on the day\'s soft silences with no tick before them, read on those after a tick: %s' % voted(halves(au, eu, d, ~tick, tick), g)); print('              chosen on those after a tick, read on the others: %s' % voted(halves(au, eu, d, tick, ~tick), g)); print('              after a tick alone, by halves: %s' % voted(halves(au[tick], eu[tick], d[tick]), g))
        sz = lambda O: root(np.median(np.bincount(np.unique(O[:, 0], return_inverse=True)[1], O[:, 3]) / np.bincount(np.unique(O[:, 0], return_inverse=True)[1]))); f3 = lambda v: '%+.2f (%+.2f to %+.2f)' % (np.median(v), min(v), max(v)); print('              through the same two doors, middle day: empty draws %s and %s; planted 1 in 100 in every silence %s and %s; planted 2 in 100 %s and %s' % tuple(f3([sz(r[i]) for r in v]) for v in (R, H1[:12], H1[12:]) for i in (3, 4)))
    near_ = np.exp(L2['soft']) >= 6; U2, T2 = lined(G2[near_][:, W6], L2['soft'][near_], P0, L2['day'][near_]); st = dict(zip(U2, PITCH[T2.argmax(1)])); so = m(np.exp(L['soft'][k])); s_ = np.array([st.get(x, np.nan) for x in U]); V_ = (('soft light', so), ('hard light', m(np.exp(L['hardlight'][k]))), ('hard share', m(hd[k])), ('the day\'s standing beat at soft light 10', s_), ('that beat carried to this soft light', s_ * (so / 10) ** P0), ('release beat', m(np.array([b['rel'] for b in K]))))
    print('\n  WHAT ITS PITCH GOES WITH FROM DAY TO DAY: rank (chance, moods of days handed round); how many days agree within a tenth (what dealing whole moods of days gives in the middle, and how often as many)')
    for more, nm in ((False, '4 parts'), (True, '5 parts')):
        c, q, p, t, O = OUT[more]
        for w_, z in (('every day', c >= 0), ('days no empty draw reaches', c == 0), ('of those, a third of the pitch wide or narrower', (c == 0) & (q > 0)), ('of those, two thirds wide', (c == 0) & (q == 0))):
            print('    %s, %s: %d days, %.2f a second on the middle one, half between %.2f and %.2f' % (nm, w_, z.sum(), np.median(PITCH[p[z]]), *np.quantile(PITCH[p[z]], [.25, .75])))
            for x, v in V_: y = z & np.isfinite(v); r = SI()['rank'](np.log(v[y]), np.log(PITCH[p[y]]), U[y], np.random.default_rng(2)); looked += 1; print('       %-42s %+.2f (%.4f) on %3d days, %d within a tenth (%.0f, %.4f)' % (x, *r[:2], y.sum(), *agree(PITCH[p[y]], v[y], U[y], np.random.default_rng(3))))
    print('\n  DOES IT MOVE WITH THE SOFT LIGHT INSIDE A DAY? power, gain over a pitch that stands still, 4 parts; split by whether the day also holds a standing beat (nothing here is picked by what the silences show)')
    for w_, z in (('days with a standing beat', np.isfinite(s_)), ('days without one', ~np.isfinite(s_))):
        y = z[np.searchsorted(U, d)]
        for j, s in enumerate(SHARP): r = best(G[k][y][:, j], L['soft'][k][y], d[y], g if j < 3 else None); looked += 1; print('       %-26s %.2f wide: %+.2f%s, gain %.0f over steady\'s %.0f; helps on %d days, hurts on %d, of %d' % (w_, 1 / s, r[0], ' [%+.2f, %+.2f]' % tuple(r[8:]) if j < 3 else '', r[1], r[7], r[2], r[4], r[6]))
    c, q, p, t, O = OUT[True]; print('\n  THE 40 DAYS THAT GAIN MOST (5 parts): day, blocks, pitch, width, swing on the half that did not choose, soft light, hard share, the day\'s own beat carried to this light')
    for j in np.argsort(-t)[:40]: z = O[:, 0] == U[j]; print('     %d %4d | %5.2f a second, %.2f wide, %s in 100, gain %4.0f | %4.1f, %2.0f of 100 | %s' % (U[j], (d == U[j]).sum(), PITCH[p[j]], 1 / SHARP[q[j]], '%+.1f' % root(O[z, 3].mean()) if z.any() else ' one block', t[j], so[j], 100 * m(hd[k])[j], '%.2f' % (s_[j] * (so[j] / 10) ** P0) if np.isfinite(s_[j]) else 'no standing beat'))
    print('\nthings looked at: %d' % looked)
def beating(g, rate, f0, q, s, red, late, n=8, seg=SEG):
    None
    m = n * seg * FS; f = np.fft.rfftfreq(m, 1 / FS); w = lambda S: np.fft.irfft((g.standard_normal(len(f)) + 1j * g.standard_normal(len(f))) * np.sqrt(S), m); norm = lambda x, r: x / x.std() * r / 100 if r else 0 * x; b = norm(w(np.where(f > 0, lor(f, f0, q), 0)), s); slow = norm(w(np.where((f > .02) & (f < 30), 1 / np.maximum(f, .02) ** 1.3, 0)), red); y = b + slow; F = np.fft.rfft(y); soft = np.fft.irfft(F * np.exp(-2j * np.pi * f * late), m); lam = np.clip(1 + np.array([soft, y, y]), .01, None) * np.asarray(rate)[:, None] / FS; X = g.poisson(lam).astype(float); return [X[:, i * seg * FS:(i + 1) * seg * FS] for i in range(n)]
def planted(a):
    None
    seed, rates, f0, q, s, late = a; g = np.random.default_rng(seed); z = [[powers(x) for x in beating(g, r, f0, q, s, 4., late)] for r in rates]; P = np.array([np.mean([x[0][3] for x in v], 0) for v in z]); u = np.array([1e4 / r.sum() for r in rates])[:, None, None]; A, E, _ = tabled(P[:, USE], np.full(len(z), 8.)); G = gains(A, E)[:, W6]; A, E = A * u, E * u; C = np.array([np.sum([x[2] for x in v], 0) for v in z]) * NB; x = FR / f0; m, k = abs(x - 1) <= 1 / 6., ((x >= .55) & (x <= .8)) | ((x >= 1.25) & (x <= 1.8)); lf = np.full(len(z), np.log(f0)); return at(A[:, W6], lf), at(E[:, W6], lf), PITCH[G.argmax(1)], C[:, m].sum(1) - C[:, k].sum(1) * NB[m].sum() / NB[k].sum()
def slowplant(a):
    None
    seed, rates, f0, s, red = a; g = np.random.default_rng(seed); P = np.array([np.mean([longpower(x.sum(0)) for x in beating(g, r, f0, 5., s, red, 0., 10, LONG)], 0) for r in rates]); return topped(P, np.full(len(P), 10.), np.array([1e4 / r.sum() for r in rates]))
def world(a):
    None
    kind, seed, M, n, u, amp, lf, X, d, T2, U2, hard = a; g = np.random.default_rng(seed); U, i = np.unique(d, return_inverse=True); day = g.normal(0, .06 if kind != 'steady' else .2, len(U))[i]; f = lf
    if kind in CALLP: x = X[kind]; m = np.bincount(i, x) / np.bincount(i); f = np.log(7.) + CALLP[kind] * (x - m[i]) + day
    if kind == 'steady': f = np.log(7.) + day
    if kind == 'free': z = lf - P0 * (X['soft'] - TEN); v = np.array([z[i == j][0] for j in range(len(U))]); f = g.permutation(v)[i] + P0 * (X['soft'] - TEN)
    W_ = M + (0 if kind == 'none' else 1) * (amp / u)[:, None] * lor(FU[None], np.exp(f)[:, None], 6.); sh = n[:, None] * NU; A, E, _ = tabled(W_ * g.gamma(sh) / sh, n); G = gains(A, E)[:, W6]
    if kind in ('own', 'free'): U1, T1 = lined(G[hard], X['soft'][hard], P0, d[hard]); K, O, D = same(T1, U1, T2, U2); t = O.sum(1); return kind, (float(K[t.argmax()]), float(t.max() / sum(T1[list(U1).index(x)].max() for x in D)))
    return kind, {c: best(G, X[c], d, np.random.default_rng(seed) if c == kind else None, ROUGH) for c, _ in CALL}
CALLP = dict(soft=.6, light=.6, hard=-1., into=.2, hardlight=.4)
if mode == 'plant':
    g = np.random.default_rng(4); B, a, e, G, L, M, led, lf, B2, a2, e2, G2, L2, M2, lf2, all_, own = two(); R = np.array([b['gross'] * b['on'] for b in B]); pick = lambda n: R[g.integers(0, len(R), n)]; ledger('silent stretches of the record', *led, show=False); jobs, key = [], []
    for s in (0, 1, 2, 3, 5):
        for f0 in (4., 6., 8.):
            for q in SHARP if s else (6.,): jobs.append((len(jobs), pick(200), f0, q, s, .02)); key.append((s, f0, q))
    J2, K2 = [], []
    for red in (4., 12.):
        for s in (0, 3, 5, 10):
            for f0 in (.5, 1., 2.) if s else (1.,): J2.append((900 + len(J2), pick(60), f0, s, red)); K2.append((red, s, f0))
    with ProcessPoolExecutor(CORES) as p: O, O2 = p.map(planted, jobs), p.map(slowplant, J2); O, O2 = list(O), list(O2)
    print('A KNOWN BEAT THROUGH THE WHOLE DOOR: 200 blocks of 64 s for each, counts drawn at the silences\' own rates on a flicker of 4 in 100. Read at the planted pitch with the reader\'s width of a sixth: swing in 100 (middle block\'s own error in squared swing); pitch found alone; the soft light planted 20 ms late')
    for (s, f0, q), o in zip(key, O): print('    planted %d in 100 at %d a second, %.2f of its pitch wide: read %+.2f (%.2f); blocks that find the pitch within a tenth by themselves %3.0f of 100; soft light %s' % (s, f0, 1 / q, root(o[0].mean()), np.median(o[1]), 100 * np.mean(abs(np.log(o[2] / f0)) < .1), '%.0f ms late' % (-1000 * np.angle(o[3].sum()) / 2 / np.pi / f0) if s else 'not asked'))
    print('\nA KNOWN SLOW BEAT THROUGH THE SLOW DOOR: 60 stretches of 320 s for each, a fifth of its pitch wide, on a flicker of 4 or 12 in 100: called slow; pitch and swing read')
    for (red, s, f0), o in zip(K2, O2): k = isslow(*o.T); print('    flicker %2.0f, planted %2d in 100%s: called slow %3.0f of 100%s' % (red, s, ' at %.1f a second' % f0 if s else '', 100 * k.mean(), ' | read %.2f a second, %.1f in 100' % (np.median(o[:, 0]), np.median(o[:, 1])) if s else ' | strongest hump %.1f in 100, 9 in 10 under %.1f' % (np.median(o[:, 1]), np.quantile(o[:, 1], .9))))
    RR, PP_, nn = longs(); SL = slowest(); K3 = kindof()[0]; T = SI()['table'](); S_ = np.array([T[i]['kind'] == 'silent' for i in RR]) & (K3[RR] != 'slow'); l = np.log(np.maximum(PP_[S_], 1e-3)); w = 12; l = np.pad(l, ((0, 0), (w, w)), 'edge'); flat = np.exp(np.array([np.convolve(v, np.ones(2 * w + 1) / (2 * w + 1), 'valid') for v in l])); c = [isslow(*topped(flat * (lambda sh: g.gamma(sh) / sh)(nn[S_][:, None] * NL), nn[S_], SL[RR[S_], 7]).T).sum() for _ in range(20)]; print('    the %d silent stretches not called slow, each with its own light smoothed over a factor of 3 in pitch and drawn again with no beat, 20 times: called slow %.1f times a draw, %d at most' % (S_.sum(), np.mean(c), max(c)))
    hd = np.array([b['hard'] for b in B]); d = L['day']; A, E = signed(a[:, W6], e[:, W6], lf); u = np.array([unit(b) for b in B]); n = np.array([b['n'] for b in B], float); ED = (.16, .18, .20, .22, .24, 1); v = [max(np.average(A[k], weights=1 / E[k] ** 2), 0) if (k := (hd >= x) & (hd < y)).sum() else np.nan for x, y in zip(ED, ED[1:])]; amp = np.nan_to_num(np.where(hd < EDGE16, 0, np.array(v + [0])[np.clip(np.searchsorted(ED, hd, 'right') - 1, 0, len(v) - 1)])); near_ = np.exp(L2['soft']) >= 6; U2, T2 = lined(G2[near_][:, W6], L2['soft'][near_], P0, L2['day'][near_])
    X = {c: L[c] for c, _ in CALL}; kinds = ['soft', 'light', 'hard', 'hardlight', 'into', 'steady', 'none', 'own', 'free']; N = 12; jobs = [(k, 1000 * i + j, M, n, u, amp, lf, X, d, T2, U2, hd >= EDGE16) for i, k in enumerate(kinds) for j in range(N)]
    with ProcessPoolExecutor(CORES) as p: O = list(p.map(world, jobs))
    print('\nWORLDS: every silent block with its own light and a beat of the hole\'s own size where the hard share is 16 of 100 or more, none below; %d draws each. The caller the reader picks (most gain), and by how much it beats the next' % N)
    for k in kinds[:7]:
        W_ = [r for q, r in O if q == k]; top = [max(r, key=lambda c: r[c][1]) for r in W_]; top = [x if r[x][1] >= 1 else 'nil' for x, r in zip(top, W_)]; c = collections.Counter(top); m = [sorted((r[x][1] for x in r), reverse=True) for r in W_]; print('    pitch follows %-24s picked: %s | gain of the top %.0f, over the next %.0f (middle)' % ({'steady': 'nothing (one a day)', 'none': 'no beat at all'}.get(k, dict(CALL).get(k)), ', '.join('%s %d' % (dict(CALL).get(x, 'none of them'), y) for x, y in c.most_common()), np.median([x[0] for x in m]), np.median([x[0] - x[1] for x in m])) + (' | power %.2f planted, %.2f read (%.2f to %.2f), its bracket holds it on %d of %d' % (CALLP[k], np.median([r[k][0] for r in W_]), *np.quantile([r[k][0] for r in W_], [0, 1]), sum(r[k][8] - .051 <= CALLP[k] <= r[k][9] + .051 for r in W_), len(W_)) if k in CALLP else ''))
    for k, nm in (('own', 'the day\'s own standing beat at the same soft light'), ('free', 'another day\'s')): W_ = [r for q, r in O if q == k]; print('    IS IT THE SAME CLOCK, pitch planted as %-52s factor read x%.2f (x%.2f to x%.2f), gain there %.2f of what free days give (%.2f to %.2f)' % (nm, np.median([r[0] for r in W_]), min(r[0] for r in W_), max(r[0] for r in W_), np.median([r[1] for r in W_]), min(r[1] for r in W_), max(r[1] for r in W_)))
