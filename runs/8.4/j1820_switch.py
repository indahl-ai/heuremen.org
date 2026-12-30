# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

None
import os, sys
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS'): os.environ[_k] = '1'
import gzip, hashlib, json, multiprocessing
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); H = H if os.path.exists(H + '/nodrop.py') else os.path.expanduser('~/repo/DISCO/holes'); sys.path.insert(0, H); OUT = H + '/raw/j1820_switch/'; OBS = ('1200120196', '1200120197', '1200120198'); DT = 1 / 128
URL = 'https://nasa-heasarc.s3.amazonaws.com/nicer/data/obs/2018_07/%s/xti/event_uf/%s'; FILE = 'ni%s_0mpu%d_uf.evt.gz'; GROUPS = {'1200120196': (1,), '1200120197': (0, 1, 2, 3, 4, 5, 6), '1200120198': (0, 1, 2, 3, 4, 5, 6)}
ROW = np.dtype([('t', '>f8'), ('x', 'u1'), ('y', 'u1'), ('pha', '>i2'), ('fast', '>i2'), ('det', 'u1'), ('dead', 'u1'), ('flag', 'u1'), ('tick', '>i8')])
from nodrop import ledger
sha = lambda f: hashlib.sha256(open(f, 'rb').read()).hexdigest()

def fetch(D):
    import urllib.request
    def one(a):
        o, m = a; d = D + '/' + o; os.makedirs(d, exist_ok=True); f = d + '/' + FILE % (o, m)
        if not os.path.exists(f):
            with urllib.request.urlopen(URL % (o, FILE % (o, m)), timeout=300) as r, open(f + '.part', 'wb') as w:
                n = int(r.headers['Content-Length'])
                while True:
                    b = r.read(1 << 22)
                    if not b: break
                    w.write(b)
            assert os.path.getsize(f + '.part') == n; os.rename(f + '.part', f)
        return o, m, os.path.getsize(f)
    with ThreadPoolExecutor(6) as p:
        for o, m, n in p.map(one, [(o, m) for o in OBS for m in GROUPS[o]]): print(o, m, '%.0f MB' % (n / 1e6))
def header(f):
    h = b''
    while True:
        b = f.read(2880)
        if len(b) < 2880: return None
        h += b
        if any(b[i:i + 80].rstrip() == b'END' for i in range(0, 2880, 80)): break
    c = {}
    for i in range(0, len(h), 80):
        x = h[i:i + 80].decode('latin-1')
        if x[8:10] == '= ': v = x[10:].split('/')[0].strip().strip("'").strip(); c[x[:8].strip()] = v
    return c
def events(path):
    None
    f = gzip.open(path, 'rb'); header(f); h = header(f); assert int(h['NAXIS1']) == ROW.itemsize and h['EXTNAME'] == 'EVENTS'; n = int(h['NAXIS2']); size = n * ROW.itemsize
    yield h
    while n:
        k = min(n, 1 << 22); b = f.read(k * ROW.itemsize); assert len(b) == k * ROW.itemsize; yield np.frombuffer(b, ROW); n -= k
    f.read(-size % 2880); g = header(f); m = int(g['NAXIS2']); z = float(g.get('TIMEZERO', 0)); yield g.get('EXTNAME'), np.frombuffer(f.read(m * 16), '>f8').reshape(m, 2) + z
def mkf(o):
    from astropy.io import fits
    h = fits.open(H + '/raw/ah46/nicer/ni%s.mkf.gz' % o); d, hd = h[1].data, h[1].header; t = np.array(d['TIME'], float) + hd.get('TIMEZERO', 0); g = lambda k: np.array(d[k], float); on = np.maximum(g('NUM_FPM_ON'), 1)
    raw = g('FPM_XRAY_PI_0200_0800'); per = np.where(raw > 500, on, 1.)
    return t, hd['MJDREFI'] + hd['MJDREFF'], g('ANG_DIST'), on, g('FPM_XRAY_PI_0035_0200') / per, raw / per, g('FPM_XRAY_PI_0800_1200') / per
def count(a):
    o, D, group, grid = a; f_ = D + '/' + o + '/' + FILE % (o, group); E = events(f_); h = next(E); z = float(h['TIMEZERO']); t0, N = grid or (np.floor(float(h['TSTART'])) - 2, int((float(h['TSTOP']) - np.floor(float(h['TSTART'])) + 6) / DT)); hist = np.zeros((2, 16384)); C = np.zeros((2, N), np.int32); det = np.zeros((10, int(N * DT) + 2), bool); keep = []
    for x in E:
        if isinstance(x, tuple): gti = x; continue
        ok = ((x['flag'] & 7) == 0) & ((x['flag'] & 16) > 0) & (x['pha'] > 0); t = x['t'][ok] + z - t0; p = x['pha'][ok].astype(int); q = (t >= 0) & (t < N * DT); t, p, dn = t[q], p[q], x['det'][ok][q] % 10; det[dn, t.astype(int)] = True; keep.append((t.astype(np.float64), p.astype(np.int16)))
    t = np.concatenate([k[0] for k in keep]); p = np.concatenate([k[1] for k in keep]); on = det.sum(0)
    T, ref, ang, tot, s, m, b = mkf(o); sec = np.floor(T - t0).astype(int); ok = (ang < .015) & (sec >= 0) & (sec < len(on)) & np.isfinite(m + b); ok[ok] &= on[sec[ok]] > 0
    want = (m[ok] + b[ok]) * on[sec[ok]]; use = np.zeros(len(on), bool); use[sec[ok]] = True; q = np.bincount(p[use[t.astype(int)]], minlength=16384); c = q[::-1].cumsum()[::-1]; cut = int(np.argmin(abs(c - want.sum()))); assert 200 < cut < 4000, 'no channel gives the filter file\'s rate above 2 keV'
    for k, w in enumerate((p < cut, p >= cut)): C[k] = np.bincount((t[w] / DT).astype(int), minlength=N)[:N]
    os.makedirs(OUT, exist_ok=True); np.savez_compressed(OUT + 'group_%s_%d.npz' % (o, group), low=C[0].astype(np.uint16), high=C[1].astype(np.uint16), on=on.astype(np.uint8), t0=t0, ref=ref, cut=cut, gti=gti[1])
    return o, group, len(t), cut, t0, N, on.max(), len(gti[1]), sha(f_)[:16]

LSEG = 16; NB = int(LSEG / DT); BANDS = ('all', 'hard', 'soft')
def visit(o):
    None
    G = []
    for m in GROUPS[o]:
        z = np.load(OUT + 'group_%s_%d.npz' % (o, m)); lo, hi, on = z['low'].astype(np.int32), z['high'].astype(np.int32), z['on'].astype(int); n = min(len(lo) // 128, len(on)); a = (lo + hi)[:n * 128].reshape(n, 32, 4).sum(2); live = on[:n] > 0; assert np.median(a[live]) > 60
        G.append((lo, hi, on[:n], live & (a == 0).any(1))); t0, ref = float(z['t0']), float(z['ref'])
    n = min(len(g[2]) for g in G); return [(lo, hi, on[:n], h[:n]) for lo, hi, on, h in G], n, t0, ref
def crossed(lo, hi):
    None
    X = [np.fft.rfft(v, axis=1)[:, 1:-1] for v in (lo, hi)]; nl, nh = lo.sum(1), hi.sum(1); Sl, Sh = X[0].sum(0), X[1].sum(0); Nl, Nh = nl.sum(), nh.sum()
    if len(lo) < 2: return Sl, Sh, Nl, Nh, (np.full(len(Sl), np.nan),) * 3
    return Sl, Sh, Nl, Nh, ((abs(Sl) ** 2 - (abs(X[0]) ** 2).sum(0)) / (Nl ** 2 - (nl ** 2).sum()), (abs(Sh) ** 2 - (abs(X[1]) ** 2).sum(0)) / (Nh ** 2 - (nh ** 2).sum()), (np.conj(Sl) * Sh - (np.conj(X[0]) * X[1]).sum(0)) / (Nl * Nh - (nl * nh).sum()))
def stretches(o):
    None
    G, n, t0, ref = visit(o); T, _, ang, tot, s, m, b = mkf(o); aim = np.zeros(n, bool); k = np.floor(T - t0).astype(int); w = (k >= 0) & (k < n); aim[k[w & (ang < .015)]] = True; L = []
    for v in (s, m, b): u = np.full(n, np.nan); u[k[w]] = v[w]; L.append(u)
    lit = np.sum([g[2] for g in G], 0) > 0; R = {q: [] for q in ('t', 'on', 'groups', 'whole', 'rate', 'soft', 'mid', 'hard', 'share', 'P', 'LL', 'HH', 'LH', 'NX')}; seen = np.zeros(n, bool); last = None
    def take(i, ok, whole):
        nonlocal last
        q = slice(i * 128, (i + LSEG) * 128); lo, hi = np.array([g[0][q] for g in ok], float), np.array([g[1][q] for g in ok], float); on = sum(int(g[2][i]) for g in ok); Sl, Sh, Nl, Nh, cross = crossed(lo, hi)
        f = [float(np.nanmean(v[i:i + LSEG])) for v in L]; c = Nh / LSEG / on
        nx = np.conj(last[1]) * Sh / (last[2] * Nh) if last is not None and i - last[0] < 60 else np.full(len(Sl), np.nan); last = (i, Sl, Nl)
        for q, v in zip(R, (ref + (t0 + i + LSEG / 2) / 86400, on, len(ok), whole, [(Nl + Nh) / LSEG, Nh / LSEG, Nl / LSEG], f[0], f[1], f[2], c / (f[1] + f[2]), np.array([2 * abs(Sl + Sh) ** 2 / (Nl + Nh), 2 * abs(Sh) ** 2 / Nh, 2 * abs(Sl) ** 2 / Nl], np.float32), *(2 * LSEG * v for v in cross), 2 * LSEG * nx)): R[q].append(v)
    i = 0
    while i + LSEG <= n:
        q = slice(i, i + LSEG); ok = [g for g in G if g[2][q].min() > 0 and np.ptp(g[2][q]) == 0 and not g[3][q].any()] if aim[q].all() else []
        if ok: take(i, ok, 1); seen[q] = True; i += LSEG
        else: i += 1
    i = 0; last = None
    while i + LSEG <= n:
        q = slice(i, i + LSEG); ok = [g for g in G if g[2][q].min() > 0]
        if aim[q].all() and ok and not seen[q].any(): take(i, ok, 0); i += LSEG
        else: i += 1
    R = {q: np.array(v) for q, v in R.items()}; R['whole'][(R['whole'] == 1) & (R['P'][:, 0][:, np.arange(1, NB // 2) / LSEG >= 40].mean(1) > 2.6)] = 2
    return R, dict(on_target=int((aim & lit).sum()), read=int(seen.sum()), one=int(np.any([g[3] for g in G], 0).sum()), every=int(np.all([g[3] | (g[2] == 0) for g in G], 0)[lit].sum()))
def pointings(S, most=1000, whole=1):
    None
    k = np.flatnonzero(S['whole'] == whole); k = k[np.argsort(S['t'][k])]
    return [q for g in np.split(k, np.flatnonzero(np.diff(S['t'][k]) * 86400 > 600) + 1) if len(g) for q in np.array_split(g, max(1, int(round(len(g) / most))))]
def piece(S, k): return dict(mjd=S['t'][k].mean(), a=S['t'][k].min() - 8 / 86400, z=S['t'][k].max() + 8 / 86400, M=len(k), P=S['P'][k].mean(0), rate=S['rate'][k].mean(0), light=np.nanmean(S['mid'][k]), color=np.nanmean(S['hard'][k]) / np.nanmean(S['mid'][k]), share=S['share'][k].mean(), on=S['on'][k].mean(), groups=S['groups'][k].mean())
def both(o='67'):
    with ProcessPoolExecutor(2) as p: A = list(p.map(stretches, [q for q, d in zip(OBS, '567') if d in o]))
    return {q: np.concatenate([a[0][q] for a in A]) for q in A[0][0]}, [a[1] for a in A]

F = np.arange(1, NB // 2) / LSEG; E_ = [0]
while E_[-1] < len(F): E_.append(min(len(F), max(E_[-1] + 1, int(np.ceil(E_[-1] * 1.05)))))
E_ = np.array(E_[:-1]); W_ = np.diff(np.r_[E_, len(F)]); rebin = lambda P: np.add.reduceat(P, E_, -1) / W_
HUMP = np.geomspace(.08, 40, 10); BEND = np.geomspace(.5, 24, 9); B = np.array([rebin(2 / np.pi / v / (1 + (F / v) ** 2)) for v in HUMP] + [rebin(2 * 2 ** .5 / np.pi / v / (1 + (F / v) ** 4)) for v in BEND] + [np.ones(len(E_))]); F0 = np.geomspace(.8, 24, 120); QS = (3.5, 6., 10., 18.); nh = len(B)
RHO = (0., .3, .8, 1.6)
peak = lambda f0, q: rebin(f0 / 2 / q / np.pi / ((F - f0) ** 2 + (f0 / 2 / q) ** 2)); GRID = [(f0, q) for q in QS for f0 in F0]; PK = np.array([peak(f0, q) for f0, q in GRID]); PO = np.array([peak(2 * f0, q) if 2 * f0 < 60 else np.zeros(len(E_)) for f0, q in GRID])
SETS = [(f0, q, r) for r in RHO for f0, q in GRID]; PT = np.concatenate([PK + r * PO for r in RHO]); A0 = B[None]; A1 = np.concatenate([np.broadcast_to(B, (len(PT),) + B.shape), PT[:, None]], 1); PH = np.array([peak(f0, 1.5) for f0 in F0]); AH = np.concatenate([np.broadcast_to(B, (len(PH),) + B.shape), PH[:, None]], 1)
def climb(Q, w, A, n=300, c=nh - 1):
    None
    x = np.full(A.shape[:2], .02); x[:, c] = 2.; T = A.transpose(0, 2, 1)
    for _ in range(n): mu = (T @ x[:, :, None])[:, :, 0]; x = x * np.sqrt((A @ (w * Q / mu ** 2)[:, :, None])[:, :, 0] / np.maximum((A @ (w / mu)[:, :, None])[:, :, 0], 1e-300))
    mu = (T @ x[:, :, None])[:, :, 0]; return -(w * (np.log(mu) + Q / mu)).sum(1), x
def beat(P, M):
    None
    Q = rebin(P); w = M * W_; n0, _ = climb(Q, w, A0); nb, y = climb(Q, w, AH); h = int(np.argmax(nb)); n1, x = climb(Q, w, A1); k = int(np.argmax(n1)); u = np.exp(n1 - n1[k]).reshape(-1, len(F0)).sum(0); c = np.cumsum(u) - u / 2; q = np.exp(np.interp(np.array([.025, .5, .975]) * u.sum(), c, np.log(F0)))
    return dict(f=q[1], lo=q[0], hi=q[2], gain=2 * (n1[k] - max(n0[0], nb[h])), best=SETS[k][0], q=SETS[k][1], rho=SETS[k][2], power=x[k, nh], floor=x[k, :nh - 1].sum(), u=u / u.sum(), hump=F0[h], humpgain=2 * (nb[h] - n0[0]), humppower=y[h, nh])

def two(P, M):
    None
    Q = rebin(P); w = M * W_; n0, _ = climb(Q, w, A0); n1, x = climb(Q, w, A1); k = int(np.argmax(n1)); C = np.concatenate([B[:-1], PT[k][None], B[-1:]]); n2, y = climb(Q, w, np.concatenate([np.broadcast_to(C, (len(PT),) + C.shape), PT[:, None]], 1), c=nh); j = int(np.argmax(n2))
    return (SETS[k], 2 * (n1[k] - n0[0]), x[k, nh]), (SETS[j], 2 * (n2[j] - n1[k]), y[j, -1])

def lag(S, k, lo, up, n=400, seed=1):
    None
    q = (F >= lo) & (F < up); z = S['LH'][k][:, q].mean(1); ok = np.isfinite(z); z = z[ok]; c = z.mean(); fc = F[q].mean(); g = np.random.default_rng(seed); b = np.angle((z * np.conj(c))[g.integers(0, len(z), (n, len(z)))].mean(1)) / 2 / np.pi; t = np.angle(c) / 2 / np.pi; ll, hh = [S[v][k][ok][:, q].real.mean() for v in ('LL', 'HH')]
    return dict(turn=t, err=b.std(), ms=1e3 * t / fc, lo=1e3 * (t + np.quantile(b, .025)) / fc, hi=1e3 * (t + np.quantile(b, .975)) / fc, se=1e3 * b.std() / fc, step=abs(c) / np.sqrt(ll * hh) if ll > 0 and hh > 0 else np.nan, soft=100 * np.sqrt(max(ll, 0)), hard=100 * np.sqrt(max(hh, 0)), M=len(z), f=fc)
T_ = np.arange(-60, 300.1, .25) / 1e3; PHI = np.arange(-.5, .5, .0005); BB = np.arange(.02, 1.001, .02); TP = np.arange(2, 301, 2) / 1e3
def binned(S, k, lo, up, w):
    None
    ed = np.arange(lo, up + 1e-9, w); Z = np.array([S['LH'][k][:, (F >= a) & (F < b)].mean(1) for a, b in zip(ed[:-1], ed[1:])]).T; return (ed[:-1] + ed[1:]) / 2 - 1 / 32, Z[np.isfinite(Z[:, 0])]
def shapes(f, Z):
    None
    M = len(Z); c = Z.mean(0); e = np.sqrt((abs(Z - c) ** 2).sum(0) / 2 / M / (M - 1)); x = 2 * np.pi * f
    def like(th): r = c * np.exp(-1j * th); return -.5 * ((r.imag ** 2 + np.minimum(r.real, 0) ** 2) / e ** 2).sum(-1)
    def rng(l, v): w = np.exp(l - l.max()); return [float(q) for q in np.interp([.5, .025, .975], (np.cumsum(w) - w / 2) / w.sum(), v)]
    a = like(x * T_[:, None]); b = like(2 * np.pi * PHI[:, None] * np.ones(len(f))); h = np.array([like(np.arctan2(q * np.sin(x * TP[:, None]), 1 - q + q * np.cos(x * TP[:, None]))) for q in BB]); s = np.array([like(np.angle(1 - q + q / (1 - 1j * x * TP[:, None]))) for q in BB]); i, j = (np.unravel_index(v.argmax(), v.shape) for v in (h, s)); m = h.max(); hw = np.logaddexp.reduce(h - m, 0)
    return dict(lnl=dict(zip(SHAPE, (a.max(), b.max(), h.max(), s.max()))), none=like(0 * x), wait=rng(a, 1e3 * T_), turn=rng(b, PHI), held=(BB[i[0]], rng(hw, 1e3 * TP)), leak=(BB[j[0]], 1e3 * TP[j[1]]), n=len(f))
SHAPE = ('one wait', 'one turn', 'held and let go', 'leaking')
def said(r): b = max(r['lnl'].values()); return 'best: %s (misfit %.0f on %d bins) | behind it, 2 log odds: %s; no wait at all %.0f | one wait %.0f ms, one turn %.3f, held %.2f for %.0f ms, leaking %.2f over %.0f ms' % (max(r['lnl'], key=r['lnl'].get), -2 * b, r['n'], ', '.join('%s %.0f' % (q, 2 * (b - v)) for q, v in r['lnl'].items()), 2 * (b - r['none']), r['wait'][0], r['turn'][0], r['held'][0], r['held'][1][0], *r['leak'])
def crossing(S, k, n=400, seed=2):
    None
    f, Z = binned(S, k, 1.5, 16, .25); g = np.random.default_rng(seed); z = lambda c: (lambda t: float(f[1:-1][np.argmax((t[:-1] < 0) & (t[1:] < 0))]) if ((t[:-1] < 0) & (t[1:] < 0)).any() else 16.)(np.convolve(c, np.ones(3) / 3, 'valid').imag)
    return z(Z.mean(0)), np.array([z(Z[g.integers(0, len(Z), len(Z))].mean(0)) for _ in range(n)])
LEVEL = (('climbing', 58305., 58305.65), ('the switch pointing', 58305.65, 58305.72), ('narrow beat, jet lights', 58305.72, 58305.84), ('steady, no beat printed', 58305.84, 58306.43), ('light falling', 58306.43, 58306.55), ('a beat is back', 58306.55, 58307.))
def level(S, L): O = []; [O.append((nm, [k for k in L if a <= S['t'][k].mean() < z])) for nm, a, z in LEVEL]; assert sum(len(v) for _, v in O) == len(L); return O

KIND = ('humps', 'twice bent', 'drifting')
def noise(P, n, g): f = np.fft.rfftfreq(n, DT); return np.fft.irfft((g.normal(size=len(f)) + 1j * g.normal(size=len(f))) * np.sqrt(np.where(f > 0, P, 0) * n / DT / 4), n)
def planted(kind, f0, q, r, M, rate, g):
    None
    n = 1 << int(np.ceil(np.log2(max(M, 64) * NB * 1.1))); f = np.fft.rfftfreq(n, DT); u = np.maximum(f, 1e-6); v = g.uniform(.01, .08) ** 2; b = f0 * g.uniform(.15, .8)
    if kind == 'twice bent': s = 1 / (1 + (u / (b / 8)) ** 2) ** .5 / (1 + (u / b) ** 4) ** .5; s = s / np.trapezoid(s, u)
    else: s = .5 * 2 / np.pi / b / (1 + (u / b) ** 2) + .5 * 2 / np.pi / (4 * b) / (1 + (u / 4 / b) ** 2)
    line = lambda c, w: w / 2 / np.pi / ((u - c) ** 2 + (w / 2) ** 2); x = noise(v * s, n, g); y = noise(r ** 2 * line(f0, f0 / q) + (r * g.uniform(0, 1.2)) ** 2 * line(2 * f0, 2 * f0 / q), n, g); N = M * NB
    if kind == 'drifting': t = np.arange(n) * DT; y = np.interp(t * 1. + .04 / (N * DT) * (t - N * DT / 2) ** 2 + 5, t, y)
    c = g.poisson(np.maximum(rate * DT * np.exp((x + y)[:N] - (x + y)[:N].var() / 2), 0)).reshape(M, NB).astype(float); return (np.abs(np.fft.rfft(c, axis=1)) ** 2 * 2 / c.sum(1)[:, None])[:, 1:-1].mean(0)
def _plant(a):
    kind, seed, r = a; g = np.random.default_rng([seed, KIND.index(kind), int(1e4 * r)]); f0, q = np.exp(g.uniform(np.log(1.5), np.log(16))), np.exp(g.uniform(np.log(2.5), np.log(12))); M = int(g.integers(40, 76)) if g.random() < .7 else int(g.integers(250, 821)); rate = g.uniform(3300, 5800) if g.random() < .3 else g.uniform(21900, 35000); d = beat(planted(kind, f0, q, r, M, rate, g), M); return kind, r, f0, d['f'], d['lo'], d['hi'], d['gain'], M, rate
def _lagplant(a):
    None
    ms, step, seed = a; g = np.random.default_rng([seed, int(ms), int(100 * step)]); M = int(g.integers(62, 135)); n = 1 << int(np.ceil(np.log2(M * NB + 400))); f = np.fft.rfftfreq(n, DT); P = 1 / (1 + (f / 3) ** 2); h, s = g.uniform(.009, .03), g.uniform(.003, .008); x, y = noise(P, n, g), noise(P, n, g); T = np.arange(M * NB) * DT + 2; t = np.arange(n) * DT
    hard, soft = h * np.interp(T, t, x), s * (step * np.interp(T - ms / 1e3, t, x) + np.sqrt(1 - step ** 2) * np.interp(T, t, y)); R = {q: [] for q in ('LL', 'HH', 'LH')}
    for i in range(M): q = slice(i * NB, (i + 1) * NB); c = crossed(*[g.poisson(np.maximum(rt * DT * (1 + v[q]), 0), (7, NB)).astype(float) for rt, v in ((2700., soft), (330., hard))])[4]; [R[k].append(2 * LSEG * v) for k, v in zip(('LL', 'HH', 'LH'), c)]
    d = lag({k: np.array(v) for k, v in R.items()}, np.arange(M), 2, 3); return ms, step, d['ms'], d['lo'], d['hi'], d['step']
def _shapeplant(a):
    None
    kind, seed, up = a; g = np.random.default_rng([seed, SHAPE.index(kind), 11 if up else 7]); M = 1061 if up else int(g.choice([800, 930])); n = 1 << int(np.ceil(np.log2(M * NB + 400))); f = np.fft.rfftfreq(n, DT); P = 1 / (1 + (f / 5) ** 2); own = g.uniform(.92, .98) if up else g.uniform(.5, .8); x = np.fft.rfft(noise(P, n, g)); w = 2 * np.pi * f; ms, tn, q, hm, ql, lm = [g.uniform(*v) for v in (((2, 8), (.012, .03), (.08, .2), (40, 80), (.15, .4), (30, 70)) if up else ((30, 100), (.04, .15), (.4, .65), (60, 150), (.5, .8), (50, 120)))]
    R_ = {'one wait': np.exp(-1j * w * ms / 1e3), 'one turn': np.exp(-2j * np.pi * tn) * np.ones(len(f)), 'held and let go': 1 - q + q * np.exp(-1j * w * hm / 1e3), 'leaking': 1 - ql + ql / (1 + 1j * w * lm / 1e3)}[kind]; t = {'one wait': ms, 'one turn': tn, 'held and let go': hm, 'leaking': lm}[kind]
    h, v, y0 = np.fft.irfft(x, n), np.fft.irfft(x * R_, n), noise(P, n, g); st = g.uniform(.075, .13) if up else g.uniform(.022, .036); hard, soft = st * h[:M * NB] / h.std(), st * g.uniform(.25, .33) * (own * v / v.std() + np.sqrt(1 - own ** 2) * y0 / y0.std())[:M * NB]; L = []
    for i in range(M): z = slice(i * NB, (i + 1) * NB); L.append(crossed(*[g.poisson(np.maximum(r * DT * (1 + y[z]), 0), (7, NB)).astype(float) for r, y in zip((3300., 430.) if up else (2700., 330.), (soft, hard))])[4][2] * 2 * LSEG)
    S = dict(LH=np.array(L)); A, B_ = shapes(*binned(S, np.arange(M), .25, 3.25, .25)), shapes(*binned(S, np.arange(M), .25, 8.25, .25)); b = max(B_['lnl'].values()); return kind, t, A['wait'], B_['held'][1], max(B_['lnl'], key=B_['lnl'].get), 2 * (b - B_['lnl'][kind]), sorted(2 * (b - q_) for q_ in B_['lnl'].values())[1], 2 * (b - B_['none']), 2 * (b - B_['lnl']['leaking']), 2 * (b - B_['lnl']['held and let go']), crossing(S, np.arange(M), n=1)[0]
def wilson(k, n, w=1.96): p = k / n; c = p + w * w / 2 / n; h = w * np.sqrt(p * (1 - p) / n + w * w / 4 / n / n); return (c - h) / (1 + w * w / n), (c + h) / (1 + w * w / n)

def table(o):
    S, c = stretches(o); L = pointings(S, 75); return S, c, [k for k in L if len(k) >= 4], [k for k in L if len(k) < 4], pointings(S, whole=0)
def _fit(a): P, M = a; return beat(P, M)
def tilt(U, x, n=np.linspace(-14, 14, 281)):
    None
    d = np.log(F0[1] / F0[0]); l = np.log(x / np.exp(np.mean(np.log(x)))); a = np.arange(len(F0)); T = np.array([np.sum([np.log(.05 / len(F0) + .95 * np.interp(a + p * v / d, a, u, left=0, right=0)) for u, v in zip(U, l)], 0) for p in n]); w = np.exp(T - T.max()).sum(1); c = np.cumsum(w) - w / 2; return np.interp(np.array([.5, .025, .975]) * w.sum(), c, n)

def fork(n=4): return ProcessPoolExecutor(n, mp_context=multiprocessing.get_context('fork'))
def verdict(k, n): return 'the range is proven' if wilson(k, n)[1] >= .95 else 'interval not proven'
def _two(a): return two(*a)
PROOF = OUT + 'plants.json'
def proof(what):
    J = json.load(open(PROOF)) if os.path.exists(PROOF) else {}; return '' if J.get('script') == sha(os.path.abspath(__file__)) and J.get(what) == 'the range is proven' else ', interval not proven'

if __name__ == '__main__':
    mode = (sys.argv[1:] or [''])[0]
    if mode in ('known', 'plant', 'beat', 'read'): print('%s. this script %s | counts %s' % (mode.upper(), sha(os.path.abspath(__file__))[:16], hashlib.sha256(b''.join(sha(OUT + 'group_%s_%d.npz' % (o, m)).encode() for o in OBS for m in GROUPS[o])).hexdigest()[:16]))
    if mode == 'fetch': fetch(sys.argv[2])
    if mode == 'count':
        G = {o: count((o, sys.argv[2], 1, None)) for o in OBS}
        with ProcessPoolExecutor(4) as ex: R = list(G.values()) + list(ex.map(count, [(o, sys.argv[2], m, G[o][4:6]) for o in OBS for m in GROUPS[o] if m != 1]))
        for r in sorted(R): print('%s group %d: %d events kept, channel at 2 keV %d, start %.0f, %d samples, detectors on at most %d, %d good-time rows, file %s' % r)
    if mode == 'known':
        S, _ = both('567'); L = pointings(S); T = np.array([S['t'][k].mean() for k in L]); Z = [l.split('\t') for l in open(OUT + 'printed_beats.tsv').read().strip().split('\n') if l[:1] != '#']; W = [dict(zip(Z[0], r)) for r in Z[1:]]; at = [int(np.argmin(abs(T - (float(v['start']) + float(v['stop'])) / 2))) for v in W]
        Y = [l.split('\t') for l in open(H + '/raw/ah37/pitch.tsv').read().strip().split('\n')]; Y = [dict(zip(Y[0], r)) for r in Y[1:]]; Y = [v for v in Y if v['kind'] == 'QPO1' and v['telescope'] == 'NICER' and 58304 < float(v['mjd']) < 58305]; at5 = [int(np.argmin(abs(T - float(v['mjd'])))) for v in Y]; need = sorted(set(at + at5))
        with fork() as ex: J = dict(zip(need, ex.map(_fit, [(S['P'][L[i]].mean(0)[0], len(L[i])) for i in need])))
        print('5 JULY, one detector group: the printed beats (arXiv 1912.07625) | printed | mine [95 in 100]%s, the pointing nearest' % proof('beat')); [print('   %.2f | %.2f | %.2f [%.2f, %.2f] at %.4f' % (float(v['mjd']), float(v['pitch']), J[i]['f'], J[i]['lo'], J[i]['hi'], T[i])) for v, i in zip(Y, at5)]
        print('6 JULY, seven groups: the 13 printed beats (arXiv 2307.12728) | printed | mine [95 in 100]%s, the pointing nearest | how far soft light runs behind hard at the beat, turns: printed | mine, one error' % proof('beat')); off = []
        for v, i in zip(W, at): p = float(v['beat']); u = lag(S, L[i], p * .85, p * 1.15); off.append((u['turn'] + float(v['lag_rad']) / 2 / np.pi) / np.hypot(u['err'], (float(v['lag_lo']) + float(v['lag_hi'])) / 2 / 1.645 / 2 / np.pi)); print('   %.3f %s | %.2f +- %.2f | %5.2f [%.2f, %.2f] at %.4f | %+.3f | %+.3f +- %.3f' % (float(v['start']), v['type'], p, float(v['beat_err']), J[i]['f'], J[i]['lo'], J[i]['hi'], T[i], -float(v['lag_rad']) / 2 / np.pi, u['turn'], u['err']))
        r = [J[i]['f'] / float(v['beat']) for v, i in zip(W, at)]; print('   beat, mine over printed: middle x%.3f, all between x%.3f and x%.3f | turn, mine less printed in their joint error (their bands are 0.5 to 2 and 2 to 12 keV): %s' % (np.median(r), min(r), max(r), ' '.join('%+.1f' % o for o in off)))
    if mode == 'plant':
        with fork() as ex: R = list(ex.map(_plant, [(k, i, r) for k in KIND for r in (0., .003, .005, .01, .02) for i in range(20)], chunksize=4)); W = list(ex.map(_lagplant, [(m, c, i) for m in (0, 10, 35, 85) for c in (.95, .75, .55) for i in range(20)], chunksize=5)); Q, QC = [list(ex.map(_shapeplant, [(k, i, up) for k in SHAPE for i in range(30)], chunksize=2)) for up in (0, 1)]
        e = np.array([r[6] for r in R if r[1] == 0]); G_ = 25.; print('FLOORS WITH NO BEAT, %d: gain over a floor with a broad hump allowed reaches %.1f in the middle, %.1f in 95 of 100, %.1f at most; "found" below means a gain over %.0f' % (len(e), np.median(e), np.quantile(e, .95), e.max(), G_)); print('BEATS PLANTED, by strength (share of the light): found within 10 in 100 of the pitch | wrong pitch with that gain | printed range holds the planted pitch, found ones, every one')
        for r in (.003, .005, .01, .02): v = [x for x in R if x[1] == r]; f = [x for x in v if x[6] > G_]; print('   %.1f in 100: %d of %d | %d | %d of %d, %d of %d' % (100 * r, sum(abs(np.log(x[3] / x[2])) < .1 for x in f), len(v), sum(abs(np.log(x[3] / x[2])) >= .1 for x in f), sum(x[4] <= x[2] <= x[5] for x in f), len(f), sum(x[4] <= x[2] <= x[5] for x in v), len(v)))
        out = dict(script=sha(os.path.abspath(__file__)), gain=G_); v = [x[4] <= x[2] <= x[5] for x in R if x[1] > 0 and x[6] > G_]; out['beat'] = verdict(sum(v), len(v)); print('   found ones: %d of %d = %.2f, allowed %.2f to %.2f: %s' % (sum(v), len(v), np.mean(v), *wilson(sum(v), len(v)), out['beat']))
        print('WAITS PLANTED, read at 2 to 3 a second, 62 to 134 stretches, seven groups: planted ms and share in step | read, middle | held by the 95 in 100 range'); [print('   %2d ms: %s' % (m, ' | '.join('in step %.2f: %+.0f ms, share read %.2f, held %d of %d' % (c, np.median([x[2] for x in W if x[:2] == (m, c)]), np.nanmedian([x[5] for x in W if x[:2] == (m, c)]), sum(x[3] <= m <= x[4] for x in W if x[:2] == (m, c)), sum(x[:2] == (m, c) for x in W)) for c in (.95, .75, .55)))) for m in (0, 10, 35, 85)]
        h = [x[3] <= x[0] <= x[4] for x in W]; out['lag'] = verdict(sum(h), len(h)); print('   all: %d of %d = %.2f, allowed %.2f to %.2f: %s' % (sum(h), len(h), np.mean(h), *wilson(sum(h), len(h)), out['lag']))
        print('SHAPES PLANTED at the strengths of the hours after the switch, 800 or 930 stretches, read over 0.25 to 8.25 a second: planted | named best | how far the true one sits behind the best (2 log odds), middle and most | the runner-up, middle | no wait at all, middle')
        for k in SHAPE: v = [x for x in Q if x[0] == k]; print('   %s: %s | %.1f, %.1f | %.1f | %.0f' % (k, ', '.join('%s %d' % (q, sum(x[4] == q for x in v)) for q in SHAPE if any(x[4] == q for x in v)), np.median([x[5] for x in v]), max(x[5] for x in v), np.median([x[6] for x in v]), np.median([x[7] for x in v])))
        lk = [x[9] - x[8] for x in Q if x[0] == 'leaking']; hl = [x[8] - x[9] for x in Q if x[0] == 'held and let go']; print('   held and let go against leaking (2 log odds for the first): planted leaking gives at most %+.0f, planted held gives %+.0f in the middle, %+.0f at least' % (-min(lk), np.median(hl), min(hl)))
        for nm, k, j, tag in (('the one wait (read at 0.25 to 3.25)', 'one wait', 2, 'wait'), ('the held time', 'held and let go', 3, 'held')): v = [x[j][1] <= x[1] <= x[j][2] for x in Q if x[0] == k]; out[tag] = verdict(sum(v), len(v)); print('   %s: its range holds the planted one %d of %d, allowed %.2f to %.2f: %s' % (nm, sum(v), len(v), *wilson(sum(v), len(v)), out[tag]))
        out['held_over_leaking'] = [-min(lk), min(hl)]; cl, ch = [np.array([x[10] for x in Q if x[0] == k]) for k in ('leaking', 'held and let go')]; hm = np.array([500 / x[1] for x in Q if x[0] == 'held and let go']); print('   where the turn first falls under zero: planted leaking (it never truly does) %.1f to %.1f, middle %.1f, %d of %d at 4.5 a second or lower | planted held, over half a cycle of the held time: middle x%.2f, all x%.2f to x%.2f' % (cl.min(), cl.max(), np.median(cl), (cl <= 4.5).sum(), len(cl), np.median(ch / hm), (ch / hm).min(), (ch / hm).max()));
        print('SHAPES PLANTED at the strengths of the climb, 1,061 stretches: planted | named best | how far the true one sits behind the best (2 log odds), middle and most')
        for k in SHAPE: v = [x for x in QC if x[0] == k]; print('   %s: %s | %.1f, %.1f' % (k, ', '.join('%s %d' % (q, sum(x[4] == q for x in v)) for q in SHAPE if any(x[4] == q for x in v)), np.median([x[5] for x in v]), max(x[5] for x in v)))
        cl = [x[9] - x[8] for x in QC if x[0] == 'held and let go']; lk = [x[9] - x[8] for x in QC if x[0] == 'leaking']; print('   leaking against held and let go (2 log odds for the first): planted held gives at most %+.0f, planted leaking gives %+.0f in the middle, %+.0f at least' % (max(cl), np.median(lk), min(lk))); out['climb_leaking_over_held'] = [max(cl), min(lk)]; json.dump(out, open(PROOF, 'w'), indent=1)
    if mode == 'beat':
        A = {o: stretches(o) for o in OBS}; J = []
        for o in OBS:
            S, c = A[o]; print('%s: %d s on target, %d read (%.1f in 100); a packet lost in some group in %d s, in every group in %d s' % (o, c['on_target'], c['read'], 100 * c['read'] / c['on_target'], c['one'], c['every'])); J += [(o, 'whole', k) for k in pointings(S, 75)] + [(o, {0: 'gap in every group', 2: 'at the event ceiling'}[S['whole'][i]], np.array([i])) for i in np.flatnonzero(S['whole'] != 1)]
        P = [piece(A[o][0], k) for o, _, k in J]
        with fork() as ex: B_ = list(ex.map(_fit, [(p['P'][b], p['M']) for p in P for b in range(3)], chunksize=3))
        hd = ['visit', 'kind', 'mjd', 'start', 'stop', 'stretches', 'groups', 'detectors', 'light_2_8keV', 'color_8_12_over_2_8', 'counted_share'] + ['%s_%s' % (b, q) for b in BANDS for q in ('beat', 'lo', 'hi', 'gain', 'sharpness', 'overtone', 'strength_percent', 'hump', 'hump_gain', 'hump_percent')]; T = []
        for i, ((o, w, k), p) in enumerate(zip(J, P)):
            r = [o, w, '%.4f' % p['mjd'], '%.5f' % p['a'], '%.5f' % p['z'], p['M'], '%.2f' % p['groups'], '%.1f' % p['on'], '%.2f' % p['light'], '%.5f' % p['color'], '%.3f' % p['share']]
            for b in range(3): d = B_[3 * i + b]; r += ['%.3f' % d['f'], '%.3f' % d['lo'], '%.3f' % d['hi'], '%.1f' % d['gain'], '%g' % d['q'], '%g' % d['rho'], '%.3f' % (100 * np.sqrt(d['power'] / p['rate'][b])), '%.3f' % d['hump'], '%.1f' % d['humpgain'], '%.3f' % (100 * np.sqrt(d['humppower'] / p['rate'][b]))]
            T.append(r)
        open(OUT + 'beat.tsv', 'w').write('\n'.join('\t'.join(map(str, r)) for r in [hd] + T) + '\n'); np.savez_compressed(OUT + 'beat_weights.npz', u=np.array([[B_[3 * i + b]['u'] for b in range(3)] for i in range(len(J))], np.float32))
        ledger('J1820 beat, pieces of 20 minutes at most', range(len(T)), [i for i, r in enumerate(T) if r[1] == 'whole'], {w: {i: '%s: light %s, all light %s [%s, %s] a second, gain %s, %s in 100' % (r[2], r[8], *r[11:15], r[17]) for i, r in enumerate(T) if r[1] == w} for w in ('gap in every group', 'at the event ceiling')})
    if mode == 'read':
        S, _ = both('67'); L = pointings(S); V = level(S, L); med = lambda v: float(np.median(v)); T = [l.split('\t') for l in open(OUT + 'beat.tsv').read().strip().split('\n')]; T = [dict(zip(T[0], r)) for r in T[1:]]; U = np.load(OUT + 'beat_weights.npz')['u']; G_ = json.load(open(PROOF))['gain']; fl = lambda r, q: float(r[q])
        print('\n1. THE BEAT, twenty minutes at a time, every piece in | light 2 to 8 keV, counts a detector a second | color, 8 to 12 over 2 to 8 keV, thousandths | per band: beat [95 in 100%s], gain, strength in 100; "none" = gain under %.0f, its best guess beside it' % (proof('beat'), G_))
        for r in T:
            c = []
            for b in BANDS: f, lo, hi, g_, st = (fl(r, b + '_' + q) for q in ('beat', 'lo', 'hi', 'gain', 'strength_percent')); c.append('%s %s%.2f [%.2f, %.2f] gain %.0f, %.2f' % (b, '' if g_ > G_ else 'none, ', f, lo, hi, g_, st) + ('; hump at %.1f gain %.0f' % (fl(r, b + '_hump'), fl(r, b + '_hump_gain')) if fl(r, b + '_hump_gain') > G_ and g_ <= G_ else ''))
            print('   %s %4s%s | %6.1f | %.2f | %s' % (r['mjd'], r['stretches'], {'whole': '', 'at the event ceiling': ' (ceiling)'}.get(r['kind'], ' (gap)'), fl(r, 'light_2_8keV'), 1e3 * fl(r, 'color_8_12_over_2_8'), ' | '.join(c)))
        print('\n2. THE BEAT ON THE LIGHT, every piece\'s whole weight in, power of the light [95 in 100, interval not proven]')
        for nm, a, z in (('5 July (counted light, one group)', 58304., 58305.), ('6 July, climbing', 58305., 58305.65), ('7 July, a beat is back', 58306.55, 58307.)):
            k = [i for i, r in enumerate(T) if a <= fl(r, 'mjd') < z and r['kind'] == 'whole']; x = np.array([fl(T[i], 'light_2_8keV') * (fl(T[i], 'counted_share') if a < 58305 else 1) for i in k]); c = np.array([fl(T[i], 'color_8_12_over_2_8') for i in k]); print('   %-34s %2d pieces, light %.1f to %.1f: ' % (nm, len(k), x.min(), x.max()) + 'all light: light^%+.1f [%+.1f, %+.1f], color^%+.1f [%+.1f, %+.1f]' % (*tilt(U[k, 0], x), *tilt(U[k, 0], c)))
        print('   6 July\'s hard rows read the overtone from 58305.29 on (it outshines the beat in hard light: twice the pitch), so no power is printed for them'); print('\n3. STACKED BY LEVEL (cut in the gaps between pointings; the beat climbs through the first one, so that stack is smeared): strongest peak, then a second with the first kept | pitch, sharpness, gain, strength in 100'); J = [(nm, b, np.concatenate(ks)) for nm, ks in V for b in range(3)]
        with fork() as ex: Y = list(ex.map(_two, [(S['P'][k][:, b].mean(0), len(k)) for _, b, k in J]))
        for (nm, b, k), ((p1, g1, x1), (p2, g2, x2)) in zip(J, Y): r = S['rate'][k][:, b].mean(); print('   %-24s %-4s %4d stretches | %.2f, q%g, gain %.0f, %.2f | %.2f, q%g, gain %.0f, %.2f' % (nm, BANDS[b], len(k), p1[0], p1[1], g1, 100 * np.sqrt(x1 / r), p2[0], p2[1], g2, 100 * np.sqrt(x2 / r)))
        print('\n4. HOW FAR THE SOFT LIGHT RUNS BEHIND THE HARD, 2 to 3 a second, pointing by pointing, ms [95 in 100%s] | share in step | swing of each light, in 100 a root(cycle a second) | the control: this stretch\'s hard light with the last one\'s soft light, in step over its error' % proof('lag')); W = []
        for nm, ks in V:
            o = []
            for k in ks:
                u = lag(S, k, 2, 3); q = (F >= 2) & (F < 3); n = S['NX'][k][:, q].mean(1); n = n[np.isfinite(n)]; d = np.nanmean(S['mid'][k]); u.update(t=S['t'][k].mean(), light=d, color=1e3 * np.nanmean(S['hard'][k]) / d, disk=np.nanmean(S['soft'][k]) / d); o.append(u); W.append((nm, u))
                print('   %.4f %3d | light %5.1f color %.2f | %+4.0f [%+.0f, %+.0f] | %.2f | soft %.2f hard %.2f | %.1f' % (u['t'], u['M'], u['light'], u['color'], u['ms'], u['lo'], u['hi'], u['step'], u['soft'], u['hard'], abs(n.mean()) / np.sqrt((abs(n - n.mean()) ** 2).sum() / 2 / len(n) / (len(n) - 1))))
            v, e = (np.array([u[q] for u in o]) for q in ('ms', 'se')); w = 1 / e ** 2; m = (v * w).sum() / w.sum(); x2 = (((v - m) / e) ** 2).sum(); print('   %s: %s' % (nm.upper(), 'one pointing' if len(o) == 1 else 'its %d pointings %s (chi2 %.0f for %d): %s' % (len(o), 'agree' if x2 / (len(o) - 1) < 2 else 'DISAGREE, no single number', x2, len(o) - 1, '%.0f +- %.0f ms' % (m, w.sum() ** -.5) if x2 / (len(o) - 1) < 2 else '%.0f to %.0f ms, middle %.0f' % (v.min(), v.max(), med(v)))))
        print('\n5. THE SAME, PITCH BY PITCH AND LEVEL BY LEVEL: turn (share of a cycle, plus = soft later) and its error; then which shape carries it, 0.25 to 8.25 a second, every bin in'); ed = [.25, .5, 1, 1.5, 2, 3, 4, 5, 6, 8, 10, 16]; X = {}
        VV = V + [('a beat is back, first half', dict(V)['a beat is back'][:4]), ('a beat is back, second half', dict(V)['a beat is back'][4:])]
        for nm, ks in VV:
            k = np.concatenate(ks); print('   %s, %d stretches: %s' % (nm.upper(), len(k), ' | '.join('%g to %g: %+.3f (%.3f)' % (a, z, u['turn'], u['err']) for a, z in zip(ed[:-1], ed[1:]) for u in [lag(S, k, a, z)]))); r = shapes(*binned(S, k, .25, 8.25, .25)); r3 = shapes(*binned(S, k, .25, 3.25, .25)); X[nm] = r; print('      %s' % said(r)); print('      %sbelow 3.25 a second alone, one wait %.0f [%.0f, %.0f] ms%s, one turn %.0f behind it' % ('held time %.0f [%.0f, %.0f] ms%s | ' % (*r['held'][1], proof('held')) if max(r['lnl'].values()) - r['lnl']['held and let go'] < 2.5 else '', *r3['wait'], proof('wait'), 2 * (r3['lnl']['one wait'] - r3['lnl']['one turn'])))
        print('   held and let go over leaking, 2 log odds: %s (planted leaking reaches %+.0f at most, planted held falls to %+.0f at least; at the climb\'s loudness planted held favors leaking by %.0f at most, planted leaking by %.0f at least: plants.json)' % (' | '.join('%s %+.0f' % (nm, 2 * (r['lnl']['held and let go'] - r['lnl']['leaking'])) for nm, r in X.items()), *json.load(open(PROOF))['held_over_leaking'], *json.load(open(PROOF))['climb_leaking_over_held']))
        print('   other fair choices of bins (from, to, wide), held and let go over leaking and over one turn, held time in ms:')
        for nm, ks in V:
            k = np.concatenate(ks); o = []
            for lo, up, w in ((.25, 6.25, .25), (.5, 8, .5), (.25, 12.25, .25), (.25, 16.25, .5), (1, 8, .25)): r = shapes(*binned(S, k, lo, up, w)); o.append('%g to %g by %g: %+.0f, %+.0f, %.0f' % (lo, up, w, 2 * (r['lnl']['held and let go'] - r['lnl']['leaking']), 2 * (r['lnl']['held and let go'] - r['lnl']['one turn']), r['held'][1][0]))
            print('      %s: %s' % (nm, ' | '.join(o)))
        print('\n6. WHERE THE SOFT LIGHT STOPS RUNNING BEHIND (first half cycle a second with the turn under zero, from 1.5 up; 16 = never) [95 in 100 of the stretches drawn again, interval not proven]: a bigger share of steady or in-step light cannot move this pitch. Weak light finds a false one: see the leaking plants')
        for nm, ks in VV: a, b = crossing(S, np.concatenate(ks)); print('   %-28s %.1f [%.1f, %.1f], never in %.0f of 100 draws' % (nm, a, *np.quantile(b, [.025, .975]), 100 * (b == 16).mean()))
        print('\n7. WHAT THE WAIT GOES WITH, one number a pointing (2 to 3 a second, error as measured plus a shared scatter fitted in): wait = A x^p, p [95 in 100, interval not proven] | misfit, 2 log odds behind the best')
        def power(x, v, e, P_=np.linspace(-12, 12, 481)):
            x = x / np.exp(np.mean(np.log(x))); A = np.linspace(1, 120, 239)[:, None]; b = np.array([[(-.5 * ((v - A * x ** p) ** 2 / (e ** 2 + h ** 2) + np.log(e ** 2 + h ** 2)).sum(1)).max() for p in P_] for h in (0., 2., 4., 8., 15., 25.)]).max(0); w = np.exp(b - b.max()); return np.interp([.5, .025, .975], (np.cumsum(w) - w / 2) / w.sum(), P_), b.max()
        v, e = (np.array([u[q] for _, u in W]) for q in ('ms', 'se')); R = {nm: power(np.array([f(u) for _, u in W]), v, e) for nm, f in (('color', lambda u: u['color']), ('light', lambda u: u['light']), ('soft over hard light', lambda u: u['disk']), ('hours since the radio flare began, before it counted as 0.5', lambda u: max((u['t'] - 58305.773) * 24, .5)))}
        for nm, (p_, b) in R.items(): print('   %s: %+.1f [%+.1f, %+.1f] | %.0f behind' % (nm, *p_, 2 * (max(r[1] for r in R.values()) - b)))
        print('\n8. THREE SEATS. Witness: the hole\'s own beat. Observer: NICER\'s seconds. Time: the radio flare, 58305.773 +- 0.006 to its peak at 58305.957 (Homan and others 2020)'); f_ = {nm: y[0][0][0] for (nm, b, _), y in zip(J, Y) if b == 0}; f_['climbing'] = med([fl(r, 'all_beat') for r in T if 58305 < fl(r, 'mjd') < 58305.65 and r['kind'] == 'whole' and fl(r, 'all_gain') > G_])
        for nm, ks in V:
            o = [u for m, u in W if m == nm]; g_ = [y[0][1] for (m, b, _), y in zip(J, Y) if m == nm and b == 0][0]; print('   %-24s wait %.0f ms in the middle | %s' % (nm, med([u['ms'] for u in o]), 'beat %.2f: %.2f of a beat' % (f_[nm], med([u['ms'] for u in o]) * f_[nm] / 1e3) if g_ > G_ else 'no beat stands (gain %.0f): the witness seat is empty' % g_))
        w = S['whole']; ledger('J1820 6 and 7 July, 16 s stretches', range(len(S['t'])), np.flatnonzero(w == 1), {nm: {i: '%.4f, light %.0f, %.1f in 100 of flicker a root(cycle a second) at 0.5 to 1.5 in soft light, %.1f in hard' % (S['t'][i], S['mid'][i], *(100 * np.sqrt(max(S[q][i][(F >= .5) & (F < 1.5)].real.mean(), 0)) for q in ('LL', 'HH'))) for i in np.flatnonzero(w == v)} for v, nm in ((0, 'a packet lost in every group'), (2, 'at the event ceiling'))})
        print('no relativity-built number used')
