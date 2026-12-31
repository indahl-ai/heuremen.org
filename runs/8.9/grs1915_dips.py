# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
# One line is changed for posting: with no pointing file this says so. Ours prints nan there.

""
import glob, json, os, re, sys, warnings; warnings.filterwarnings('ignore')
os.environ.setdefault('OMP_NUM_THREADS', '1')
from concurrent.futures import ProcessPoolExecutor
import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); D = H + '/raw/grs1915/'; X = D + 'xte/'; K = X + 'cache/'; FS = 128
def bands(desc):
    ""
    return [tuple(map(int, (b + '~' + b).split('~')[:2])) if '~' not in b else tuple(map(int, b.split('~'))) for b in re.search(r'C\[([^\]]*)\]', desc)[1].split(',')]
def load(o):
    from astropy.io import fits
    rows = []; S = []; z0 = None
    for f in sorted(glob.glob(X + 'obs/' + o + '/FS*')):
        h = fits.open(f)[1]; m = h.header['DATAMODE']; z = h.header['TIMEZERO']; z0 = z if z0 is None else z0; assert abs(z - z0) < 1e-3, (o, f, z, z0)
        if m == 'Standard1b':
            for r in h.data: S.append((float(r['Time']), np.array([np.array(r['XeCntPcu%d' % k], float).reshape(128, 8).sum(1) for k in range(5)])))
        elif m.startswith('B_'): rows.append(('B', h.data, h.header))
        elif m.startswith('E_') and '36' in m: rows.append(('E', h.data, h.header))
    a = min(s[0] for s in S); b = max(s[0] for s in S) + 128; n = int(round(b - a)); P = np.full((5, n), np.nan)
    for t, c in S: i = int(round(t - a)); P[:, i:i + 128] = c
    G = np.zeros((3, n * FS), np.float32); ok = np.zeros(n * FS, bool); top = np.zeros(n * FS, bool)
    for k, d, h in rows:
        t = np.array(d['Time'], float)
        if k == 'B':
            C = bands(h['TDDES2']); dt = h['1CDLT2']; x = np.array(d['XeCnt'], np.float32); x = x.reshape(len(t), len(C), -1); q = int(round(1 / FS / dt)); x = x.reshape(len(t), len(C), -1, q).sum(3); L = x.shape[2]; lo = [i for i, c in enumerate(C) if c[1] <= 13]; hi = [i for i, c in enumerate(C) if c[0] >= 14]; assert len(lo) + len(hi) == len(C), C
            for r, s in enumerate(t):
                i = int(round((s - a) * FS)); j = min(i + L, G.shape[1])
                if i < 0 or j <= i: continue
                G[0, i:j] = x[r][lo].sum(0)[:j - i]; G[1, i:j] = x[r][hi].sum(0)[:j - i]; ok[i:j] = True
        else:
            e = np.array(d['Event']); e = e[:, 0] if e.ndim == 2 else (e >> 15).astype(bool); u = t[e.astype(bool)]; i = np.floor((u - a) * FS + 1e-6).astype(int); i = i[(i >= 0) & (i < G.shape[1])]; G[2] += np.bincount(i, minlength=G.shape[1]); s0, s1 = int((t.min() - a) * FS), int((t.max() - a) * FS); top[max(s0, 0):s1] = True
    os.makedirs(K, exist_ok=True); np.savez_compressed(K + o + '.npz', a=a, z=z0, pcu=P, fast=G, ok=ok, top=top)
    on = np.nansum(P > 5, 0); g = ok.reshape(-1, FS).all(1); return o, n, int(np.isfinite(P[0]).sum()), int(g.sum()), int((ok & ~top).sum() / FS), dict(zip(*np.unique(on[g], return_counts=True))), float(np.nanmedian((np.where(P > 5, P, 0).sum(0) / np.maximum(on, 1))[g])), float(np.median(G.sum(0).reshape(-1, FS).sum(1)[g] / np.maximum(np.where(P > 5, P, 0).sum(0)[g], 1)))
def light(o):
    ""
    z = np.load(K + o + '.npz'); P, G, ok = z['pcu'], z['fast'], z['ok']; n = P.shape[1]; g = ok.reshape(-1, FS).all(1); s = G.reshape(3, -1, FS).sum(2); on = np.nansum(P > 5, 0).astype(float); on[on == 0] = np.nan; i = np.arange(n); k = np.isfinite(on); on = on[k][np.clip(np.searchsorted(i[k], i), 0, k.sum() - 1)]
    F = np.where(g, s.sum(0) / on, np.nan); F[F < 200] = np.nan; return F, s / on, G.sum(0), ok, on
WIN, PAD, DF = 4, 4, 1 / 16
def spectra(x, ok):
    ""
    n = len(x) // FS; h = np.hanning(WIN * FS); c = np.r_[np.repeat(x[:FS], 1), x]; k = np.arange(n); st = np.clip((k - WIN // 2) * FS + FS // 2, 0, len(x) - WIN * FS); f = np.arange(WIN * FS * PAD // 2 + 1) * FS / (WIN * FS * PAD); m = (f >= 1) & (f <= 16); S = np.full((n, m.sum()), np.nan)
    for b in range(0, n, 512):
        i = st[b:b + 512, None] + np.arange(WIN * FS); v = ok[i].all(1); y = x[i].astype(float); tot = y.sum(1); q = np.arange(WIN * FS) - (WIN * FS - 1) / 2; sl = (y * q).sum(1) / (q * q).sum(); y = y - y.mean(1, keepdims=True) - sl[:, None] * q; P = np.abs(np.fft.rfft(y * h, WIN * FS * PAD, axis=1)) ** 2 * 2 / (np.maximum(tot, 1) * (h ** 2).mean())[:, None]; P[~v | (tot < 100)] = np.nan; S[b:b + 512] = P[:, m]
    return S, f[m]
def ridge(S, f, a, b, sig=.03, lo=1.5, hi=12.):
    ""
    T = np.arange(a, b); g = np.geomspace(lo, hi, 260); R = np.full((len(T), len(g)), 0.)
    for j, t in enumerate(T):
        if np.isfinite(S[t]).all(): p = S[t]; c = np.median(np.lib.stride_tricks.sliding_window_view(np.pad(p, 40, mode='reflect'), 81), 1); R[j] = np.interp(g, f, np.log(np.maximum(p, .3) / np.maximum(c, 1.)))
    L = np.log(g); W = -((L[:, None] - L[None]) ** 2) / (2 * sig ** 2); A = R[0].copy(); B = np.zeros(R.shape, int)
    for j in range(1, len(T)): Q = W + A[None]; B[j] = Q.argmax(1); A = Q.max(1) + R[j]
    k = [int(A.argmax())]
    for j in range(len(T) - 1, 0, -1): k.append(B[j][k[-1]])
    k = np.array(k[::-1]); return g[k], R[np.arange(len(T)), k]
def beats(x, ok, nu, a):
    ""
    n = len(nu); t = np.arange(n * FS) / FS; v = np.interp(t, np.arange(n) + .5, nu); ph = np.cumsum(v) / FS; y = x[a * FS:(a + n) * FS].astype(float); m = np.convolve(np.pad(y, FS, mode='reflect'), np.ones(2 * FS) / (2 * FS), 'same')[FS:-FS]; y = np.where(ok[a * FS:(a + n) * FS], y / np.maximum(m, 1e-9) - 1, 0); z = y * np.exp(-2j * np.pi * ph); w = np.hanning(FS + 1); w /= w.sum(); z = np.convolve(z, w, 'same'); d = np.angle(z[1:] * np.conj(z[:-1])); A = np.abs(z); return ph[-1], ph[-1] + float(d.sum()) / (2 * np.pi), z
def plant(o, a, b, seed, q=8., rms=.12, noise=.12):
    ""
    g = np.random.default_rng(seed); F, s, x, ok, on = light(o); n = b - a; m = np.convolve(np.pad(np.nan_to_num(F * on, nan=1e3)[a:b], 8, mode='edge'), np.ones(9) / 9, 'same')[8:-8]; u = np.linspace(0, 1, n); lo = g.uniform(2.2, 3.8); nu = lo + g.uniform(4, 6) * np.exp(-u * n / g.uniform(40, 90)) + g.uniform(1, 2.5) * u ** 1.5 + g.uniform(1, 2.5) * np.exp(-(1 - u) * n / 50); t = np.arange(n * FS) / FS; v = np.interp(t, np.arange(n) + .5, nu); base = np.interp(t, np.arange(n) + .5, m) / FS
    def lor(v, dv):
        z = np.zeros(len(v), complex); e = (g.normal(size=len(v)) + 1j * g.normal(size=len(v))); k = np.exp(-np.pi * dv / FS); r = np.exp(2j * np.pi * v / FS) * k; s0 = np.sqrt(1 - k ** 2); c = 0j
        for i in range(len(v)): c = c * r[i] + s0[i] * e[i]; z[i] = c
        return z
    z = lor(v, v / q); br = lor(np.zeros(len(v)), np.full(len(v), 3.)).real; real = float(np.unwrap(np.angle(z))[-1] - np.angle(z[0])) / (2 * np.pi); y = base * np.exp(rms * z.real + noise * br * .7); return g.poisson(np.maximum(y, 0)).astype(np.float32), nu, real
def test(k):
    o, a, b = [('50703-01-36-01', 1246, 2371), ('20402-01-45-00', 183, 745), ('50703-01-38-00', 872, 2342), ('60701-01-07-01', 1129, 1269), ('90701-01-10-01', 144, 1001), ('70702-01-16-00', 337, 2312)][k % 6]; q, r = [(8, .12), (5, .08), (12, .15)][k // 6 % 3]; x, nu, real = plant(o, a, b, 100 + k, q, r); ok = np.ones(len(x), bool); S, f = spectra(x, ok); tr, sc = ridge(S, f, 0, b - a); s1, s2, z = beats(x, ok, tr, 0); return k, o, b - a, q, r, float(nu.sum()), real, s1, s2, float(np.mean(np.abs(tr / nu - 1) < .1))

DIPS = [(1, '10408-01-44-00', 6406, 7932, ''), (2, '10408-01-44-00', 18364, 19697, ''), (3, '10408-01-44-00', 12228, 14184, 'end'), (4, '20402-01-45-00', 183, 745, ''), (5, '20402-01-45-00', 1687, 2241, ''), (6, '20402-01-45-00', 12946, 13488, ''),
 (7, '20402-01-52-01', 225, 992, ''), (8, '20402-01-52-01', 1538, 2064, 'end'), (9, '20402-01-52-02', 590, 1356, ''), (10, '40703-01-18-00', 0, 437, 'start'), (11, '40703-01-18-00', 982, 1982, ''), (12, '40703-01-18-00', 4959, 5400, 'start'), (13, '40703-01-18-00', 6544, 7428, ''),
 (14, '40703-01-19-00', 0, 1468, 'start'), (15, '40703-01-19-00', 1693, 3104, ''), (16, '40703-01-19-01', 0, 1410, 'both'), (17, '40703-01-35-00', 750, 1506, ''), (18, '40703-01-35-00', 0, 409, 'start'), (19, '50703-01-29-00', 0, 1827, 'start'), (20, '50703-01-36-01', 1246, 2371, ''),
 (21, '50703-01-36-00G', 31, 1040, ''), (22, '50703-01-37-01', 0, 553, 'start'), (23, '50703-01-37-01', 1299, 2375, ''), (24, '50703-01-37-00', 457, 1405, ''), (25, '50703-01-37-00', 2195, 2868, 'end'), (26, '50703-01-37-00', 5683, 6638, ''), (27, '50703-01-37-00', 7706, 8521, 'end'),
 (28, '50703-01-38-00', 872, 2342, ''), (29, '50703-01-38-00', 2701, 3415, 'end'), (30, '50703-01-38-01', 214, 2042, ''), (31, '50703-01-38-01', 4767, 6180, 'both'), (32, '50703-01-39-00', 0, 848, 'start'), (33, '50703-01-47-00', 162, 1302, ''), (34, '50703-01-47-02', 375, 1289, 'end'),
 (35, '60702-01-01-27', 159, 2175, 'end'), (36, '60702-01-01-28', 342, 1772, 'end'), (37, '60701-01-07-01', 1129, 1269, ''), (38, '60701-01-07-01', 1765, 1837, ''), (39, '60701-01-07-01', 1964, 2046, ''), (40, '70702-01-16-00', 337, 2312, ''), (41, '90701-01-10-01', 144, 1001, ''),
 (44, '90105-03-02-03', 19, 1509, 'start'), (45, '90105-03-02-04', 665, 1829, 'end'), (46, '90701-01-34-00', 0, 204, 'start'), (47, '90701-01-34-00', 6498, 7292, ''), (53, '91701-01-39-00', 1061, 1883, 'end'), (54, '91701-01-39-01', 1, 828, ''),
 (0, '10408-01-44-00', 925, 2180, ''), (0, '10408-01-44-00', 8180, 8420, 'end'), (0, '40703-01-18-00', 8229, 8395, 'end'), (0, '40703-01-19-01', 2145, 3327, 'end'), (0, '50703-01-29-00', 5956, 8244, ''), (0, '50703-01-29-00', 12137, 14494, 'end'), (0, '50703-01-29-00', 2852, 3036, 'end'),
 (0, '50703-01-36-00G', 2534, 2660, 'end'), (0, '50703-01-38-00', 0, 743, 'start'), (0, '50703-01-38-01', 2346, 2495, 'end'), (0, '90701-01-34-00', 5199, 5377, 'start'), (0, '90701-01-10-01', 2080, 2262, 'end'), (0, '91701-01-39-01', 1479, 1846, 'end'),
 (0, '20402-01-45-00', 16367, 16512, 'both'), (0, '20402-01-45-00', 17807, 17901, 'start')]
def one(d):
    ""
    row, o, a, b, cut = d; F, s, x, ok, on = light(o); S, f = spectra(x, ok); nu, sc = ridge(S, f, a, b); tr, ph, z = beats(x, ok, nu, a); return dict(row=row, obs=o, a=a, b=b, cut=cut, nu=nu.tolist(), sc=sc.tolist(), track=float(tr), phase=float(ph))
def fill(v):
    ""
    v = np.array(v, float); k = np.isfinite(v) & (v > 0); return np.exp(np.interp(np.arange(len(v)), np.flatnonzero(k), np.log(v[k])))
def epoch(o): return 3 if o[:5] in ('10408', '20402') else 4 if o[:5] == '40703' else 5
def sky(o):
    ""
    from astropy.io import fits
    z = np.load(K + o + '.npz'); f = glob.glob(X + 'obs/' + o + '/x*.xfl.gz')
    if not f: return None
    d = fits.open(f[0])[1].data; T = np.arange(z['pcu'].shape[1]) + float(z['a']); i = np.clip(np.searchsorted(d['Time'], T) - 1, 0, len(d) - 1); return (d['ELV'][i] > 10) & (d['OFFSET'][i] < .02)
def column(d):
    ""
    row, o, a, b, cut = d; F, s, x, ok, on = light(o); S, f = spectra(x, ok); nu, sc = ridge(S, f, a, b); tr, ph, z = beats(x, ok, nu, a); seen = np.isfinite(F[a:b]) & np.isfinite(S[a:b]).all(1); q = sky(o); n = b - a; nu = fill(np.where(seen, nu, np.nan)); L = fill(np.where(seen, F[a:b], np.nan)); r = dict(row=row, obs=o, a=a, b=b, cut=cut, sec=n, unseen=int((~seen).sum()), sky=float('nan') if q is None else float(q[a:b].mean()), beats=float(nu.sum()), phase=ph + float(nu.sum()) - tr)
    N = np.nanmean(x.reshape(-1, FS)[a:b].sum(1)); w = np.hanning(FS + 1); w /= w.sum(); w2 = (w ** 2).sum(); amp = lambda i, j: float(np.sqrt(max(2 * (np.mean(np.abs(z[i * FS:j * FS]) ** 2) - w2 * FS / np.mean(x[(a + i) * FS:(a + j) * FS].reshape(-1, FS).sum(1))), 0))) if j - i > 5 else float('nan')
    broad = lambda i, j: float(np.sqrt(max(np.nanmean((S[a + i:a + j] - 2).sum(1) * (f[1] - f[0]) / (F * on)[a + i:a + j]), 0)))
    k = lambda v: np.convolve(np.pad(v, 7, mode='edge'), np.ones(15) / 15, 'valid'); m, l = k(nu), k(L); u = int(m.argmin()); lb = int(l.argmin()); e = min(50, n); H3 = np.where(s[0] > 0, s[2] / s[0], np.nan)[a:b]
    m60 = np.convolve(nu, np.ones(60) / 60, 'valid') if n > 60 else np.array([nu.mean()]); r.update(mean_pitch=float(nu.mean()), low_pitch=float(m.min()), low_pitch60=float(m60.min()), pitch_at_dark=float(m[lb]), bottom_s=float((nu < m.min() + .5).sum()), low_at=u, climb_s=n - u, climb_beats=float(nu[u:].sum()), light_low_at=lb, end_pitch=float(np.median(nu[-25:-5])), end_light=float(np.median(L[-25:-5])), low_light=float(l.min()), spike=float(np.nanmax(F[max(b - 3, 0):b + 3])), hard=float(np.nanmedian(H3)))
    r.update(early_pitch=float(np.median(nu[5:35])), early_fall=float(np.polyfit(np.arange(5, min(105, n)), np.log(nu[5:105]), 1)[0]) if n > 60 else float('nan'), early_amp=amp(5, min(65, n)), amp=amp(5, n - 5), early_broad=broad(5, min(65, n)), broad=broad(5, n - 5), last200_beats=float(nu[-200:].sum()) if n >= 200 else float('nan'))
    inside = np.zeros(len(F), bool)
    for _, o2, i, j, _ in DIPS: inside[i:j] |= o2 == o
    B = F[max(0, a - 100):a]; W = F[~inside & (np.arange(len(F)) < len(F) - 5)]; lev = dict(before=float(np.nanmean(B)) if np.isfinite(B).sum() >= 20 and cut not in ('start', 'both') else float('nan'), shoulder=float(l[:max(min(100, n // 3), 8)].max()) if cut not in ('start', 'both') else float('nan'), outside=float(np.nanmean(W)) if np.isfinite(W).sum() >= 40 else float('nan'))
    for c, v in lev.items(): r['level_' + c] = v; g = 1 - L / v; r['gone_s_' + c] = float(g.sum()); r['gone_b_' + c] = float((g * nu).sum()); r['gone_counts_' + c] = float((v - L).sum())
    r['light_sum'] = float(L.sum()); r['_nu'], r['_L'] = nu.tolist(), L.tolist(); return r
def rival(R):
    ""
    P = sorted({r['obs'] for r in R}); st = 5; Y = [(r['obs'], epoch(r['obs']), np.log(np.array(r['_L'])[::st]), np.log(np.array(r['_nu'])[::st])) for r in R]
    for r in R:
        A, y = [], []
        for o, e, l, v in Y:
            if o != r['obs']: A.append(np.c_[l, l ** 2, [[float(e == 3), float(e == 4), float(e == 5)]] * len(l)]); y.append(v)
        c = np.linalg.lstsq(np.concatenate(A), np.concatenate(y), rcond=None)[0]; l = np.log(np.array(r['_L'])); g = np.exp(c[0] * l + c[1] * l ** 2 + c[2 + epoch(r['obs']) - 3]); r['light_beats'] = float(g.sum()); r['light_low'] = float(np.convolve(np.pad(g, 7, mode='edge'), np.ones(15) / 15, 'valid').min()); r['own'] = r['beats'] / r['light_beats']; r['light_miss'] = float(np.std(np.log(np.array(r['_nu']) / g)))
    return R
if __name__ == '__main__' and sys.argv[1] == 'load':
    with ProcessPoolExecutor(4) as p:
        for r in p.map(load, sorted(os.listdir(X + 'obs'))): print('%-16s span %5d s | slow light curve %5d s | fast %5d s (without the top band %d s) | detectors on %s | middle %.0f counts/s each | fast over slow counts %.3f' % (r[0], r[1], r[2], r[3], r[4], {int(k): int(v) for k, v in r[5].items()}, r[6], r[7]))
if __name__ == '__main__' and sys.argv[1] == 'plant':
    with ProcessPoolExecutor(4) as p: R = list(p.map(test, range(36)))
    for r in R: print('plant %2d on %-15s %5d s, sharpness %2d, strength %.2f | true track %.0f beats, turns the planted beat really made %.0f | track says %.0f (%+.1f%%), followed phase %.0f (%+.1f%%) | seconds within 10%% of the true pitch %.0f%%' % (*r[:7], r[7], 100 * (r[7] / r[5] - 1), r[8], 100 * (r[8] / r[6] - 1), 100 * r[9]))
    e = np.array([[r[7] / r[5] - 1, r[8] / r[6] - 1] for r in R]) * 100; print('track over the truth: middle %+.2f%%, 95%% inside %.1f%% | followed phase over the turns made: middle %+.2f%%, 95%% inside %.1f%%' % (np.median(e[:, 0]), np.quantile(np.abs(e[:, 0]), .95), np.median(e[:, 1]), np.quantile(np.abs(e[:, 1]), .95)))
if __name__ == '__main__' and sys.argv[1] == 'track':
    import json
    with ProcessPoolExecutor(4) as p: R = list(p.map(one, DIPS))
    json.dump(R, open(X + 'tracks.json', 'w'))
    for r in R: nu, sc = np.array(r['nu']), np.array(r['sc']); print('%2s %-15s %5d to %5d %-5s | %4d s | beats %6.0f by track, %6.0f by phase (%+.1f%%) | pitch first 20 s %.1f, lowest %.1f after %4d s, last 30 s %.1f | seconds where the beat stands over its surroundings by x3: %.0f%%' % (r['row'] or '-', r['obs'], r['a'], r['b'], r['cut'], len(nu), r['track'], r['phase'], 100 * (r['phase'] / r['track'] - 1), np.median(nu[:20]), nu.min(), nu.argmin(), np.median(nu[-30:]), 100 * np.mean(sc > np.log(3))))
if __name__ == '__main__' and sys.argv[1] == 'read':
    import json
    with ProcessPoolExecutor(4) as p: R = rival(list(p.map(column, DIPS)))
    json.dump(R, open(X + 'dips.json', 'w')); C = [k for k in R[0] if k[0] != '_']
    with open(H + '/grs1915_dips.tsv', 'w') as o:
        print('# written by grs1915_dips.py read: every dip in the 28 RXTE pointings, the hole\'s own numbers; table row 0 = not in the paper\'s table', file=o); print(*C, sep='\t', file=o)
        for r in R: print(*('%.5g' % r[c] if isinstance(r[c], float) else r[c] for c in C), sep='\t', file=o)
    for r in R: print('%2s %-15s %-5s | %4d s (%d unseen, on target %s) | beats %5.0f, by phase %5.0f, by light alone %5.0f (x%.2f) | low %.1f a second at %3d s, light lowest at %3d s | climb %4d s, %5.0f beats | ends at %.1f a second, light %4.0f, spike %5.0f | light gone, in seconds of the level %4.0f before %4.0f shoulder %4.0f outside | in beats %5.0f %5.0f %5.0f | early: %.1f a second, falls %.2f%% a second, beat %.1f%%, all flicker %.1f%%; whole dip beat %.1f%%' % (r['row'] or '-', r['obs'], r['cut'], r['sec'], r['unseen'], '%.0f%%' % (100 * r['sky']) if r['sky'] == r['sky'] else 'not known, no pointing file', r['beats'], r['phase'], r['light_beats'], r['own'], r['low_pitch'], r['low_at'], r['light_low_at'], r['climb_s'], r['climb_beats'], r['end_pitch'], r['end_light'], r['spike'], r['gone_s_before'], r['gone_s_shoulder'], r['gone_s_outside'], r['gone_b_before'], r['gone_b_shoulder'], r['gone_b_outside'], r['early_pitch'], 100 * r['early_fall'], 100 * r['early_amp'], 100 * r['early_broad'], 100 * r['amp']))
def data():
    import csv, json
    T = {int(r['n']): r for r in csv.DictReader((l for l in open(H + '/grs1915_throws.tsv') if l[0] != '#'), delimiter='\t')}; R = {r['row']: r for r in json.load(open(X + 'dips.json')) if r['row']}
    for n, r in R.items(): r.update(printed=float(T[n]['dip_s']), index=T[n]['index'], cls=T[n]['class'], day=int(float(T[n]['day'])), **{k: float(T[n][c]) if T[n][c] else np.nan for k, c in (('height', 'height_mJy'), ('width', 'width_s'), ('fluence', 'fluence_Jys'))})
    return R, T
COLS = [('printed', 'seconds, as printed'), ('beats', 'beats'), ('phase', 'beats, by phase'), ('light_beats', 'beats guessed from light alone'), ('mean_pitch', 'mean pitch'), ('low_at', 'seconds down to the lowest pitch'), ('climb_s', 'seconds from lowest pitch to the spike'), ('climb_beats', 'beats from lowest pitch to the spike'), ('low_pitch', 'lowest pitch'), ('low_pitch60', 'lowest pitch, 60 s mean'), ('pitch_at_dark', 'pitch where the light is lowest'), ('bottom_s', 'seconds within 0.5 a second of the lowest pitch (their measure, astro-ph/0510061)'), ('light_low', 'lowest pitch guessed from light alone'), ('low_light', 'lowest light'), ('end_pitch', 'pitch just before the spike'), ('end_light', 'light just before the spike'), ('spike', 'height of the spike'),
 ('early_pitch', 'pitch in the first 30 s'), ('early_fall', 'how fast the pitch falls, first 100 s'), ('early_amp', 'strength of the beat, first 60 s'), ('early_broad', 'all flicker, first 60 s'), ('amp', 'strength of the beat, whole dip'), ('broad', 'all flicker, whole dip'), ('own', 'beats over the light-alone guess'), ('hard', 'top band over bottom band'), ('light_sum', 'light that did come out'),
 ('gone_s_before', 'light gone, in seconds of the level before'), ('gone_b_before', 'light gone, in beats of the level before'), ('gone_counts_before', 'light gone, in counts, level before'), ('gone_s_shoulder', 'light gone, seconds, level at the shoulder'), ('gone_b_shoulder', 'light gone, beats, level at the shoulder'), ('gone_s_outside', 'light gone, seconds, level outside dips'), ('gone_b_outside', 'light gone, beats, level outside dips'), ('level_before', 'the level before the dip')]
rk = lambda v: np.argsort(np.argsort(v, kind='stable'), kind='stable').astype(float)
def rank(x, y):
    from scipy.stats import rankdata
    return float(np.corrcoef(rankdata(x), rankdata(y))[0, 1])
def days(R, k, y, pick):
    ""
    f = (lambda v: v) if k == 'early_fall' else np.log; q = [r for r in R.values() if pick(r) and np.isfinite(r[k]) and np.isfinite(r[y]) and (k == 'early_fall' or r[k] > 0)]; D = sorted({r['day'] for r in q}); return D, np.array([np.mean([f(r[k]) for r in q if r['day'] == d]) for d in D]), np.array([np.mean([np.log(r[y]) for r in q if r['day'] == d]) for d in D]), len(q)
def miss(x, y):
    ""
    e = [];
    for i in range(len(x)): k = np.arange(len(x)) != i; c = np.polyfit(x[k], y[k], 1); e.append(y[i] - np.polyval(c, x[i]))
    return np.array(e)
def shuffled(x, y, n=20000, seed=5):
    from scipy.stats import rankdata
    g = np.random.default_rng(seed); a, b = rankdata(x), rankdata(y); a, b = (a - a.mean()) / a.std(), (b - b.mean()) / b.std(); P = np.argsort(g.random((n, len(b))), 1); r = (a[None] * b[P]).mean(1); return float((np.abs(r) >= abs((a * b).mean()) - 1e-9).mean())
SETS = [('every full dip with a throw', lambda r: not r['cut'] or r['row'] == 32), ('without the 140 s dip', lambda r: (not r['cut'] or r['row'] == 32) and r['row'] != 37), ('their index 1 and 2', lambda r: (not r['cut'] or r['row'] == 32) and r['index'] in '12'), ('their index 1 and 2, without the 140 s dip', lambda r: (not r['cut'] or r['row'] == 32) and r['index'] in '12' and r['row'] != 37)]
if __name__ == '__main__' and sys.argv[1] == 'compare':
    R, T = data(); looks = 0
    for y in ('height', 'fluence', 'width'):
        for name, pick in SETS:
            rows = []
            for k, label in COLS:
                D, a, b, n = days(R, k, y, pick); looks += 1; rows.append((rank(a, b), shuffled(a, b), np.exp(np.sqrt((miss(a, b) ** 2).mean())), np.polyfit(a, b, 1)[0], len(D), n, label))
            null = np.exp(np.sqrt(np.mean([(b[i] - np.delete(b, i).mean()) ** 2 for i in range(len(b))]))); print('\nthrow %s against each column | %s: %d dips on %d days | no column at all misses by x%.2f' % (y, name, rows[0][5], rows[0][4], null))
            for r in sorted(rows, key=lambda r: -abs(r[0])): print('   rank %+.2f, shuffled days as strong %.4f | a line through the other days misses by x%.2f | slope %+.2f | %s%s' % (*r[:4], r[6], '' if r[5] == rows[0][5] else ' (%d dips on %d days)' % (r[5], r[4])))
    print('\nlooked at %d column-by-throw readings (%d columns, 3 measures of the throw, %d sets)' % (looks, len(COLS), len(SETS)))
def partial(x, y, z):
    ""
    from scipy.stats import rankdata
    a, b, c = (rankdata(v) for v in (x, y, z)); left = lambda v: v - np.polyval(np.polyfit(c, v, 1), c); u, v = left(a), left(b); g = np.random.default_rng(6); r = np.corrcoef(u, v)[0, 1]; m = np.array([np.corrcoef(u, v[g.permutation(len(v))])[0, 1] for _ in range(4000)]); return r, float((np.abs(m) >= abs(r) - 1e-9).mean())
if __name__ == '__main__' and sys.argv[1] == 'more':
    from scipy.stats import rankdata
    R, T = data(); full = SETS[0][1]; ks = [k for k, _ in COLS]; lab = dict(COLS); z = lambda v: (rankdata(v) - rankdata(v).mean()) / rankdata(v).std()
    print('A. THE BEST OF ALL COLUMNS, against the best that shuffled days give (one vote a day, throw height)')
    for name, pick in SETS + [('their index 3 only', lambda r: full(r) and r['index'] == '3')]:
        Z = []; names = []
        for k in ks:
            D, a, b, n = days(R, k, 'height', pick)
            if k == ks[0]: D0, y = D, b
            if D == D0: Z.append(z(a)); names.append(k)
        Z = np.array(Z); w = z(y); r = Z @ w / len(w); g = np.random.default_rng(7); P = np.argsort(g.random((20000, len(w))), 1); m = np.abs(Z @ w[P].T / len(w)).max(0); i = np.abs(r).argmax(); lp = r[names.index('low_pitch')]; print('   %-45s %2d days | best column: %s, rank %+.2f | a best this strong in shuffled days: %.3f of %d columns tried | lowest pitch %+.2f, beaten by the best of shuffled columns %.3f' % (name, len(w), lab[names[i]], r[i], (m >= abs(r[i]) - 1e-9).mean(), len(names), lp, (m >= abs(lp) - 1e-9).mean()))
    print('\nB. LOWEST PITCH AGAINST ITS RIVALS, one vote a day, throw height')
    for name, pick in SETS:
        D, y = (lambda q: (q[0], q[2]))(days(R, 'low_pitch', 'height', pick)); V = {k: days(R, k, 'height', pick)[1] for k in ('low_pitch', 'low_light', 'light_low', 'printed', 'beats', 'light_beats', 'mean_pitch', 'bottom_s')}
        print('   %s (%d days)' % (name, len(D)))
        for a, b in (('low_pitch', 'light_low'), ('light_low', 'low_pitch'), ('low_pitch', 'low_light'), ('low_light', 'low_pitch'), ('low_pitch', 'bottom_s'), ('bottom_s', 'low_pitch'), ('low_pitch', 'printed'), ('printed', 'low_pitch'), ('beats', 'printed'), ('printed', 'beats'), ('beats', 'light_beats')): print('      %-32s with %-32s held fixed: rank %+.2f, shuffled as strong %.3f' % (lab[a], lab[b], *partial(V[a], y, V[b])))
        print('      lowest pitch against lowest light: rank %+.2f' % rank(V['low_pitch'], V['low_light'])); print('      each day left out in turn, lowest pitch against the throw: rank %+.2f to %+.2f' % tuple(f(rank(np.delete(V['low_pitch'], i), np.delete(y, i)) for i in range(len(y))) for f in (min, max)))
    print('\nB2. LIGHT GONE MISSING, the three ways to set the level, one vote a day, throw height')
    for name, pick in SETS + [('their index 3 only', lambda r: full(r) and r['index'] == '3'), ('every full dip but dip 17', lambda r: full(r) and r['row'] != 17)]:
        o = []
        for u in 'sb':
            for c in ('before', 'shoulder', 'outside'): D, a, b, n = days(R, 'gone_%s_%s' % (u, c), 'height', pick); o.append('%s %+.2f (%.3f, %d days)' % (c, rank(a, b), shuffled(a, b), len(D)))
        print('   %-45s in seconds: %s | in beats: %s' % (name, ', '.join(o[:3]), ', '.join(o[3:])))
        D, a, b, n = days(R, 'gone_s_outside', 'height', pick); D2, c, _, _ = days(R, 'low_pitch', 'height', pick); k = [D2.index(d) for d in D]; print('      %-42s light gone (outside) with lowest pitch held fixed %+.2f (%.3f) | lowest pitch with light gone held fixed %+.2f (%.3f)' % ('', *partial(a, b, c[k]), *partial(c[k], b, a)))
    print('\nC. CUT DIPS AND THE TWO WITH NO THROW, dip by dip (dips of one day are not independent)')
    q = [r for r in R.values() if np.isfinite(r['height'])]; show = lambda s, v: print('   %-70s %2d dips on %2d days | dip by dip rank %+.2f | one vote a day %+.2f, shuffled as strong %.4f' % (s, len(v), len({r['day'] for r in v}), rank([r['low_pitch'] for r in v], [r.get('h', r['height']) for r in v]), rank(*(a := [[np.mean([np.log(r[c] if c != 'h' else r.get('h', r['height'])) for r in v if r['day'] == d]) for d in sorted({r['day'] for r in v})] for c in ('low_pitch', 'h')])), shuffled(*map(np.array, a))))
    show('full dips', [r for r in q if full(r)]); show('and the cut ones whose bottom is in the data (34, 45)', [r for r in q if full(r) or r['row'] in (34, 45)]); show('and the two cut at the start, their lowest seen (44, 46)', q); show('and the two with no throw, set at their 2 mJy limit (38, 39)', q + [dict(R[n], h=2.) for n in (38, 39)])
    print('\nD. SECONDS WITH EVERY DIP THE PAPER HAS, its other telescope too'); Q = [dict(n=n, day=int(float(r['day'])), s=float(r['dip_s']), h=float(r['height_mJy'])) for n, r in T.items() if r['height_mJy'] and (r['lower_limit'] == '0')]
    for s, v in (('every full dip', Q), ('without the dips under 200 s', [r for r in Q if r['s'] >= 200])): D = sorted({r['day'] for r in v}); a = [np.array([np.mean([np.log(r[c]) for r in v if r['day'] == d]) for d in D]) for c in 'sh']; print('   %-32s %2d dips, rank %+.2f | %2d days, rank %+.2f, shuffled as strong %.4f' % (s, len(v), rank([r['s'] for r in v], [r['h'] for r in v]), len(D), rank(*a), shuffled(*a)))
    print('\nE. WHAT IS THE SAME AT THE END OF EVERY DIP? spread over days of every dip seen whole (x1.00 = always the same)')
    import json; A = [r for r in json.load(open(X + 'dips.json')) if not r['cut']]; day = lambda r: r['obs'][:11]
    for s, v in (('all %d whole dips' % len(A), A), ('without the three short ones', [r for r in A if r['sec'] > 200])):
        U = sorted({day(r) for r in v}); sp = lambda f: np.exp(np.std([np.mean([np.log(f(r)) for r in v if day(r) == d]) for d in U], ddof=1)); at = lambda r, u: np.mean(np.array(r['_nu'])[(i := int(r['low_at'] + u * (r['climb_s'] - 25))):i + 20]); lt = lambda r, u: np.mean(np.array(r['_L'])[(i := int(r['low_at'] + u * (r['climb_s'] - 25))):i + 20])
        print('   %s, %d pointing groups: seconds x%.2f | beats x%.2f | seconds from lowest pitch x%.2f | beats from lowest pitch x%.2f | pitch along the climb, at the bottom x%.2f, a quarter x%.2f, half x%.2f, three quarters x%.2f, the end x%.2f | light the same way x%.2f x%.2f x%.2f x%.2f x%.2f' % (s, len(U), sp(lambda r: r['sec']), sp(lambda r: r['beats']), sp(lambda r: r['climb_s']), sp(lambda r: r['climb_beats']), *(sp(lambda r: at(r, u)) for u in (0, .25, .5, .75, 1)), *(sp(lambda r: lt(r, u)) for u in (0, .25, .5, .75, 1))))
        D = [np.array([np.mean([np.log(f(r)) for r in v if day(r) == d]) for d in U]) for f in (lambda r: r['sec'], lambda r: r['mean_pitch'], lambda r: at(r, 1))]; print('      does a dip with a faster beat end sooner? slope of seconds on mean pitch %+.2f (0 = keeps our seconds, -1 = keeps its own count), rank %+.2f, shuffled as strong %.3f | end pitch against length: rank %+.2f, shuffled as strong %.3f' % (np.polyfit(D[1], D[0], 1)[0], rank(D[1], D[0]), shuffled(D[1], D[0]), rank(D[0], D[2]), shuffled(D[0], D[2])))
        for d in U: w = [r for r in v if day(r) == d]; print('      %-12s %d | seconds %s | lowest %s | end pitch %s' % (d, len(w), ' '.join('%d' % r['sec'] for r in w), ' '.join('%.1f' % r['low_pitch'] for r in w), ' '.join('%.1f' % at(r, 1) for r in w))) if v is A else None
if __name__ == '__main__' and sys.argv[1] == 'line':
    from scipy.optimize import curve_fit
    R, T = data(); full = SETS[0][1]; Q = [r for r in R.values() if (np.isfinite(r['height']) and (full(r) or r['row'] in (34, 45))) or r['row'] in (38, 39)]; h = np.array([r['height'] if np.isfinite(r['height']) else 0. for r in Q]); day = np.array([r['day'] for r in Q]); w = np.array([1 / (day == d).sum() for d in day]); lim = np.array([r['row'] in (38, 39) for r in Q])
    lin = lambda x, a, b: np.maximum(a - b * x, 0); up = lambda x, a, b: np.maximum(a + b * x, 0); sat = lambda x, S, x0, t: np.where(x > x0, S * (1 - np.exp(-(x - x0) / abs(t))), 0.)
    F = [('nothing: the mean of the other days', None, None, None), ('lowest pitch, straight line down to zero', 'low_pitch', lin, (150, 28)), ('pitch where the light is lowest, line', 'pitch_at_dark', lin, (150, 28)), ('mean pitch, line', 'mean_pitch', lin, (200, 30)), ('lowest light, line', 'low_light', lin, (150, .05)), ('lowest pitch guessed from light alone, line', 'light_low', lin, (150, 28)), ('seconds near the bottom, rise-and-level', 'bottom_s', sat, (95, 40, 100)), ('seconds, line', 'sec', up, (30, .04)), ('seconds, their rise-and-level form', 'sec', sat, (95, 100, 300)), ('beats, line', 'beats', up, (30, .01)), ('beats, rise-and-level', 'beats', sat, (95, 500, 1200)), ('beats guessed from light, rise-and-level', 'light_beats', sat, (95, 400, 1200)), ('light gone in seconds, outside level, rise-and-level', 'gone_s_outside', sat, (95, 40, 200)), ('light gone in beats, outside level, rise-and-level', 'gone_b_outside', sat, (95, 200, 800))]
    def fit(f, x, p0, k):
        try: return curve_fit(f, x[k], h[k], p0=p0, sigma=1 / np.sqrt(w[k]), maxfev=20000)[0]
        except RuntimeError: return None
    print('%d dips on %d days: every full one with a throw, two cut ones whose bottom is seen, two with no throw set at zero' % (len(Q), len(set(day)))); g = np.random.default_rng(8)
    for name, col, f, p0 in F:
        x = None if col is None else np.array([r[col] for r in Q]); e = np.zeros(len(Q)); bad = 0
        for d in sorted(set(day)):
            k = day != d; c = None if col is None else fit(f, x, p0, k); bad += col is not None and c is None; e[~k] = h[~k] - (np.average(h[k], weights=w[k]) if c is None else f(x[~k], *c))
        ed = {d: np.sqrt((e[day == d] ** 2).mean()) for d in sorted(set(day))}; c = None if col is None else fit(f, x, p0, np.ones(len(Q), bool)); s = '' if c is None else ' | fit to all: ' + ', '.join('%.4g' % v for v in c) + (' (zero at %.2f)' % (c[0] / c[1]) if f is lin else ''); print('   %-52s misses a day it has not seen by %5.1f mJy | without the day of the three short dips %5.1f | that day %5.1f | worst other day %s%s%s' % (name, np.sqrt(np.mean([v ** 2 for v in ed.values()])), np.sqrt(np.mean([v ** 2 for d, v in ed.items() if d != 52171])), ed[52171], '%d %.0f' % max(((d, v) for d, v in ed.items() if d != 52171), key=lambda q: q[1]), s, ' | %d days fell back to the mean' % bad if bad else ''))
    print('\nthe line in lowest pitch, dip by dip'); c = fit(lin, np.array([r['low_pitch'] for r in Q]), (150, 28), np.ones(len(Q), bool))
    for r, y in sorted(zip(Q, h), key=lambda q: q[0]['low_pitch']): print('   dip %2d day %d %-6s index %s | lowest %.2f a second, %4d s in, %4d s before the spike | throw %5.1f mJy, the line %5.1f' % (r['row'], r['day'], r['cls'], r['index'] or '-', r['low_pitch'], r['low_at'], r['climb_s'], y, lin(r['low_pitch'], *c)))
    print('\nwhat the line gives for the dips with no throw in the paper, bottom in the data')
    for r in json.load(open(X + 'dips.json')):
        if (r['row'] not in {q['row'] for q in Q} or not r['row']) and r['cut'] not in ('start', 'both') and r['climb_s'] > 60: print('   dip %-10s %-15s %5d to %5d %-3s | lowest %.2f a second | the line %5.1f mJy' % (r['row'] or 'not listed', r['obs'], r['a'], r['b'], r['cut'], r['low_pitch'], lin(r['low_pitch'], *c)))
    z = [r for r in Q if r['sec'] > 200 and not r['cut']]; print('in the %d full dips over 200 s the lowest pitch comes %d to %d s before the spike, middle %d' % (len(z), min(r['climb_s'] for r in z), max(r['climb_s'] for r in z), np.median([r['climb_s'] for r in z])))
    print('\nthe end of a dip with the gain settings evened out (each setting to its own middle), whole dips by pointing group'); import json; A = [r for r in json.load(open(X + 'dips.json')) if not r['cut']]
    for s, v in (('all', A), ('without the three short ones', [r for r in A if r['sec'] > 200])):
        U = sorted({r['obs'][:11] for r in v}); E = np.array([epoch(u) for u in U]); out = []
        for k in ('low_pitch', 'end_pitch', 'low_light', 'end_light', 'spike', 'sec', 'beats'): y = np.array([np.mean([np.log(r[k]) for r in v if r['obs'][:11] == u]) for u in U]); y2 = y - np.array([y[E == e].mean() for e in E]); out.append('%s x%.2f, evened out x%.2f' % (k, np.exp(y.std(ddof=1)), np.exp(np.sqrt((y2 ** 2).sum() / (len(U) - len(set(E)))))))
        print('   %s: %s' % (s, ' | '.join(out)))
def beside(r, R0):
    ""
    F, s, x, ok, on = light(r['obs']); S, f = spectra(x, ok); g = ~(np.isfinite(F) & np.isfinite(S).all(1)); same = sorted((q for q in R0 if q['obs'] == r['obs']), key=lambda q: q['a']); i = [q['a'] for q in same].index(r['a']); whole = lambda a, b: b > a and max([0] + [len(k) for k in np.split(np.flatnonzero(g[a:b]), np.flatnonzero(np.diff(np.flatnonzero(g[a:b])) > 1) + 1)]) <= 60; out = dict(row=r['row'], obs=r['obs'], a=r['a'])
    def gap(a, b): nu, sc = ridge(S, f, a, b); return dict(s=int(b - a), beats=float(nu.sum()), seen=float(np.mean(sc > np.log(3))))
    if i and same[i - 1]['cut'] not in ('end', 'both') and r['cut'] not in ('start', 'both') and whole(same[i - 1]['b'], r['a']): out['before'] = gap(same[i - 1]['b'], r['a']); out['before']['prev'] = same[i - 1]['row']; out['before']['prev_sec'] = same[i - 1]['sec']; out['before']['prev_beats'] = same[i - 1]['beats']
    if i + 1 < len(same) and r['cut'] not in ('end', 'both') and same[i + 1]['cut'] not in ('start', 'both') and whole(r['b'], same[i + 1]['a']): out['after'] = gap(r['b'], same[i + 1]['a'])
    return out
if __name__ == '__main__' and sys.argv[1] == 'wait':
    import json; from itertools import repeat
    R, T = data(); R0 = json.load(open(X + 'dips.json'))
    with ProcessPoolExecutor(4) as p: W = list(p.map(beside, R0, repeat(R0)))
    print('THE WAIT BEFORE AND AFTER EACH THROW, unbroken data only (the time between the spike that ends one dip and the start of the next)'); rows = []
    for r, w in zip(R0, W):
        d = R.get(r['row'], {}); h = d.get('height', np.nan); h = 2. if r['row'] in (38, 39) else h; day = d.get('day'); b, a = w.get('before'), w.get('after')
        if b or a: rows.append(dict(h=h, day=day, row=r['row'], sec=r['sec'], beats=r['beats'], cut=r['cut'], b=b, a=a)); print('   dip %2s %-15s %4d s %-5s | throw %s | before: %s | after: %s' % (r['row'] or '-', r['obs'], r['sec'], r['cut'], '%5.1f mJy' % h if np.isfinite(h) and h > 2 else 'under 2  ' if h == 2 else 'not known', '%4d s, %5.0f beats (seen %.0f%% of the time), spike to spike %s' % (b['s'], b['beats'], 100 * b['seen'], '%d s, %.0f beats' % (b['s'] + r['sec'], b['beats'] + r['beats']) if r['cut'] != 'end' else 'cut') if b else '-', '%4d s, %5.0f beats (seen %.0f%%)' % (a['s'], a['beats'], 100 * a['seen']) if a else '-'))
    print(); C = [('wait before the dip, seconds', lambda q: q['b'] and q['b']['s'], 0), ('wait before the dip, beats', lambda q: q['b'] and q['b']['beats'], 0), ('throw to throw, seconds', lambda q: q['b'] and q['cut'] != 'end' and q['b']['s'] + q['sec'], 0), ('throw to throw, beats', lambda q: q['b'] and q['cut'] != 'end' and q['b']['beats'] + q['beats'], 0), ('wait after the throw, seconds', lambda q: q['a'] and q['a']['s'], 1), ('wait after the throw, beats', lambda q: q['a'] and q['a']['beats'], 1)]
    for short in (True, False):
        print('   ' + ('with the short dips of day 52171, no-throw dips set at their 2 mJy limit' if short else 'without day 52171'))
        for name, f, _ in C:
            q = [(f(z), z['h'], z['day']) for z in rows if f(z) and np.isfinite(z['h']) and (short or z['day'] != 52171)]; D = sorted({z[2] for z in q}); u, v = (np.array([np.mean([np.log(z[c]) for z in q if z[2] == d]) for d in D]) for c in (0, 1)); print('      %-30s %2d dips on %2d days | dip by dip rank %+.2f | one vote a day %+.2f, shuffled as strong %.3f | slope %+.2f' % (name, len(q), len(D), rank([z[0] for z in q], [z[1] for z in q]), rank(u, v), shuffled(u, v), np.polyfit(u, v, 1)[0]))
    print('\n   does a dip run longer after a longer wait? every unbroken pair, table or not'); q = [(z['b']['s'], z['sec'], z['row'], z['b']['prev_sec']) for z in rows if z['b'] and not z['cut']]; u, v, _, pv = map(np.array, zip(*q)); print('      %d dips: wait before against own length %+.2f | length of the dip before against own length %+.2f | wait after against own length %+.2f (%d dips)' % (len(q), rank(u, v), rank(pv, v), rank(*zip(*[(z['a']['s'], z['sec']) for z in rows if z['a'] and not z['cut']])), sum(bool(z['a']) and not z['cut'] for z in rows)))
if __name__ == '__main__' and sys.argv[1] == 'track_shape':
    import json; A = [r for r in json.load(open(X + 'dips.json')) if not r['cut']]; L = [r for r in A if r['sec'] > 200]; g = lambda r: r['obs'][:11]
    m = lambda v, f: np.array([np.mean([np.log(f(r)) for r in v if g(r) == d]) for d in sorted({g(r) for r in v})]); at = lambda k, q: (lambda r: float(np.mean(np.array(r[k])[-q - 10:-q + 10 or None])))
    for s, v in (('all %d whole dips' % len(A), A), ('the %d over 200 s' % len(L), L)):
        print('%s, spread over %d pointing groups at a fixed time before the spike: ' % (s, len({g(r) for r in v})) + ' | '.join('%d s: pitch x%.2f (middle %.1f), light x%.2f' % (q, np.exp(m(v, at('_nu', q)).std(ddof=1)), np.exp(np.median(m(v, at('_nu', q)))), np.exp(m(v, at('_L', q)).std(ddof=1))) for q in (15, 30, 50)))
        lo = m(v, lambda r: r['low_pitch']); print('   does a dip that sinks lower also end lower, start lower? lowest pitch against the end pitch: rank %+.2f, shuffled as strong %.4f, slope %+.2f | against the first 30 s: rank %+.2f, shuffled as strong %.4f | lowest pitch against length %+.2f, shuffled as strong %.3f' % (rank(lo, m(v, lambda r: r['end_pitch'])), shuffled(lo, m(v, lambda r: r['end_pitch'])), np.polyfit(lo, m(v, lambda r: r['end_pitch']), 1)[0], rank(lo, m(v, lambda r: r['early_pitch'])), shuffled(lo, m(v, lambda r: r['early_pitch'])), rank(lo, m(v, lambda r: r['sec'])), shuffled(lo, m(v, lambda r: r['sec']))))
if __name__ == '__main__' and sys.argv[1] == 'both':
    R, T = data(); full = SETS[0][1]; print('LIGHT GONE AND LOWEST PITCH TOGETHER against the throw height, one vote a day (rank link of each with the other held fixed, shuffled as strong in brackets; then how far a line through the other days misses)')
    for name, pick in SETS + [('every full dip but dip 17', lambda r: full(r) and r['row'] != 17)]:
        for c in ('before', 'shoulder', 'outside'):
            ok = lambda r: pick(r) and np.isfinite(r['gone_s_' + c]) and r['gone_s_' + c] > 0; D, a, y, n = days(R, 'gone_s_' + c, 'height', ok); _, b, _, _ = days(R, 'low_pitch', 'height', ok); e = []
            for i in range(len(y)): k = np.arange(len(y)) != i; M = np.c_[np.ones(k.sum()), a[k], b[k]]; w = np.linalg.lstsq(M, y[k], rcond=None)[0]; e.append(y[i] - w @ [1, a[i], b[i]])
            x = lambda v: np.exp(np.sqrt(np.mean(np.square(v)))); w = np.linalg.lstsq(np.c_[np.ones(len(y)), a, b], y, rcond=None)[0]; print('   %-45s level %-8s %2d days | light gone %+.2f (%.3f) | lowest pitch %+.2f (%.3f) | misses: nothing x%.2f, light gone x%.2f, pitch x%.2f, both x%.2f | powers in the joint line: light gone %+.2f, pitch %+.2f' % (name, c, len(y), *partial(a, y, b), *partial(b, y, a), x([y[i] - np.delete(y, i).mean() for i in range(len(y))]), x(miss(a, y)), x(miss(b, y)), x(e), w[1], w[2]))
if __name__ == '__main__' and sys.argv[1] == 'tables':
    import json; R, T = data(); R0 = json.load(open(X + 'dips.json')); L = dict(COLS); f = lambda v, s='%.0f': '-' if v is None or not np.isfinite(v) else s % v
    print('| Column | every full dip, 14 days | without the 140 s dip, 13 | their clean ones (index 1, 2), 9 | clean, without the 140 s dip, 8 |\n|---|---|---|---|---|')
    for k in ('low_pitch', 'low_pitch60', 'pitch_at_dark', 'mean_pitch', 'light_low', 'low_light', 'bottom_s', 'printed', 'beats', 'light_beats', 'climb_beats', 'gone_s_before', 'gone_s_shoulder', 'gone_s_outside', 'gone_b_before', 'gone_b_shoulder', 'gone_b_outside', 'early_pitch', 'early_fall', 'early_amp', 'early_broad', 'end_pitch', 'spike'): print('| %s | %s |' % (L[k], ' | '.join('%+.2f (%.3f)' % (rank(a, b), shuffled(a, b)) for D, a, b, n in (days(R, k, 'height', p) for _, p in SETS))))
    print('\n| Dip | MJD | Class | Index | Seconds | Beats | Lowest pitch | It comes at | Before the spike | End pitch | Light gone, s: before / shoulder / outside | Throw, mJy |\n|---|---|---|---|---|---|---|---|---|---|---|---|')
    for r in R0:
        d = R.get(r['row'], {}); c = {'': '', 'start': ' start cut', 'end': ' end cut', 'both': ' both cut'}[r['cut']]; print('| %s | %s | %s | %s | %s%s | %.0f | %.2f | %d s | %s | %s | %s / %s / %s | %s |' % (r['row'] or 'not listed', d.get('day', r['obs']), d.get('cls', '-'), d.get('index') or '-', '%d' % r['sec'], c, r['beats'], r['low_pitch'], r['low_at'], '%d s' % r['climb_s'] if r['cut'] not in ('end', 'both') else '-', '%.1f' % r['end_pitch'] if r['cut'] not in ('end', 'both') else '-', f(r['gone_s_before']), f(r['gone_s_shoulder']), f(r['gone_s_outside']), 'none seen, under 2' if r['row'] in (38, 39) else f(d.get('height', np.nan), '%.1f')))
