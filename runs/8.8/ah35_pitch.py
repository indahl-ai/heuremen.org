# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

None
import os, sys
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS', 'MKL_NUM_THREADS'): os.environ[_k] = '1'
import hashlib, json, re
from concurrent.futures import ProcessPoolExecutor
import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); X = H + '/raw/ah35/'; CPU = int(os.environ.get('AH35_CPU', 4))
for _n in ('/AH35_RULE', '/AH35_RULE_2'): assert hashlib.sha256(open(H + _n + '.md', 'rb').read()).hexdigest() in open(H + _n + '.sha256').read(), 'rule does not match its seal'
COV = {'__file__': H + '/h2/coverage.py', '__name__': 'x'}; exec(open(H + '/h2/coverage.py').read(), COV); SELF = [H + '/ah35_pitch.py', H + '/ah35_pitch_widen.json', X + 'spectra.npz']
S = np.load(X + 'spectra.npz'); OBS = [str(o) for o in S['obs']]; META = dict(zip(OBS, S['meta']))
PICK = {l.split('\t')[4] for l in open(X + 'xte/pick.tsv').read().split('\n')[1:] if l}
G = np.arange(-2.6, 1.2 + 1e-9, .04); NG = len(G); I, J = [a.ravel() for a in np.meshgrid(np.arange(NG), np.arange(NG), indexing='ij')]; k_ = (J - I >= 10) & (J - I <= 35) & (G[I] <= .6); I, J = I[k_], J[k_]
W0, WS, CAP = 1.98, .03, .2
FB = np.geomspace(1 / 256, 4, 241); LB = np.log10(FB); PART = ('half', 'quarter', 'three quarters'); SHARE = (.5, .25, .75)
lor = lambda f, v: 2 / np.pi / v / (1 + (f / v) ** 2); CUM = np.array([2 / np.pi * (np.arctan(FB / 10 ** v) - np.arctan(FB[0] / 10 ** v)) for v in G])
def seen(P, f):
    t = 0
    for m in range(-3, 4): g = np.abs(f + 8 * m); t = t + P(g) * np.sinc(g / 8) ** 2
    return t
class Grid:
    def __init__(o, L):
        n = L * 4 - 1; e = [0]
        while e[-1] < n: e.append(min(n, max(e[-1] + 1, int(np.ceil(e[-1] * 1.1)))))
        o.L, o.f, o.e, o.m = L, np.arange(1, n + 1) / L, np.array(e[:-1]), np.diff(e); o.B = np.array([o.bin(seen(lambda g: lor(g, 10 ** v), o.f)) for v in G])
    def bin(o, P): return np.add.reduceat(P, o.e) / o.m
GR = {L: Grid(L) for L in (256, 128)}
def fit(Q, M, L):
    g = GR[L]; n = 1 / (1 / (M * g.m) + CAP ** 2); a, b = g.B[I], g.B[J]; like = lambda mu: -(n * (np.log(mu) + Q / mu)).sum(-1); s = np.maximum(np.convolve(np.pad(Q, 2, 'edge'), np.ones(5) / 5, 'valid'), 1.); mu = np.broadcast_to(s, a.shape)
    for _ in range(6):
        w = n / mu ** 2; wa, wb = w * a, w * b; aa, ab, a1, aq, bb, b1, bq, w1, wq = (wa * a).sum(1), (wa * b).sum(1), wa.sum(1), (wa * Q).sum(1), (wb * b).sum(1), wb.sum(1), (wb * Q).sum(1), w.sum(1) + 1 / WS ** 2, (w * Q).sum(1) + W0 / WS ** 2
        V = np.linalg.inv(np.stack([np.stack([aa, ab, a1], -1), np.stack([ab, bb, b1], -1), np.stack([a1, b1, w1], -1)], -2)); A, D, C = np.einsum('kij,kj->ki', V, np.stack([aq, bq, wq], -1)).T; na, nd = A < 0, D < 0
        for z, xx, x1, xq, first in ((na, bb, b1, bq, False), (nd & ~na, aa, a1, aq, True)):
            y = np.maximum((xq * w1 - x1 * wq) / (xx * w1 - x1 ** 2), 0); c = np.where(y > 0, (xx * wq - x1 * xq) / (xx * w1 - x1 ** 2), wq / w1); C = np.where(z, c, C); A, D = (np.where(z, y, A), np.where(z, 0, D)) if first else (np.where(z, 0, A), np.where(z, y, D))
        mu = np.maximum(A[:, None] * a + D[:, None] * b + C[:, None], .2)
    w = n / s ** 2; c = ((w * Q).sum() + W0 / WS ** 2) / (w.sum() + 1 / WS ** 2); return like(mu) - (C - W0) ** 2 / 2 / WS ** 2, like(np.full(len(Q), c)) - (c - W0) ** 2 / 2 / WS ** 2, A, D, V
def read(F, w, g, K=12):
    T, none, A, D, V = F; p = np.exp((T - T.max()) / w); k = np.where(p > 1e-4)[0]; k = k[np.argsort(-p[k])][:600]; e = np.linalg.cholesky(V[k][:, :2, :2] + 1e-18 * np.eye(2)); z = g.normal(size=(len(k), K, 2)); z[:, 0] = 0; d = np.einsum('kij,kmj->kmi', e, z) * np.sqrt(w)
    c = np.maximum(A[k][:, None] + d[..., 0], 0)[..., None] * CUM[I[k]][:, None] + np.maximum(D[k][:, None] + d[..., 1], 0)[..., None] * CUM[J[k]][:, None]; t = c[..., -1]; ok = t > 0; W = np.broadcast_to(p[k][:, None], t.shape)[ok]; out = []
    if not ok.any(): return np.full((3, 3), np.nan)
    for q in SHARE:
        m = np.clip((c < q * t[..., None]).sum(-1), 1, len(FB) - 1)[..., None]; c0, c1 = np.take_along_axis(c, m - 1, -1)[..., 0], np.take_along_axis(c, m, -1)[..., 0]; h = (LB[m[..., 0] - 1] + (LB[1] - LB[0]) * (q * t - c0) / np.maximum(c1 - c0, 1e-30))[ok]
        i = np.argsort(h); u = np.cumsum(W[i]) - W[i] / 2; out.append(np.interp(np.array([.5, .025, .975]) * W.sum(), u, h[i]))
    return np.array(out)
good = lambda F, q: bool(2 * (F[0].max() - F[1]) >= 25 and q[0, 2] - q[0, 1] < .5)

use = [o for o in OBS if o in PICK]; r_ = np.array([(META[o][2] / META[o][3], META[o][5]) for o in use]); c_ = np.polyfit(r_[:, 1], r_[:, 0], 1, w=1 / np.maximum(r_[:, 0], 20))
frac = lambda o: float(np.clip(c_[0] * META[o][5] / (c_[1] + c_[0] * META[o][5]), .01, .99))
FAM = ('two humps', 'humps and QPO', 'twice bent')
def shape(fam, g):
    m, r = g.uniform(np.log10(.02), np.log10(1.5)), g.uniform(np.log10(3), np.log10(20)); a, b = 10 ** (m - r / 2), 10 ** (m + r / 2); v = g.uniform(.2, .45) ** 2; k = g.uniform(.35, .65)
    if fam == 'twice bent': bent = lambda f: 1 / (1 + (f / a) ** 4) ** .25 / (1 + (f / b) ** 4) ** .25; y = np.geomspace(1e-3, 60, 4000); area = np.trapezoid(bent(y), y); return lambda f: v * bent(f) / area
    two = lambda f: v * (k * lor(f, a) + (1 - k) * lor(f, b))
    if fam == 'two humps': return two
    q, h, vq, vh = b * g.uniform(.7, 1.1), b * g.uniform(4, 10), g.uniform(.04, .12) ** 2, g.uniform(.05, .15) ** 2; u = q / 2 / g.uniform(4, 14); return lambda f: two(f) + vq * u / np.pi / ((f - q) ** 2 + u * u) + vh * lor(f, h)
def truth(P):
    n, dt = 1 << 16, 1 / 32; f = np.fft.rfftfreq(n, dt); p = P(np.maximum(f, 1e-9)); p[0] = 0; c = np.fft.irfft(p, n) / dt / 2; q = np.fft.rfft(np.exp(c) - 1).real; k = (f >= 1 / 256) & (f <= 4); u = np.concatenate([[0], np.cumsum((q[k][1:] + q[k][:-1]) / 2)]); return np.array([np.interp(s * u[-1], u, np.log10(f[k])) for s in SHARE])
def plant(o, P, g):
    L, M, R = int(META[o][0]), int(META[o][1]), META[o][2]; N = M * L * 8; n = 1 << int(np.ceil(np.log2(2 * N))); f = np.fft.rfftfreq(n, .125); p = seen(P, np.maximum(f, 1e-9)); p[0] = 0
    z = np.fft.irfft((g.normal(size=len(f)) + 1j * g.normal(size=len(f))) * np.sqrt(p * n / .125 / 4), n)[:N]; s = np.exp(z - p.sum() / n / .125 / 2); u = frac(o)
    c = g.poisson(np.minimum(R * .125 * (1 - u + u * s), 1e6)).reshape(M, -1).astype(float); q = np.abs(np.fft.rfft(c, axis=1)) ** 2 * 2 / c.sum(1)[:, None]; return GR[L].bin(q[:, 1:-1].mean(0)), M, L
WIDE = (1, 1.5, 2, 3, 4); N = 1000
def chunk(a):
    fam, seed, c, n, wide = a; g = np.random.default_rng([seed, FAM.index(fam), c]); out = []
    for _ in range(n): o = use[g.integers(len(use))]; P = shape(fam, g); F = fit(*plant(o, P, g)); q = [read(F, w, g) for w in wide]; out.append((truth(P), q, [good(F, z) for z in q]))
    return out
def run(seeds, wide):
    jobs = [(f, s, c, N // 40, wide) for f in FAM for s in seeds for c in range(40)]
    with ProcessPoolExecutor(CPU) as p: R = list(p.map(chunk, jobs))
    return {(f, s): sum((r for r, j in zip(R, jobs) if j[:2] == (f, s)), []) for f in FAM for s in seeds}
def score(R, i): t, q, ok = np.array([r[0] for r in R]), np.array([r[1][i] for r in R]), np.array([r[2][i] for r in R]); return t[ok], q[ok], ok.mean()
def real(o, w): L, M = int(META[o][0]), int(META[o][1]); F = fit(GR[L].bin(S['P_' + o]), M, L); q = np.array([read(F, w[p], np.random.default_rng(1))[i] for i, p in enumerate(PART)]); return q, good(F, q), 2 * (F[0].max() - F[1]), F
NAME = lambda p: 'ah35-pitch-' + p.replace(' ', '-')
if __name__ == '__main__':
    mode = (sys.argv[1:] or ['read'])[0]
    if mode == 'practice':
        R = run((21, 22), WIDE); pick = {}; print('source share of all counts, radio-day pointings: %.2f to %.2f' % (min(map(frac, use)), max(map(frac, use))))
        for i, part in enumerate(PART):
            row = []; pick[part] = None
            for iw, w in enumerate(WIDE):
                c = [(int(((q[:, i, 1] <= t[:, i]) & (t[:, i] <= q[:, i, 2])).sum()), len(t)) for t, q, _ in (score(z, iw) for z in R.values())]; row.append('x%g %.3f' % (w, min(k / n for k, n in c)))
                if all(COV['verdict'](k, n, .95) == 'PASS' for k, n in c): pick[part] = w; break
            print('%-15s lowest practice coverage by widening: %s -> %s' % (part, ', '.join(row), pick[part] or 'NONE PASSES'))
        for (f, s), z in R.items(): t, q, r = score(z, 0); d = q[:, 0, 0] - t[:, 0]; print('  %-14s seed %d: readable %.2f | half-power pitch off by %+.3f, spread %.3f, interval width %.3f' % (f, s, r, np.median(d), 1.4826 * np.median(np.abs(d - np.median(d))), np.median(q[:, 0, 2] - q[:, 0, 1])))
        json.dump(pick, open(SELF[1], 'w'), indent=1)
    if mode == 'cover':
        W = json.load(open(SELF[1])); lab = '%s light curves, real rates and lengths, widening x%g'
        for p in PART:
            if W[p]: COV['plan'](NAME(p), SELF, [(lab % (f, W[p]), s) for f in FAM for s in (3, 4)], 'ah35_pitch_cover_out.txt')
        ws = sorted({v for v in W.values() if v}); R = run((3, 4), ws)
        for i, p in enumerate(PART):
            if not W[p]: print('%-15s no widening passed practice: not scored' % p); continue
            low = []
            for (f, s), z in R.items():
                t, q, _ = score(z, ws.index(W[p])); h = (q[:, i, 1] <= t[:, i]) & (t[:, i] <= q[:, i, 2]); COV['record'](NAME(p), SELF, .95, lab % (f, W[p]), int(h.sum()), len(h), s, 'ah35_pitch_cover_out.txt'); low.append((h.mean(), f, s))
                for a, b in ((.01, .08), (.08, .35), (.35, 2.)):
                    c = (t[:, 0] >= np.log10(a)) & (t[:, 0] < np.log10(b)); kb, nb = int(h[c].sum()), int(c.sum())
                    if nb >= 40 and COV['wilson'](kb, nb)[1] < .90: COV['record'](NAME(p), SELF, .95, '%s, true pitch %g to %g Hz' % (f, a, b), kb, nb, s, 'ah35_pitch_cover_out.txt', cell='%g to %g Hz' % (a, b)); low.append((kb / nb, '%s %g to %g Hz' % (f, a, b), s))
            print('%-15s widening x%g | lowest coverage %.3f (%s, seed %d) | %s' % (p, W[p], *min(low), COV['standing'](NAME(p), SELF)))
        for (f, s), z in R.items(): t, q, r = score(z, 0); d = q[:, 0, 0] - t[:, 0]; print('  %-14s seed %d: readable %.2f | half-power pitch off by %+.3f, spread %.3f' % (f, s, r, np.median(d), 1.4826 * np.median(np.abs(d - np.median(d)))))
    if mode in ('known', 'read'): W = {k: v or 1 for k, v in json.load(open(SELF[1])).items()}
    if mode == 'known':
        T = {'__file__': H + '/ah35_dates.py', '__name__': 'x'}; exec(open(H + '/ah35_dates.py').read(), T); wide = lambda d: 1.4826 * np.median(np.abs(d - np.median(d)))
        K = [(q[0], np.log10(float(re.search(r'[\d.]+', q[2])[0]))) for q in T['marcel']() if q[3].startswith('C') and q[0] in META]; Z = [(o, v, *real(o, W)[:2]) for o, v in K]; res = []
        for lo, hi in ((.05, 1.5), (.05, 3.)):
            r = [(o, v, q) for o, v, q, ok in Z if ok and np.log10(lo) <= v <= np.log10(hi)]; d = np.array([q[0, 0] - v for o, v, q in r]); s = wide(d); res.append(s <= .10); b = np.polyfit([v for o, v, q in r], [q[0, 0] for o, v, q in r], 1)[0]
            print('published type-C pitches %g to %g Hz: %d on file, %d readable here | half-power pitch over theirs x%.2f, scatter %.3f in the log, slope %.2f' % (lo, hi, sum(np.log10(lo) <= v <= np.log10(hi) for o, v, q, ok in Z), len(r), 10 ** np.median(d), s, b)); print('   more than 3 widths off, kept:', [(o, 'theirs %.2f Hz' % 10 ** v, 'mine x%.2f' % 10 ** (q[0, 0] - v)) for (o, v, q), z in zip(r, d) if abs(z - np.median(d)) > 3 * max(s, .02)] or 'none')
        b = T['tex']('astro-ph_0507223', 'MFvdK_radio-timing.tex'); t = re.findall(r'\\begin\{table\*?\}.*?\\end\{table\*?\}', b, re.S); ids = re.findall(r'(?:20181|40108)-\d\d-\d\d-\d\d\w?', t[0]); rows = [l.split('&') for l in t[1].split('\\\\') if l.count('&') >= 5]; i = next(k for k, l in enumerate(rows) if '339' in l[0]); num = lambda c: float(re.search(r'\d+\.?\d*', c)[0]) if re.search(r'\d', c) else None; D = []
        for o, l in zip(ids, rows[i:i + 7]):
            if o not in META: print('   %s: no spectrum' % o); continue
            q, ok, gain, F = real(o, W); k = F[0].argmax(); f = [num(c) for c in l[3:6]]; v = [z for z in f[:2] if z]; print('   %s %-12s theirs %s Hz | mine: half-power %.3f, humps %.3f and %.3f Hz%s' % (o, l[1].strip(), f, 10 ** q[0, 0], 10 ** G[I[k]], 10 ** G[J[k]], '' if ok else ' (unreadable)'))
            if ok and len(v) == 2: D.append(q[0, 0] - np.mean(np.log10(v)))
        s = wide(np.array(D)); res.append(s <= .10); print('astro-ph/0507223: %d pointings with both humps | half-power pitch over their midpoint x%.2f, scatter %.3f in the log' % (len(D), 10 ** np.median(D), s)); print('KNOWN-ANSWER GATE (type-C 0.05 to 1.5 Hz, and the seven pointings):', 'PASS' if res[0] and res[2] else 'FAIL')
    if mode == 'read':
        out = []
        for l in open(X + 'xte/pick.tsv').read().split('\n')[1:]:
            if not l: continue
            n, day, ob, ph, o, mid, ex = l.split('\t')
            if o not in META: out.append((n, day, ob, ph, o, mid, 'no spectrum') + ('',) * 10); continue
            q, ok, gain, F = real(o, W); out.append((n, day, ob, ph, o, mid, 'readable' if ok else 'unreadable') + tuple('%.4f' % v for v in q.ravel()) + ('%.1f' % gain,))
        open(X + 'pitch.tsv', 'w').write('radio_row\tradio_mjd\toutburst\tphase\tobsid\txte_mid_mjd\tstate\thalf\thalf_lo\thalf_hi\tquarter\tquarter_lo\tquarter_hi\tthreeq\tthreeq_lo\tthreeq_hi\tgain\n' + ''.join('\t'.join(map(str, r)) + '\n' for r in out)); print('pitch.tsv: %d pointings, %d readable' % (len(out), sum(r[6] == 'readable' for r in out)))
        for ph in ('rise', 'decay', 'reflare', 'no full outburst'): d, g = {r[0] for r in out if r[3] == ph}, {r[0] for r in out if r[3] == ph and r[6] == 'readable'}; print('  %-17s radio days with a pointing %2d, with a readable pitch %2d' % (ph, len(d), len(g)))
        print('intervals:', '; '.join('%s: %s' % (p, COV['standing'](NAME(p), SELF)[1]) for p in PART))
