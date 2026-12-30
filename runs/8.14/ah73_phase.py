# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

None
import os, sys
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS', 'MKL_NUM_THREADS'): os.environ[_k] = '2'
import json, time
import numpy as np
from scipy.linalg import cholesky, solve_triangular
H = os.path.dirname(os.path.abspath(__file__)); RAW = H + '/raw/ah73/'; ARG = sys.argv[1:] or ['none']; q3 = lambda v: '%+.2f [%+.2f, %+.2f]' % tuple(np.percentile(v, [50, 2.5, 97.5]))
SLOPE = (.8, 1.2, 1.6, 2., 2.6); BENDS = (.7, 2., 6., 18., 54.); POW = .06 * 2. ** np.arange(8); TURN = np.arange(4, 60.01, .2)
def load(jet):
    d = json.load(open(RAW + 'fermi_%s_weekly.json' % jet)); m = lambda s: 51910.00074287 + s / 86400; E = {a[0]: (float(a[1]), float(a[2])) for a in d['flux_error']}; G = {}
    for s, f in d['flux']: lo, hi = E[s]; G[s] = (float(f), abs(hi - lo) / 2, 0)
    for s, u in d['flux_upper_limits']: G.setdefault(s, (float(u) / 2, float(u) / 2, 1))
    k = sorted(G); t = np.array([m(s) for s in k]); g = np.array([G[s] for s in k]); B = np.array([[float(v) for v in l.split()[:8]] for l in open(RAW + 'bat%sw.txt' % jet) if l.strip() and not l.startswith('#')]); X = []
    for v in t: q = B[(np.abs(B[:, 0] + .5 - v) <= 3.5) & (B[:, 2] > 0)]; w = 1 / q[:, 2] ** 2; X.append(((w * q[:, 1]).sum() / w.sum(), w.sum() ** -.5, len(q)) if len(q) else (np.nan, np.nan, 0))
    X = np.array(X); return t, g, X, dict(weeks=len(t), limits=int(g[:, 2].sum()), xdays=len(B), flagged=int((B[:, 7] != 0).sum()), zero_error=int((B[:, 2] <= 0).sum()), noX=int((X[:, 2] == 0).sum()), xneg=int((X[:, 0] < 0).sum()))
def squash(f, e): m = np.median(f); m = m if m > 0 else np.sqrt(np.mean(f ** 2)); return np.arcsinh(f / m), e / m / np.sqrt(1 + (f / m) ** 2)
class Reader:
    def __init__(s, t, e, sd, span=None): s.t, s.e, s.sd, s.T = t, e, sd, span or (t.max() - t.min()); s.x = (t - t.min()) / s.T; s.th = [(a, b, c) for a in SLOPE for b in BENDS for c in POW]
    def shape(s, a, b): f = np.arange(1, 8192) / 8.; p = 1 / (1 + (f / b) ** a) if b else f * 0; p[f > getattr(s, 'top', len(s.t))] = 0; k = p > 0; p, f = p[k] / p.sum(), f[k]; u, i = np.unique(np.round(np.abs(s.x[:, None] - s.x), 9), return_inverse=True); return np.concatenate([np.cos(2 * np.pi * u[j:j + 400, None] * f) @ p for j in range(0, len(u), 400)])[i].reshape(len(s.x), -1)
    def each(s):
        n = len(s.t); W = 2 * np.pi * s.x[:, None] * TURN; X = np.empty((n, 2 * len(TURN))); X[:, ::2], X[:, 1::2] = np.cos(W), np.sin(W); s.X = X
        for a in SLOPE:
            for b in BENDS:
                R = s.shape(a, b)
                for c in POW: L = cholesky(c * s.sd ** 2 * R + np.diag(s.e ** 2 + 1e-6 * s.sd ** 2) + 100 * s.sd ** 2, lower=True, check_finite=False); yield (a, b, c), L
    def gain(s, Y):
        best0 = np.full(Y.shape[1], -np.inf); best1 = np.full((len(TURN), Y.shape[1]), -np.inf); fit0 = []; wave = np.zeros((len(TURN), 2))
        for th, L in s.each():
            B = solve_triangular(L, np.c_[s.X, Y], lower=True, check_finite=False); X, V = B[:, :s.X.shape[1]], B[:, s.X.shape[1]:]; l0 = -.5 * (V ** 2).sum(0) - np.log(np.diag(L)).sum(); fit0.append(l0[0]); best0 = np.maximum(best0, l0); C, S = X[:, ::2], X[:, 1::2]; cc, ss, cs = (C * C).sum(0), (S * S).sum(0), (C * S).sum(0); d = cc * ss - cs ** 2; cy, sy = C.T @ V, S.T @ V
            A, D = (ss[:, None] * cy - cs[:, None] * sy) / d[:, None], (cc[:, None] * sy - cs[:, None] * cy) / d[:, None]; l1 = l0 + .5 * (A * cy + D * sy); w = l1[:, 0] > best1[:, 0]; wave[w] = np.c_[A[w, 0], D[w, 0]]; best1 = np.maximum(best1, l1)
        return best1 - best0, np.array(fit0), wave
    def flicker(s, fit0, n, g):
        p = np.exp(fit0 - fit0.max()); k = np.bincount(g.choice(len(p), n, p=p / p.sum()), minlength=len(p)); out = []; done = {}
        for i in np.flatnonzero(k):
            a, b, c = s.th[i]
            if (a, b) not in done: done[a, b] = cholesky(s.shape(a, b) + 1e-6 * np.eye(len(s.t)), lower=True)
            out.append(np.sqrt(c) * s.sd * done[a, b] @ g.normal(size=(len(s.t), k[i])))
        return np.concatenate(out, 1)[:, g.permutation(n)]
def turns(w): return np.arctan2(w[..., 1], w[..., 0]) / 2 / np.pi
def drift(x): u = 2 * np.pi * x[:, None] * np.arange(.5, 4, .5); return np.c_[np.ones(len(x)), np.cos(u), np.sin(u)]
def match(x, a, ea, b, eb, top=0, slow=False):
    out = []; wa, wb = 1 / (ea ** 2 + a.var(0).mean()), 1 / (eb ** 2 + b.var(0).mean())
    if slow:
        D = drift(x)
        a = a - D @ np.linalg.lstsq(D * np.sqrt(wa)[:, None], a * np.sqrt(wa)[:, None], rcond=None)[0]; b = b - D @ np.linalg.lstsq(D * np.sqrt(wb)[:, None], b * np.sqrt(wb)[:, None], rcond=None)[0]
    for k in range(-top, top + 1):
        i, j = (slice(0, len(x) - k), slice(k, None)) if k >= 0 else (slice(-k, None), slice(0, len(x) + k)); w = (wa[i] * wb[j])[:, None] ** .5; p, q = a[i] - (w * a[i]).sum(0) / w.sum(), b[j] - (w * b[j]).sum(0) / w.sum(); out.append((w * p * q).sum(0) / np.sqrt((w * p * p).sum(0) * (w * q * q).sum(0)))
    return np.array(out)
if __name__ == '__main__' and ARG[0] == 'known':
    t0 = time.time(); g = np.random.default_rng(73); t = np.arange(950) * 7.; eg, ex_ = np.full(950, .18), np.full(950, .35); A, B = Reader(t, eg, .5), Reader(t, ex_, .6); pick = np.zeros(200); pick[A.th.index((1.6, 6., POW[3]))] = 0; pick[:] = -1e9; pick[A.th.index((1.6, 6., POW[3]))] = 0; m = 6; F, Q = A.flicker(pick, 2 * m, g), B.flicker(pick, 2 * m, g); w = 2 * np.pi * 20. * A.x
    Y = F + g.normal(size=F.shape) * eg[:, None]; Y[:, :m] += .45 * np.cos(w)[:, None]; G, _, _ = A.gain(Y); top = TURN[G.argmax(0)]; print('planted 20 turns, strength .45: best at %s, gain %s\nno beat planted: best at %s, gain %s' % (top[:m].round(1), G.max(0)[:m].round(1), top[m:].round(1), G.max(0)[m:].round(1)))
    for ph in (0., .5):
        U = .45 * np.cos(w) + F[:, 0] + g.normal(size=950) * eg, .55 * np.cos(w + 2 * np.pi * ph) + Q[:, 0] + g.normal(size=950) * ex_; a, b = (R.gain(u[:, None])[2][np.argmin(abs(TURN - 20))] for R, u in zip((A, B), U)); print('planted %.1f of a turn apart: read %.2f' % (ph, (turns(a) - turns(b)) % 1))
    for sg in (1, -1): X = sg * .6 / .5 * F + g.normal(size=F.shape) * ex_[:, None]; print('shared flicker, sign %+d: match %s, slow drift out %s' % (sg, match(A.x, F + g.normal(size=F.shape) * eg[:, None], eg, X, ex_)[0].round(2)[:6], match(A.x, F, eg, X, ex_, slow=True)[0].round(2)[:6]))
    print('run time %.0f s' % (time.time() - t0), file=sys.stderr)
def fitwave(R, th, Y, c):
    L = cholesky(th[2] * R.sd ** 2 * R.shape(*th[:2]) + np.diag(R.e ** 2 + 1e-6 * R.sd ** 2) + 100 * R.sd ** 2, lower=True); w = 2 * np.pi * c * R.x; B = solve_triangular(L, np.c_[np.cos(w), np.sin(w), Y], lower=True); return np.linalg.lstsq(B[:, :2], B[:, 2:], rcond=None)[0].T
