# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

None
import os, sys, json, hashlib; H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H); import numpy as np, per_unit
Z = H + '/../../arxiv_one_readout/zz_revival/'; SG = np.arange(.1, 2.5001, .01); G = lambda a: np.unpackbits(a, axis=1)[:, ::-1]
class J:
    def __init__(s, c):
        s.r = json.load(open(Z + 'job_zz_ibm_%s.json' % c)); s.z = np.load(Z + 'raw_zz_ibm_%s.npz' % c); s.T = s.r['info']['triples']; s.m = len(s.T); s.t = np.array(sorted({e['tau_us'] for e in s.r['meta']})); p = json.load(open(Z + 'props_zz_ibm_%s.json' % c)); zz = {g['name'][3:]: abs(g['value']) * 1e3 for g in p['general'] if g['name'].startswith('zz_')}
        s.f = np.array([[zz.get('%d%d' % (min(a, b), max(a, b)), zz.get('%d%d' % (max(a, b), min(a, b)), np.nan)) for b in (b1, b2)] for b1, a, b2 in s.T]); s.ix = {(e['arm'], e['tau_us'], e['setting'], e['copy']): i for i, e in enumerate(s.r['meta'])}
    def bit(s, reg, arm, tau, st, cp): return G(s.z['%s_%d' % (reg, s.ix[arm, tau, st, cp])])[:, :s.m].astype(float)
    def arrow(s, arm): return np.array([[s.sgn(arm, t, 'X', cp) + 1j * s.sgn(arm, t, 'Y', cp) for t in s.t] for cp in (0, 1)])
    def sgn(s, arm, t, st, cp): return 1 - 2 * s.bit('a', arm, t, st, cp).mean(0)
def size(x, f, t):
    None
    if not np.isfinite(f) or f <= 0: return np.nan
    return SG[((x[None] - abs(np.cos(np.pi * SG[:, None] * f * t[None]))) ** 2).sum(1).argmin()]
def home(cz, c1, c2, c12, f, t):
    None
    n = lambda v: v.mean(0); sh = 1 / 2000 ** .5; ok = n(cz) > 5 * sh; x1, x2, x12 = [np.where(ok, n(v) / np.maximum(n(cz), 1e-3), np.nan) for v in (c1, c2, c12)]
    if ok.sum() < 8: return 'NOBODY TO READ', {}
    s = [size(x[ok], g, t[ok]) for x, g in ((x1, f[0]), (x2, f[1]))]
    if not np.all(np.isfinite(s)) or min(s) <= SG[1] or max(s) >= SG[-2]: return 'NO LINK SIZE', dict(s=s)
    F = np.array(s) * f; c = abs(np.cos(np.pi * F[:, None] * t)); late = ok & (t > .5 / F.min()); L = c.prod(0)
    if not late.any() or L[late].max() < .7: return 'LINKS NEVER LINE UP', dict(s=s, F=F, best=L[late].max() if late.any() else np.nan)
    i = np.flatnonzero(late)[L[late].argmax()]; w = np.flatnonzero(ok & (t < t[i])); k = w[L[w].argmin()]; e = lambda j: sh * (1 + x12[j] ** 2) ** .5 / n(cz)[j]; mul = x1[i] * x2[i]; em = np.hypot(e(i), sh / n(cz)[i] * np.hypot(x1[i], x2[i])); d = x12[i] - x12[k]; ed = np.hypot(e(i), e(k))
    word = 'HOME' if d > 3 * ed and x12[i] > .5 else 'PART WAY' if d > 3 * ed else 'NOT HOME' if x12[i] + 3 * e(i) < .5 else "CAN'T TELL"
    return word, dict(s=s, F=F, T=t[i], away=t[k], xT=x12[i], xA=x12[k], eT=e(i), one=(x1[i], x2[i]), mul=mul, ex=x12[i] - mul, ee=em, exA=x12[k] - x1[k] * x2[k], eeA=np.hypot(e(k), sh / n(cz)[k] * np.hypot(x1[k], x2[k])))
def phi2(a, b, by=None):
    None
    a, b = a - a.mean(0), b - b.mean(0); return (a.T @ b) / len(a) / np.maximum(np.outer(a.std(0), b.std(0)), 1e-9)
def clock(A, B):
    None
    tot, tim, hrd = 0, 0, 0
    for s in (0, 1):
        r = []
        for cp in (0, 1):
            a, b = A[s, cp], B[s, cp]; m, n = a.mean(1), b.mean(1); sd = np.outer(a.reshape(-1, a.shape[-1]).std(0), b.reshape(-1, b.shape[-1]).std(0)) + 1e-9; full = phi2(a.reshape(-1, a.shape[-1]), b.reshape(-1, b.shape[-1])); ti = (m - m.mean(0)).T @ (n - n.mean(0)) / len(m) / sd; r.append((full, ti, full - ti))
        tot, tim, hrd = tot + r[0][0] * r[1][0], tim + r[0][1] * r[1][1], hrd + r[0][2] * r[1][2]
    return tot, tim, hrd
def ranks(S): return np.array([(S[i] > S[i, i]).sum() + 1 for i in range(len(S))])
def fake(g, m, t, f, T1, T2, extra=0., heard=1., shots=1000):
    None
    A = np.zeros((2, 2, len(t), shots, m)); B = A.copy(); own = g.normal(0, .004, m); o = {}
    for s in (0, 1):
        for cp in (0, 1):
            for k, tau in enumerate(t): fall = g.exponential(T1, (shots, m)); B[s, cp, k] = fall > tau; ph = 2 * np.pi * (own * tau + heard * f[:, 0] * np.minimum(fall, tau)); p = .95 * np.exp(-tau / T2) * (np.cos(ph) if s == 0 else np.sin(ph)); A[s, cp, k] = g.random((shots, m)) < (1 - p) / 2
    q = lambda v: np.clip(v, 0, 1); cz = .95 * np.exp(-t[:, None] / T2) * np.ones(m); c1, c2 = [abs(np.cos(np.pi * f[:, j] * t[:, None])) for j in (0, 1)]; noise = lambda v: np.hypot(v[None] + g.normal(0, 1 / 1000 ** .5, (2, *v.shape)), g.normal(0, 1 / 1000 ** .5, (2, *v.shape)))
    return A, B, (noise(cz), noise(cz * c1), noise(cz * c2), noise(cz * q(c1 * c2 + extra)))
if __name__ == '__main__':
    mode = sys.argv[1]
    if mode == 'rows':
        for c in ('fez', 'phoenix'): j = J(c); print('%s: %d threes, %d waits %g to %g us, arms %s, copies 2, 1,000 shots, all kept | printed links missing: %s' % (c, j.m, len(j.t), j.t[0], j.t[-1], ' '.join(sorted({e['arm'] for e in j.r['meta']})), ', '.join('q%d-q%d-q%d' % tuple(j.T[i]) for i in np.flatnonzero(~np.isfinite(j.f).all(1))) or 'none'))
    if mode == 'plants':
        g = np.random.default_rng(919)
        for c in ('fez', 'phoenix'):
            j = J(c); f = np.where(np.isfinite(j.f), j.f, np.nanmedian(j.f)) * (1. if c == 'fez' else .5)
            for ex in (0., .15, -.15): R = [home(*[v[:, :, i] for v in fake(g, j.m, j.t, f, 150., 90., ex, shots=2)[2]], f[i], j.t) for _ in range(10) for i in range(j.m)]; E, F = [[r[1][a] / r[1][b] for r in R if 'ex' in r[1]] for a, b in (('ex', 'ee'), ('exA', 'eeA'))]; print('%s, LL9, planted %+.2f on top of the two links: words %s | when home: MORE %d, LESS %d of %d | when most gone: MORE %d, LESS %d' % (c, ex, {w: sum(r[0] == w for r in R) for w in sorted({r[0] for r in R})}, sum(e > 3 for e in E), sum(e < -3 for e in E), len(E), sum(e > 3 for e in F), sum(e < -3 for e in F)))
            for h in (0., 1.):
                v = [];  w = []
                for _ in range(6): A, B, _x = fake(g, j.m, j.t, f, g.uniform(60, 300, j.m), g.uniform(50, 150, j.m), heard=h); S = clock(A, B); v.append((ranks(S[0]) == 1).sum()); w.append((ranks(S[2]) == 1).sum())
                print('%s, LL19, partner heard %d: partner is the best clock, all told %s of %d; shot by shot %s' % (c, h, v, j.m, w), flush=True)
    if mode == 'open':
        P = open(H + '/THREE_HOME_PLAN_clock.md', 'rb').read(); me = hashlib.sha256(open(os.path.abspath(__file__), 'rb').read()).hexdigest()[:16]
        assert sys.argv[2] == hashlib.sha256(P).hexdigest()[:16] and me.encode() in P, 'wrong hash, or the plan names another script'
        for c in ('fez', 'phoenix'):
            j = J(c); L = {a: abs(j.arrow(a)) for a in ('Z', 'P1', 'P2', 'P12')}; W = []; print('\n######## %s, LL9: do they come home at once?' % c.upper())
            for i, (b1, a, b2) in enumerate(j.T):
                w, d = home(L['Z'][:, :, i], L['P1'][:, :, i], L['P2'][:, :, i], L['P12'][:, :, i], j.f[i], j.t); W.append((w, d)); nm = 'q%d (with q%d, q%d)' % (a, b1, b2)
                print('  %-24s %-20s' % (nm, w) + (' links %.1f and %.1f kHz | both home at %g us: %.2f+-%.2f of full; most gone at %g us: %.2f | one link on: %.2f, %.2f; times each other %.2f, seen less that %+.2f+-%.2f%s' % (*(d['F'] * 1e3), d['T'], d['xT'], d['eT'], d['away'], d['xA'], *d['one'], d['mul'], d['ex'], d['ee'], '  MORE' if d['ex'] > 3 * d['ee'] else '  LESS' if d['ex'] < -3 * d['ee'] else '') + ' | the same when most gone %+.2f+-%.2f%s' % (d['exA'], d['eeA'], '  MORE' if d['exA'] > 3 * d['eeA'] else '  LESS' if d['exA'] < -3 * d['eeA'] else '') if 'T' in d else ' sizes %s' % np.round(d.get('s', []), 2)))
            print('  words: ' + ', '.join('%s %d' % (w, sum(x[0] == w for x in W)) for w in sorted({x[0] for x in W}))); k = [i for i, x in enumerate(W) if 'ex' in x[1]]; [per_unit.beside([W[i][1][u] for i in k], [W[i][1][v] for i in k], c + ' seen less the two links multiplied, ' + nm, ids=['q%d' % j.T[i][1] for i in k]) for u, v, nm in (('ex', 'ee', 'when home'), ('exA', 'eeA', 'when most gone'))]
            A, B = [np.array([[[j.bit(r, 'O1', t, st, cp) for t in j.t] for cp in (0, 1)] for st in 'XY']) for r in ('a', 'b1')]; S = clock(A, B); rk = [ranks(s) for s in S]; print('\n######## %s, LL19: which of %d clocks tells A best, with the wait thrown away? Place 1 = best' % (c.upper(), j.m))
            for i, (b1, a, b2) in enumerate(j.T): b = S[0][i].argmax(); print('  q%-4d partner q%-4d place all told %2d (score %+.5f), by time alone %2d, shot by shot %2d (%+.5f) | best clock q%d (%+.5f)' % (a, b1, rk[0][i], S[0][i, i], rk[1][i], rk[2][i], S[2][i, i], j.T[b][0], S[0][i, b]))
            print('  partner is the best clock: all told %d of %d, by time alone %d, shot by shot %d; luck gives 1' % ((rk[0] == 1).sum(), j.m, (rk[1] == 1).sum(), (rk[2] == 1).sum())); o = np.bincount(S[0].argmax(1), minlength=j.m); print('  clocks chosen most: ' + ', '.join('q%d by %d' % (j.T[k][0], o[k]) for k in np.argsort(-o)[:6] if o[k]))
