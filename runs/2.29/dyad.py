# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

None
import hashlib, json, os, sys
import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H); import links_dark as LD, per_unit
from scipy.linalg import expm
CH, NS, SH = LD.CH, LD.NS, LD.SH; NAMED = {'fez': (139, 155), 'marrakesh': (130, 131)}; AG = np.r_[np.linspace(-.02, .1, 61), np.linspace(.105, .5, 80)]; WG = np.linspace(-np.pi / 2, np.pi / 2, 361)[:-1]
def pairs(q): S = q['S']; return [(i, S.index(w), f) for i, g in enumerate(q['f']) for w, f in g if i < S.index(w)]
def cosD(q, i, skip=None): return np.prod([np.cos(np.pi * f * 1e-3 * q['us'] * NS) for w, f in q['f'][i] if w != skip] or [np.ones(len(NS))], 0)
def single(z, L):
    None
    m = np.abs(z[:, :1]) * L[None]; u = np.exp(-AG[:, None] * NS)[:, None] * np.exp(1j * WG[:, None] * NS)[None]; p = np.angle(z[:, 0]); t = z * np.exp(-1j * p)[:, None]
    c = (np.abs(m) ** 2) @ np.exp(-2 * AG[:, None] * NS).T; x = np.einsum('kn,awn->kaw', (t * m)[:, 1:], np.conj(u[..., 1:]), optimize=True).real; j = (c[:, :, None] - 2 * x).reshape(len(z), -1).argmin(1); a, w = AG[j // len(WG)], WG[j % len(WG)]; return np.abs(z[:, :1]) * np.exp(-a[:, None] * NS), p[:, None] + w[:, None] * NS
def score(za, zb, XX, YY, f, La, Lb, us, n=2 * SH):
    None
    c = np.cos(np.pi * f * 1e-3 * us * NS); ra, pa = single(za, c * La); rb, pb = single(zb, c * Lb); G = (1 - c ** 2) * ra * rb * La * Lb; F = np.stack([G * np.cos(pa) * np.cos(pb), G * np.sin(pa) * np.sin(pb)], 1)[:, :, 1:]; Y = np.stack([XX, YY], 1)[:, :, 1:]
    V = np.stack([(1 - za.real ** 2) * (1 - zb.real ** 2), (1 - za.imag ** 2) * (1 - zb.imag ** 2)], 1)[:, :, 1:] / n + 1e-7; s = (F * F / V).sum((1, 2)); return (F * Y / V).sum((1, 2)) / np.maximum(s, 1e-9), np.maximum(s, 1e-9) ** -.5, G
def word(k, e): return np.where(k - 3 * e > .5, 'HOLDS IT', np.where((k + 3 * e < .5), 'GONE', "CAN'T TELL"))
I2, PX, PY, PZ, LW = np.eye(2), np.array([[0, 1], [1, 0]]), np.array([[0, -1j], [1j, 0]]), np.diag([1., -1]), np.array([[0, 1.], [0, 0]]); OB = [np.kron(PX, I2), np.kron(PY, I2), np.kron(I2, PX), np.kron(I2, PY), np.kron(PX, PX), np.kron(PY, PY)]
def exact(f, T1, T2, det, us, echo, La, Lb):
    None
    H = np.pi * f * 1e-3 / 2 * np.kron(PZ, PZ) + np.pi * 1e-3 * (det[0] * np.kron(PZ, I2) + det[1] * np.kron(I2, PZ)); J = [np.kron(LW, I2) / T1[0] ** .5, np.kron(I2, LW) / T1[1] ** .5] + [m * (max(1 / t2 - .5 / t1, 0) / 2) ** .5 for m, t1, t2 in ((np.kron(PZ, I2), T1[0], T2[0]), (np.kron(I2, PZ), T1[1], T2[1]))]; E = np.eye(4); G = -1j * (np.kron(H, E) - np.kron(E, H.T))
    for l in J: n = l.conj().T @ l; G = G + np.kron(l, l.conj()) - .5 * (np.kron(n, E) + np.kron(E, n.T))
    x = np.kron(PX, PX); F = np.kron(x, x); st = expm(G * us / 4) @ F @ expm(G * us / 2) @ F @ expm(G * us / 4) if echo else expm(G * us); s2 = st @ st; v = np.kron(*[np.array([1, -1j]) / 2 ** .5] * 2); r = np.outer(v, v.conj()).reshape(-1); o = []
    for N in range(0, 17, 2):
        if N in NS: o.append([np.trace(r.reshape(4, 4) @ m).real for m in OB])
        r = s2 @ r
    return np.array(o) * np.stack([La, La, Lb, Lb, La * Lb, La * Lb], 1)
def clocks(c):
    q = LD.chip(c); p = json.load(open(LD.R + 'props_dd_ibm_%s.json' % c)); T1 = np.array([next((y['value'] for y in p['qubits'][s] if y['name'] == 'T1'), np.nan) for s in q['S']]); q['noT'] = ~(np.isfinite(T1) & np.isfinite(q['T2'])); T1 = np.where(np.isfinite(T1), T1, np.nanmedian(T1)); T2 = np.where(np.isfinite(q['T2']), q['T2'], np.nanmedian(q['T2'])); q['t1'], q['t2'] = np.maximum(T1, 2.), np.clip(T2, 2., 2 * np.maximum(T1, 2.)); return q
def noiseless(o, f, La, Lb, us): return score((o[:, 0] + 1j * o[:, 1])[None], (o[:, 2] + 1j * o[:, 3])[None], (o[:, 4] - o[:, 0] * o[:, 2])[None], (o[:, 5] - o[:, 1] * o[:, 3])[None], f, La, Lb, us)
def plain(q, a, b, f, echo): La, Lb = cosD(q, a, q['S'][b]), cosD(q, b, q['S'][a]); k, e, G = noiseless(.96 * exact(f, q['t1'][[a, b]], q['t2'][[a, b]], (0., 0.), q['us'], echo, La, Lb) * np.array([1, 1, 1, 1, .96, .96]), f, La, Lb, q['us']); return k[0], e[0], G[0]
def truth(q, a, b, f, kind, m, g, echo, pk, sets=6):
    None
    La, Lb = cosD(q, a, q['S'][b]), cosD(q, b, q['S'][a]); K, Er = [], []
    for _ in range(sets):
        o = exact(f, q['t1'][[a, b]] * np.exp(.2 * g.normal(size=2)), q['t2'][[a, b]] * np.exp(.2 * g.normal(size=2)), g.normal(size=2) * (.3 if echo else 5.), q['us'], echo, La, Lb) * np.array([.96] * 4 + [.96 ** 2] * 2); r = []
        for x, y, w in ((0, 2, 4), (1, 3, 5)):
            u, v = o[:, x], o[:, y]; uv = u * v + kind * (o[:, w] - u * v); P = np.clip(np.stack([1 + u + v + uv, 1 + u - v - uv, 1 - u + v - uv, 1 - u - v + uv], -1) / 4, 1e-9, 1); n = g.multinomial(2 * SH, P / P.sum(-1, keepdims=True), size=(m // sets, len(NS))) / (2. * SH); U, W = n[..., 0] + n[..., 1] - n[..., 2] - n[..., 3], n[..., 0] - n[..., 1] + n[..., 2] - n[..., 3]; r.append((U, W, n[..., 0] - n[..., 1] - n[..., 2] + n[..., 3] - U * W))
        (xa, xb, XX), (ya, yb, YY) = r; k, e, _ = score(xa + 1j * ya, xb + 1j * yb, XX, YY, f, La, Lb, q['us']); K.append(k / pk); Er.append(e / pk)
    return np.concatenate(K), np.concatenate(Er)
def steps(c, S):
    p = json.load(open(LD.R + 'props_dd_ibm_%s.json' % c)); A = np.full((156, 156), 99); [A.__setitem__((x['qubits'][0], x['qubits'][1]), 1) or A.__setitem__((x['qubits'][1], x['qubits'][0]), 1) for x in p['gates'] if len(x['qubits']) == 2]; np.fill_diagonal(A, 0)
    for k in range(156): A = np.minimum(A, A[:, k:k + 1] + A[k:k + 1])
    return A[np.ix_(S, S)]
def data(c, d, lag=0):
    None
    j = json.load(open(LD.R + 'job_dd_ibm_%s.json' % c)); z = np.load(LD.R + 'raw_dd_ibm_%s.npz' % c); S = np.array(j['info']['S']); m = {(e['dd'], e['mode'], e['N'], e['setting'], e['copy']): i for i, e in enumerate(j['meta'])}; A, B = np.zeros((2, len(NS), 2, len(S))), np.zeros((2, len(NS), 2, len(S), len(S)))
    for cp in (0, 1):
        for i, N in enumerate(NS):
            for s, ax in enumerate(('XX', 'YY')): h = 1. - 2 * np.unpackbits(z['fin_%d' % m[d, 'D', N, ax, cp]], axis=1)[:, ::-1][:, S]; A[cp, i, s] = h.mean(0); v = h - h.mean(0); w = (v[:-1].T @ v[1:] if lag else v.T @ v) / (len(h) - lag); B[cp, i, s] = (w + w.T) / 2
    return A, B
if __name__ == '__main__':
    mode = sys.argv[1]; g = np.random.default_rng(78)
    if mode in ('list', 'plants'):
        for c in CH:
            q = clocks(c); PR = pairs(q); S = q['S']; pl = {(a, b, d): plain(q, a, b, f, d) for a, b, f in PR for d in (0, 1)}; er = {d: np.array([pl[a, b, d][1] / pl[a, b, d][0] for a, b, f in PR]) for d in (0, 1)}
            print('\n%s: %d wired half-way pairs with a printed link. Can be named, error on K under 1/6 by the printed clocks: %d echo on, %d echo off; under 1/3: %d, %d. The rest can\'t be told either way' % (c, len(PR), (er[1] < 1 / 6).sum(), (er[0] < 1 / 6).sum(), (er[1] < 1 / 3).sum(), (er[0] < 1 / 3).sum()))
            if mode == 'list':
                for i in np.argsort(er[1]):
                    a, b, f = PR[i]; t0 = 500 / abs(f); k, e, G = pl[a, b, 1]; print('   q%d-q%d%s link %.2f kHz | alone at zero %.1f us = %.1f waits, whole again %.1f waits | foretold gain at 2, 4, 8, 16 waits: %s | PLAIN %.2f echo on, %.2f off | error on K %.2f, %.2f%s' % (S[a], S[b], ' NAMED' if NAMED.get(c) == (S[a], S[b]) else '', f, t0, t0 / q['us'], 2 * t0 / q['us'], ' '.join('%.3f' % x for x in G[1:]), k, pl[a, b, 0][0], er[1][i], er[0][i], ' | a T1 or T2 isn\'t printed' if q['noT'][[a, b]].any() else ''))
                continue
            for d in (1, 0):
                M = 60; nm = np.flatnonzero(er[d] < 1 / 6); K = {v: [truth(q, a, b, f, v, M, g, d, pl[a, b, d][0]) for a, b, f in PR] for v in (1., 0., .5)}
                for v, t in ((1., 'the pair holds it'), (0., 'gone, nothing together'), (.5, 'half of it')):
                    w = np.concatenate([word(*K[v][i]) for i in nm]); r = np.concatenate([(K[v][i][0] - v) / K[v][i][1] for i in nm]); print('   echo %-3s %-24s %s in 100 | middle K %.2f | scatter over error %.2f' % (('off', 'on')[d], t, ', '.join('%s %.1f' % (x, 100 * (w == x).mean()) for x in ('HOLDS IT', "CAN'T TELL", 'GONE')), np.median(np.concatenate([K[v][i][0] for i in nm])), np.diff(np.percentile(r, [16, 84]))[0] / 2))
                z = np.array([(1 - k) / e for k, e in K[1.]]); o = np.array([(1 - k) / e for k, e in K[0.]]); first = lambda sel: 100 * np.mean([(o[i] > np.delete(z, i, 0).max(0)).mean() for i in sel]); print('   echo %-3s ONE ODD PAIR (nothing together) among plain ones comes out first by name: %.0f in 100 if nameable, %.0f if not' % (('off', 'on')[d], first(nm), first([i for i in range(len(PR)) if i not in nm])))
        sys.exit()
    pt = open(H + '/DYAD_PLAN_clock.md', 'rb').read() if os.path.exists(H + '/DYAD_PLAN_clock.md') else b''; me = hashlib.sha256(open(os.path.abspath(__file__), 'rb').read()).hexdigest()[:16]; trial = mode == 'rehearse'
    if not trial and (mode != 'open' or len(sys.argv) < 3 or len(sys.argv[2]) < 16 or not hashlib.sha256(pt).hexdigest().startswith(sys.argv[2]) or me.encode() not in pt): sys.exit('SHUT: the plan on disk must have this hash and name this script\'s hash')
    print('MADE-UP SHOTS, every neighbor on its own, no pair holds anything. Not the read' if trial else 'THE READ, dark circuits, echo run of 22 Oct')
    def fake(c, d, lag=0):
        q = clocks(c); L = q['L'] * .96 * np.exp(-np.outer(1 / q['t2'], NS * q['us'])); A, B = np.zeros((2, 5, 2, len(L))), np.zeros((2, 5, 2, len(L), len(L)))
        for cp in (0, 1):
            for i in range(5):
                for s in (0, 1): h = np.where(g.random((SH, len(L))) < (1 + L[:, i] * (.1, .995)[s]) / 2, 1., -1.); A[cp, i, s] = h.mean(0); v = h - h.mean(0); w = (v[:-1].T @ v[1:] if lag else v.T @ v) / (SH - lag); B[cp, i, s] = (w + w.T) / 2
        return A, B
    get = fake if trial else data; X = {(c, d): get(c, ('off', 'on')[d]) for c in CH for d in (1, 0)}
    for d in (1, 0):
        print('\n######## ECHO %s%s' % (('OFF', 'ON')[d], ', the leading read' if d else ', beside it'))
        for c in CH:
            q = clocks(c); S = np.array(q['S']); PR = pairs(q); A, B = X[c, d]; z = (A.mean(0)[:, 0] + 1j * A.mean(0)[:, 1]).T; C = B.mean(0); far = steps(c, S); rows = []
            for a, b, f in PR:
                La, Lb = cosD(q, a, S[b]), cosD(q, b, S[a]); pk = plain(q, a, b, f, d)[0]; k, e, G = score(z[[a]], z[[b]], C[:, 0, a, b][None], C[:, 1, a, b][None], f, La, Lb, q['us']); o = np.flatnonzero(far[a] >= 4); z0 = score(np.repeat(z[[a]], len(o), 0), z[o], C[:, 0, a, o].T, C[:, 1, a, o].T, f, La, Lb, q['us']); r = z0[0] / z0[1]; sc = max(1., np.diff(np.percentile(r, [16, 84]))[0] / 2); rows.append((k[0] / pk, e[0] / pk * sc, G[0], pk, sc, (r >= k[0] / e[0]).sum(), len(o)))
            K, E = np.array([r[0] for r in rows]), np.array([r[1] for r in rows]); w = word(K, E); can = E < 1 / 6; print('\n%s: %d pairs, %d can be named. All: %s | of the nameable: %s' % (c.upper(), len(PR), can.sum(), *[', '.join('%s %d' % (x, (w[t] == x).sum()) for x in ('HOLDS IT', "CAN'T TELL", 'GONE')) for t in (can | True, can)]))
            per_unit.beside(K, 1 / np.maximum(E, 1e-6), '   K, pair by pair', ids=['q%d-q%d' % (S[a], S[b]) for a, b, _ in PR])
            if c in NAMED:
                i = [(S[a], S[b]) for a, b, _ in PR].index(NAMED[c]); a, b, f = PR[i]; print('   NAMED q%d-q%d: %s, K %.2f +- %.2f' % (S[a], S[b], w[i], K[i], E[i]))
                for n, N in enumerate(NS): print('      %2d waits: length alone %.3f and %.3f, link alone would leave %.2f | together beyond the two alone: X %+.3f, Y %+.3f, both %+.3f, foretold %.3f' % (N, abs(z[a, n]), abs(z[b, n]), abs(np.cos(np.pi * f * 1e-3 * q['us'] * N)), C[n, 0, a, b], C[n, 1, a, b], C[n, :, a, b].sum(), rows[i][2][n] * rows[i][3]))
            print('   EVERY PAIR, lowest K for its error first. The true scatter of a held pair runs up to 1.45 times this error, so the order is a sort, not a significance. gain seen (X and Y added) / foretold at 2, 4, 8, 16 waits')
            for i in np.argsort((K - 1) / E): a, b, f = PR[i]; print('   q%d-q%d %.2f kHz: K %+.2f +- %.2f %s (K before PLAIN %+.2f, PLAIN %.2f) | %s | no wait %+.3f | as high with no wire: %d of %d%s' % (S[a], S[b], f, K[i], E[i], w[i], K[i] * rows[i][3], rows[i][3], '  '.join('%+.3f/%.3f' % (C[n, :, a, b].sum(), rows[i][2][n] * rows[i][3]) for n in range(1, 5)), C[0, :, a, b].sum(), rows[i][5], rows[i][6], ' | T1 or T2 not printed' if q['noT'][[a, b]].any() else ''))
            V = (1 - A ** 2); T = sum(B[0, n, s] * B[1, n, s] / (V[0, n, s][:, None] * V[0, n, s][None] * V[1, n, s][:, None] * V[1, n, s][None]) ** .5 * SH for n in range(1, 5) for s in (0, 1)) / 8 ** .5; iu = np.triu_indices(len(S), 1); fr = far[iu]; Ln = get(c, ('off', 'on')[d], 1)[1].mean(0)
            print('   WITH NO WIRE: both copies agree, in units of chance, by wires apart (top 1 in 100 / over 6): ' + ', '.join('%s %.1f / %d of %d' % (nm, np.percentile(T[iu][t], 99), (T[iu][t] > 6).sum(), t.sum()) for nm, t in (('1', fr == 1), ('2', fr == 2), ('3', fr == 3), ('4 and more', fr >= 4))))
            t = np.flatnonzero(fr >= 3); t = t[np.argsort(-T[iu][t])][:8]; print('      strongest at 3 wires or more: ' + '; '.join('q%d-q%d (%d apart) %.1f, at 8 waits %+.3f, next shot %+.3f' % (S[iu[0][v]], S[iu[1][v]], fr[v], T[iu][v], *[max(M[3, :, iu[0][v], iu[1][v]], key=abs) for M in (C, Ln)]) for v in t))
