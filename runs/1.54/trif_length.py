# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
None
import sys, json, hashlib, numpy as np
from scipy.linalg import expm
from scipy.optimize import least_squares
sys.path.insert(0, '~/repo/DISCO/holes'); import trif_lights as L
PASS = '~/work/clock/trif_length_pass.txt'; BAR = .64; W, S, EM, QS = np.array(L.W), L.S, L.EM, L.QS; N = L.C.SH; key = lambda w: int(w) if w >= 1 else float(w)
NB = {q: [e for e in EM if e in L.C.T.NB[q]] for q in L.C.CL if L.C.D[q] == 1}; ONE = {q: e[0] for q, e in NB.items() if len(e) == 1 and e[0] != 7}; REST = [q for q in NB if q not in ONE]
def drops(P, i):
    Y = {s: np.array([P[s, r][:, i] for r in (1, 2, 3)]).mean(0) for s in S}
    def G(x): a, b, c, d = x[:4]; return np.array([[-c, a, 0], [c, -a - d, b], [0, d, -b]])
    st = lambda x, k: np.array([1 - x[4 + 2 * k] - x[5 + 2 * k], x[4 + 2 * k], x[5 + 2 * k]])
    f = least_squares(lambda x: np.concatenate([(np.array([(expm(G(x) * w) @ st(x, k))[1:] for w in W]) - Y[s]).ravel() for k, s in enumerate(S)]), [.05, .08, .01, .01, .03, 0, .95, .01, .1, .88], bounds=([0] * 10, [2] * 4 + [1] * 6)); return G(f.x), {s: st(f.x, k) for k, s in enumerate(S)}, np.linalg.norm(f.fun) / len(f.fun) ** .5
def paths(D, c1, c2):
    G, st = D[:2]; M = G + np.diag([0, 1j * c1, 1j * c2]); E = [expm(M * w) for w in W]; return {s: np.array([(e @ st[s]).sum() for e in E]) for s in S}
GRID = np.radians(np.arange(-90, 91, 3.)); TAB = {}
def table(e, D):
    if e not in TAB: TAB[e] = {(i, j): paths(D, a, b) for i, a in enumerate(GRID) for j, b in enumerate(GRID) if abs(a) < 1}
    return TAB[e]
def rates(H, e, D):
    T = table(e, D); wt = {s: abs(H[s]) * abs(H['zero']) for s in S[1:]}; u = {s: np.exp(1j * np.angle(H[s] * H['zero'].conj())) for s in S[1:]}
    sc = lambda p: sum((wt[s] * (u[s] * np.exp(-1j * np.angle(p[s] * p['zero'].conj()))).real).sum() for s in u); k = max(T, key=lambda k: sc(T[k])); x = np.array([GRID[k[0]], GRID[k[1]]]); st = np.radians(1.5)
    best = sc(paths(D, *x))
    while st > np.radians(.2):
        c = [x + st * np.array(d) for d in ((1, 0), (-1, 0), (0, 1), (0, -1))]; v = [sc(paths(D, *y)) for y in c]; j = int(np.argmax(v))
        if v[j] > best: x, best = c[j], v[j]
        else: st /= 2
    return x
def read(H, e, D):
    x = rates(H, e, D); p = paths(D, *x); sq = {s: abs(H[s]) ** 2 - (2 - abs(H[s]) ** 2) / (N - 1) for s in S}; v = {s: 4 * np.maximum(abs(H[s]) ** 2, 1 / N) / N for s in S}; out = {}
    for s in S[1:]: E = abs(p[s] / p['zero']) ** 2; a, b = sq[s], sq['zero'] * E; k = a.sum() / b.sum(); sh = np.sqrt((v[s] + k * k * E * E * v['zero']).sum()) / b.sum(); rr = a.sum(1) / b.sum(1); out[s] = (k, max(sh, rr.std(ddof=1) / 3 ** .5), rr, a.sum(0) / b.sum(0), E)
    return x, out
def one(t): k, e = t[:2]; return "CAN'T TELL" if abs(k - BAR) <= 2 * e else 'LOST MORE' if k < BAR else 'LOST A LITTLE OR THE READING SLID' if k < 1 - 3 * e else 'ONLY TURNED'
def word(o): a, b = one(o['two']), one(o['one']); return a + (' AND 1 DOES IT TOO' if a.startswith('LOST') and b.startswith('LOST') else '')
WORLDS = {'only turned, drops blur it': {}, 'gone at once above 1': {'A': .1}, 'half gone above 1 (.5 squared)': {'A': .7}, 'wears away above 1, 10% a us': {'k': .1}, 'wears away above 1, 40% a us': {'k': .4}, 'any lit level takes it': {'A': .1, 'B': .1}, 'only turned, and reading slides .02': {'off': .02}, 'only turned, and reading slides .04': {'off': .04}, 'only turned, big turns to 80 deg a us': {'big': 80}}
def made(D, w, g):
    c1, c2 = np.radians([g.normal(-1, 2), g.normal(-10, 6) if 'big' not in w else g.choice([-1, 1]) * g.uniform(30, w['big'])]); p = paths(D, c1, c2); L0, T, ph = g.uniform(.6, .9), g.uniform(5, 20), g.normal(0, .3); out = {}
    for s in S:
        amp = L0 * np.exp(-W / T) * p[s] * (w.get('A', 1) * np.exp(-w.get('k', 0) * W) if s == 'two' else w.get('B', 1) if s == 'one' else 1); a = np.stack([amp * np.exp(1j * (ph + np.radians(g.normal(0, 1.5, (3, 6))) * W)) for _ in 'XY'], -1)
        out[s] = np.clip((1 - np.stack([a[..., 0].real, -a[..., 1].imag], -1)) / 2 + (w.get('off', 0) if s == 'two' else 0), 0, 1)
    return out
vec = lambda m: {s: (1 - 2 * m[s][..., 0]) - 1j * (1 - 2 * m[s][..., 1]) for s in S}
def show(Z):
    P = L.pops(Z); D = {e: drops(P, EM.index(e)) for e in EM}; print('held qubits, drops fit misses by:', ', '.join('q%d %.3f' % (e, d[2]) for e, d in D.items())); tally = {}
    for q in list(ONE) + REST:
        e = NB[q][0]; i = QS.index(q); H = vec({s: np.array([[[Z[s, key(w), h, r][:, i].mean(0) for h in 'XY'] for w in W] for r in (1, 2, 3)]) for s in S}); x, o = read(H, e, D[e]); t = word(o) if q in ONE else 'NO WORD (%s)' % ('beside q7' if 7 in NB[q] else 'beside two held qubits')
        tally.setdefault(t, []).append('q%d' % q); print('q%d beside %s: %s | turns %.1f in 1, %.1f above 1, deg a us | arrow with 0, by wait %s' % (q, ' and '.join('q%d' % a for a in NB[q]), t, *np.degrees(x), ' '.join('%.2f' % a for a in abs(H['zero']).mean(0))))
        [print('    held %s: KEPT %.2f +- %.2f, %s | rounds %s | by wait %s | foretold squared %s' % (n, *o[s][:2], one(o[s]), *[' '.join('%.2f' % a for a in v) for v in o[s][2:]])) for n, s in (('above 1', 'two'), ('in 1', 'one'))]
    [print('%s: %d, %s' % (t, len(v), ', '.join(v))) for t, v in tally.items()]; a, b = len(tally.get('ONLY TURNED', [])), sum(len(v) for t, v in tally.items() if t.startswith('LOST MORE')); print('OVERALL: %s' % ('OURS HOLDS' if 2 * a > len(ONE) and not b else 'OURS FAILS' if 2 * b > len(ONE) else 'SPLIT BY NAME'))
if __name__ == '__main__':
    a = sys.argv[1]
    if a == 'plant':
        P = L.pops(L.load()); D = {e: drops(P, EM.index(e)) for e in EM if e != 7}
        for n, (nm, w) in enumerate(WORLDS.items()):
            g = np.random.default_rng([99, n]); ws, ks = [], []
            for j in range(int(sys.argv[2])): e = list(D)[j % 6]; m = made(D[e], w, g); o = read(vec({s: g.binomial(N, m[s]) / N for s in S}), e, D[e])[1]; ws.append(word(o)); ks.append(o['two'][:2])
            print('%s, %d neighbors | %s | KEPT lowest %.2f, middle %.2f, highest %.2f' % (nm, len(ws), ', '.join('%s %d' % (t, ws.count(t)) for t in sorted(set(ws))), *np.quantile([k for k, _ in ks], (0, .5, 1))))
    if a == 'fake':
        Z = L.load(); P = L.pops(Z); g = np.random.default_rng(100); D = {e: drops(P, EM.index(e)) for e in EM}; F = {k: v.copy() for k, v in Z.items()}; cl = [i for i, q in enumerate(QS) if q not in EM]
        for k in F: F[k][:, cl] = g.integers(0, 2, (len(F[k]), len(cl)))
        for n, q in enumerate(NB):
            m = made(D[NB[q][0]], {} if n < len(NB) // 2 else {'A': .1}, g)
            for s in S:
                for r in (1, 2, 3):
                    for j, w in enumerate(W): [F[s, key(w), h, r].__setitem__((slice(None), QS.index(q)), g.random(N) < m[s][r - 1, j, t]) for t, h in enumerate('XY')]
        np.savez(sys.argv[2], **{json.dumps(list(k)): v for k, v in F.items()}); print('made up; only turned: %s | gone at once: %s' % (list(NB)[:len(NB) // 2], list(NB)[len(NB) // 2:]))
    if a == 'rehearse': assert sys.argv[2] != L.FILE; print('REHEARSAL. EVERY NEIGHBOR POINT BELOW IS MADE UP'); show(L.load(sys.argv[2]))
    if a == 'open':
        h = hashlib.sha256(open(__file__, 'rb').read()).hexdigest()[:16]
        try: ok = h in open(PASS).read()
        except FileNotFoundError: ok = False
        if not ok: print('SHUT: %s has not been passed; nothing opened' % h); sys.exit()
        show(L.load())
