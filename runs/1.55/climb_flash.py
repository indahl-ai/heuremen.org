# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
None
import sys, os, json, shutil, hashlib, numpy as np
sys.path.insert(0, '~/repo/DISCO/holes'); import above_neighbor as A, above_lights as AL, first_lights as F, climb_lights as CL
sys.path.insert(0, '~/repo/checks/tools'); import qubit_columns
PASS = A.W + 'climb_flash_pass.txt'; WHO = (145, 85); GONE = .25; C = 'kingston'; GROUPS = {'ONE': lambda k, N: k == 1, 'TWO': lambda k, N: k == 2, 'THREE OR MORE': lambda k, N: 2 < k < N, 'ALL': lambda k, N: k == N}
def climbs(e):
    out = []
    for r, i, m, p, u, t, v in F.paths(C, e)[2]: k, cl = CL.runs(u, t); out.append((r, i, m, np.where(p == 0, 0, np.where((p == 2) & cl & (k > 0), 10 + k, 9)), u))
    return out
def files(d, r): return d + '%s/flipjob_ibm_%s.json' % (r, C), d + '%s/flipraw_ibm_%s.npz' % (r, C)
def bits(P, e, d):
    J = []
    for r in AL.RUNS: a, b = files(d, r); j, z = json.load(open(a)), np.load(b); qubit_columns.check(j, z); c = [np.concatenate([z['c_%d' % i] for i, m in enumerate(j['meta']) if m.get('state') == t]) for t in '01']; J.append((j, z, AL.mid(c[0]), AL.mid(c[1])))
    B = {}
    for n in A.near(C, e, J[0][0]['S']):
        B[n] = []
        for r, i, m, k, u in P: j, z, p, q = J[r]; S = j['S']; assert qubit_columns.names(j, j['meta'][i]) == S; v = (z['fin_%d' % i][:, S.index(n)] - p[n]) / (q[n] - p[n]); B[n].append(np.where(v.real > .5, -1., 1.))
    return B
def kept(P, B, codes):
    T, W, V, rows = 0, 0, 0, {}
    for N in (4, 8):
        for k in range(1, N + 1):
            if not codes(k, N): continue
            for n, b in B.items():
                f = A.fit_row(P, b, N, 10 + k)
                if f is None: continue
                sq, er = A.square(f); w = 1 / (np.trace(f[1] @ f[1]) + np.trace(f[1])); T += w * sq; V += (w * er) ** 2; W += w; rows[n, N, k] = (sq, er)
    return (T / W, V ** .5 / W, rows) if W else (np.nan, np.inf, rows)
def word(a, c):
    if not np.isfinite(a[1] + c[1]): return "CAN'T TELL"
    if c[0] > 3 * c[1]: return 'COMES BACK'
    if a[0] + 2 * a[1] < GONE: return 'GONE WITHIN ONE FLASH'
    if a[0] < A.BAR - 2 * a[1]: return 'LOSES SOME WITHIN ONE FLASH'
    return 'FLASH BY FLASH' if a[0] > 3 * a[1] and a[0] - c[0] > 2 * np.hypot(a[1], c[1]) else "CAN'T TELL"
WORLDS = {'gone within one flash': lambda k: .05, 'each flash up keeps .7': lambda k: .7 ** k, 'each flash up keeps .5': lambda k: .5 ** k, 'each flash up keeps .3': lambda k: .3 ** k, 'only turned, start inside a flash, 40 deg a flash': 40, 'only turned, start inside a flash, 100 deg a flash': 100, 'only turned, start inside a flash, 200 deg a flash': 200, 'nothing goes': lambda k: 1., 'half goes at the climb, none after': lambda k: .5 if k else 1., 'only turned, start inside a flash, 300 deg a flash': 300}
def shares(P, kind, arrows, g):
    w = WORLDS[kind]; out = {}
    for n, a in arrows.items():
        ph, out[n] = {}, []
        for r, i, m, k, u in P:
            t = ph.setdefault((r, m['N'], m['copy']), g.uniform(0, 2 * np.pi)); up = np.where(k > 9, k - 10, 0); z = np.ones(len(k), complex)
            if callable(w): z = np.where(up > 0, np.array([w(j) for j in range(m['N'] + 1)], complex)[up], 1)
            else: z = np.where(up > 0, np.exp(1j * np.radians(w) * (up - g.random(len(k)))), 1)
            z = np.where(k == 9, .3, z) * a * np.exp(1j * t); out[n].append((1 + (z.real if m['setting'] == 'XX' else z.imag)) / 2)
    return out
OFF = {145: {144: .87, 146: .02}, 85: {77: .79, 84: .65, 86: .39}}
def arrows(P, e): return OFF[e]
def show(d):
    for e in WHO:
        P = climbs(e); B = bits(P, e, d); R = {g: kept(P, B, f) for g, f in GROUPS.items()}; cnt = {g: sum(int(sum((k == 10 + j).sum() for j in range(1, m['N'] + 1) if f(j, m['N']))) for r, i, m, k, u in P) for g, f in GROUPS.items()}
        assert sorted(B) == sorted(OFF[e]), 'wired neighbors changed'; print('kingston q%d WORD: %s | wired neighbors %s' % (e, word(R['ONE'], R['THREE OR MORE']), ', '.join('q%d' % n for n in B)))
        for g, (k, er, rows) in R.items(): print('  up %s: %d shots | KEPT squared %.2f +- %.2f | %s' % (g, cnt[g], k, er, ', '.join('q%d %s' % (n, '%.2f +- %.2f' % kept(P, {n: B[n]}, GROUPS[g])[:2]) for n in B)))
        for N in (4, 8): print('  %d flashes, by flashes up: %s' % (N, ' | '.join('%d: %.2f +- %.2f' % ((j,) + kept(P, B, lambda k, M: M == N and k == j)[:2]) for j in range(1, N + 1))))
        z = sum(int((k == 9).sum()) for *_, k, u in P); print('  shots in no group (plain 1s, climbs that broke, the rest): %d' % z)
if __name__ == '__main__':
    a = sys.argv[1]
    if a == 'plant':
        for w, kind in enumerate(WORLDS):
            for e in WHO:
                g = np.random.default_rng([101, w, e]); P = climbs(e); ws, on, th = [], [], []
                for _ in range(int(sys.argv[2])): B = {n: [np.where(g.random(len(p)) < p, 1., -1.) for p in v] for n, v in shares(P, kind, arrows(P, e), g).items()}; x, y = kept(P, B, GROUPS['ONE']), kept(P, B, GROUPS['THREE OR MORE']); ws.append(word(x, y)); on.append(x[:2]); th.append(y[0])
                on = np.array(on); print('%s, q%d, %d worlds | %s | ONE reads %.2f, error printed %.2f, real scatter %.2f | THREE OR MORE %.2f' % (kind, e, len(ws), ', '.join('%s %d' % (t, ws.count(t)) for t in sorted(set(ws))), *on.mean(0), on[:, 0].std(), np.array(th).mean(0)))
    if a == 'fake':
        d = sys.argv[2]; g = np.random.default_rng(102); made = {}
        for e, kind in zip(WHO, ('gone within one flash', 'each flash up keeps .5')): P = climbs(e); s = shares(P, kind, arrows(P, e), g); [made.__setitem__((n, r, i), s[n][q]) for n in s for q, (r, i, *_) in enumerate(P)]
        for r, run in enumerate(AL.RUNS):
            x, y = files(AL.R, run); X, Y = files(d, run); os.makedirs(os.path.dirname(X), exist_ok=True); shutil.copy(x, X); j = json.load(open(x)); z = dict(np.load(y)); c = [np.concatenate([z['c_%d' % i] for i, m in enumerate(j['meta']) if m.get('state') == t]) for t in '01']; p, q = AL.mid(c[0]), AL.mid(c[1])
            for key in [k for k in z if k.startswith('fin_')]:
                i = int(key[4:]); f = z[key].copy()
                for a_, n in enumerate(j['S']): pr = made.get((n, r, i), np.full(len(f), .5)); o = g.random(len(f)) >= pr; f[:, a_] = np.where(o, q[n], p[n]) + abs(q[n] - p[n]) * .08 * (g.normal(size=len(f)) + 1j * g.normal(size=len(f)))
                z[key] = f
            np.savez(Y, **z)
        print('made up: q145 gone within one flash, q85 keeps .5 each flash up')
    if a == 'rehearse': assert os.path.realpath(sys.argv[2]) != os.path.realpath(AL.R); print('REHEARSAL. EVERY NEIGHBOR POINT BELOW IS MADE UP'); show(sys.argv[2])
    if a == 'open':
        h = hashlib.sha256(open(__file__, 'rb').read()).hexdigest()[:16]
        try: ok = h in open(PASS).read()
        except FileNotFoundError: ok = False
        if not ok: print('SHUT: %s has not been passed; nothing opened' % h); sys.exit()
        show(AL.R)
