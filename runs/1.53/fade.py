# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

None
import sys, os, json, hashlib, numpy as np
from multiprocessing import Pool
from scipy.optimize import least_squares
HERE = '~/work/clock/sound/q147/'; sys.path[:0] = [HERE, os.path.dirname(HERE[:-1])]; R0 = '~/repo/arxiv_one_readout/'

KINDS = {'plain': 0, 'bell': 0, 'wiring': 0, 'both': 1, 'pull free': 1, 'plain + shift': 1, 'wiring + shift': 1, 'plain + wrong way': 1, 'wiring + wrong way': 1, 'falls': 0, 'falls, other sign': 0, 'falls + shift': 1, 'falls + wrong way': 1}
def beat(t, zz, s=1.): return np.prod([np.cos(np.pi * s * z * t) for z in zz], axis=0) if len(zz) else np.ones(len(t))
def fall(t, zz, g, sign, flips):
    None
    F = np.ones(len(t), complex)
    for z, r in zip(zz, g):
        if flips: h = r / 2; w = np.sqrt((np.pi * z) ** 2 - h * h + 0j); F = F * np.exp(-h * t) * (np.cos(w * t) + h * t * np.sinc(w * t / np.pi))
        else: a = -2j * np.pi * z * sign; F = F * np.exp(-a * t / 2) * .5 * (1 + np.exp((a - r) * t) + (r * (np.exp((a - r) * t) - 1) / (a - r) if abs(a - r) > 1e-9 else r * t))
    return F
def shape(kind, N, t, W, c, x):
    zz, g, flips = W
    if kind.startswith('falls'): return np.exp(-c * N) * fall(t, zz, g, -1 if 'other' in kind else 1, flips)
    if kind == 'bell': return np.exp(-np.sign(c) * (c * N) ** 2)
    if kind == 'both': return np.exp(-c * N - np.sign(x) * (x * N) ** 2)
    if kind.startswith('wiring'): return np.exp(-c * N) * beat(t, zz)
    if kind == 'pull free': return np.exp(-c * N) * beat(t, zz, x)
    return np.exp(-c * N)
def fit(kind, N, t, z, n, W, mid):
    None
    ex = KINDS[kind]; sh = '+' in kind; way = 1 - 1j if 'wrong' in kind else 1 + 1j; s = np.sqrt(np.r_[1 - np.clip(z.real, -.99, .99) ** 2, 1 - np.clip(z.imag, -.99, .99) ** 2] / n); v = np.r_[z.real, z.imag] / s; K = np.arange(0, 2 * np.pi / np.gcd.reduce(N[N > 0]), .8 / N.max()); T = []
    for c in (.003, .01, .02, .04, .08):
        for x in ((.25, .6, 1., 1.5, 2.2) if kind == 'pull free' else (.005, .015, .04) if kind == 'both' else (0,)):
            m = np.exp(1j * np.outer(K, N)) * shape(kind, N, t, W, c, x); C = [np.concatenate([m.real, m.imag], 1) / s, np.concatenate([-m.imag, m.real], 1) / s] + ([np.r_[np.ones(len(N)), np.full(len(N), way.imag)] / s * np.ones((len(K), 1))] if sh else []); A = np.stack(C, 2); G = np.einsum('kni,knj->kij', A, A) + 1e-6 * np.eye(A.shape[2]); w = np.linalg.solve(G, np.einsum('kni,n->ki', A, v)[..., None])[..., 0]; r = ((v - np.einsum('kni,ki->kn', A, w)) ** 2).sum(1); T += [(r[i], K[i], c, x) for i in np.argsort(r)[:2]]
    def f(p): m = p[0] * np.exp(1j * (p[1] + p[3] * N)) * shape(kind, N, t, W, p[2], p[4] if ex and not sh else 0) + (p[4] * way if sh else 0); return np.r_[np.r_[z.real - m.real, z.imag - m.imag] / s, (p[0] - .95) / .1, np.angle(np.exp(1j * (p[1] - mid))) / np.radians(6)]
    lo, hi = [-2, -10, -.5, -20], [2, 10, .5, 20]; lo, hi = (lo + [0 if kind == 'pull free' else -1], hi + [4 if kind == 'pull free' else 1]) if ex else (lo, hi); best = None
    for r, k, c, x in sorted(T)[:4]:
        q = least_squares(f, [.95, mid, c, k] + [x if not sh else .01] * ex, bounds=(lo, hi), max_nfev=200); best = q if best is None or q.cost < best.cost else best
    e = np.sqrt(np.abs(np.diag(np.linalg.pinv(best.jac.T @ best.jac)))); return 2 * best.cost, best.x, e * max(1, np.sqrt(2 * best.cost / max(2 * len(N) - 2 - ex, 1)))
def name(N, t, z, n, W, mid): return {k: fit(k, N, t, z, n, W, mid) for k in KINDS}
def ok(r, k, N): return r[k][0] <= 3 * (2 * len(N) - 2 - KINDS[k])
RUN = {'control': ([0, 2, 4, 8], 2000), 'count': ([0, 1, 3, 9, 27, 54, 81], 2000), 'echo': ([0, 2, 4, 8, 16], 8000), 'echo with flips': ([0, 2, 4, 8, 16], 8000)}
def line(tag, R, N):
    a = [x for x in R if x['pull free'][2][4] < .25]; print('  %-44s fits: %s | wiring less by 16 than plain %2d, plain less by 16 than wiring %2d; falls than plain %2d, plain than falls %2d | s, middle of the %d with an error under .25: %s' % (tag, ', '.join('%s %d' % (k, sum(ok(x, k, N) for x in R)) for k in KINDS), sum(x['plain'][0] - x['wiring'][0] > 16 for x in R), sum(x['wiring'][0] - x['plain'][0] > 16 for x in R), sum(x['plain'][0] - x['falls'][0] > 16 for x in R), sum(x['falls'][0] - x['plain'][0] > 16 for x in R), len(a), '%.2f, spread %.2f' % (np.median([x['pull free'][1][4] for x in a]), np.std([x['pull free'][1][4] for x in a])) if a else 'none'), flush=True)
def plants(names=40):
    r = np.random.default_rng(47); print('MADE-UP ARROWS, %d names a line, pulls drawn 2 to 10 kHz, one or two neighbors, step 2.2 us' % names)
    for run, (N, n) in RUN.items():
        N = np.array(N); t = N * 2.2e-3; print(run)
        for what in ('plain', 'bell', 'wiring as recorded', 'wiring, half the record', 'wiring, neighbor falls (T1 150 us)', 'plain + shift .05', 'wiring + shift .05', 'wiring, neighbor falls (T1 150 us) + shift .05'):
            O = []
            for _ in range(names):
                zz = r.uniform(2, 10, r.integers(1, 3)); c = r.uniform(.005, .03); k = np.radians(r.uniform(-30, 30)); F = np.exp(-c * N)
                if what == 'bell': F = np.exp(-(r.uniform(.01, .04) * N) ** 2)
                g = np.full(len(zz), 1 / .15 if 'falls' in what else 0.)
                if what.startswith('wiring'): F = F * (fall(t, zz, g, 1, 'flips' in run) if 'falls' in what else beat(t, zz, .5 if 'half' in what else 1.))
                z = r.uniform(.9, 1) * F * np.exp(1j * (np.radians(-90 + r.normal(0, 4)) + k * N)) + (.05 * (1 + 1j) if 'shift' in what else 0); d = lambda v: 1 - 2 * r.binomial(n, (1 - np.clip(v, -1, 1)) / 2) / n; O.append(name(N, t, d(z.real) + 1j * d(z.imag), n, (zz, g if 'falls' in what else np.full(len(zz), 1 / .15), 'flips' in run), -np.pi / 2))
            line(what, O, N)
def record(c, run):
    None
    P = json.load(open(R0 + ('dd_run/props_dd_ibm_%s.json' if 'echo' in run else 'deciding_runs/props_count_ibm_%s.json') % c)); Z = {x['name'][3:]: x['value'] * 1e6 for x in P['general'] if x['name'].startswith('zz_')}; W = {}
    for g in P['gates']:
        if len(g['qubits']) == 2: a, b = g['qubits']; W[min(a, b), max(a, b)] = Z.get('%d%d' % (a, b), Z.get('%d%d' % (b, a)))
    G = {q: next((1e3 / x['value'] for x in l if x['name'] == 'T1' and x['value'] > 0), 0.) for q, l in enumerate(P['qubits'])}; return W, G
def one(a):
    None
    q, N, t, z, n, W, mid, bor = a; r = name(N, t, z, n, W, mid)
    for k in ('wiring', 'falls'): m = np.array([fit(k, N, t, z, n, w, mid)[0] for w in bor]) - r[k][0]; r['own ' + k] = np.mean(np.where(abs(m) < 1e-3, .5, m > 0))
    return q, r
def made(world, N, t, n, W, r):
    None
    c, g, k = r.uniform(.005, .03), r.uniform(.01, .04), np.radians(r.uniform(-8, 8)); F = np.exp(-(g * N) ** 2) if world == 'none' else np.exp(-c * N) * (beat(t, W[0]) if world == 'wiring' else fall(t, *W[:2], 1, W[2])); z = r.uniform(.9, 1) * F * np.exp(1j * (np.radians(-90 + r.normal(0, 4)) + k * N)); d = lambda v: 1 - 2 * r.binomial(n, (1 - np.clip(v, -1, 1)) / 2) / n; return d(z.real) + 1j * d(z.imag)
def walk(world=None):
    import edge as E, meter as M; rng = np.random.default_rng(5); mk = np.random.default_rng(83); OUT = {}; NONE = json.load(open(HERE + 'fade_none.json')) if world is None else {}
    for c in E.CH:
        step = json.load(open(R0 + 'dd_run/job_dd_ibm_%s.json' % c))['info']['L_dt'] * 4e-6
        for run, S, A, n in [x for x in M.runs(c) if ('D', 0) in x[2]]:
            Z, G = record(c, run); fl = run == 'echo on'; W = {}
            for q in S: e = [(z, a if b == q else b) for (a, b), z in Z.items() if q in (a, b) and a in S and b in S]; W[q] = (np.array([z for z, _ in e]), np.array([G[u] for _, u in e]), fl)
            mid = np.angle(np.mean(A['D', 0] / np.abs(A['D', 0]))) if world is None else -np.pi / 2
            for md in 'MD':
                N0 = np.array([0] + sorted(x for m, x in A if m == md and x)); J = []
                for i, q in enumerate(S):
                    if q in (84, 86) or (c == 'marrakesh' and q in (13, 15)): continue
                    z = np.array([A['D', 0][i]] + [A[md, x][i] for x in N0[1:]]) if world is None else made(world, N0, N0 * step, n, W[q], mk); pool = [W[j] for j in S if j != q and len(W[j][0]) == len(W[q][0])]; J.append((q, z, W[q], [pool[j] for j in rng.choice(len(pool), min(20, len(pool)), replace=False)]))
                for top in ([81, 27] if run == 'count' else [N0.max()]):
                    u = N0 <= top; N = N0[u]; t = N * step
                    with Pool(3) as P: O = dict(P.map(one, [(q, N, t, z[u], n, w, mid, b) for q, z, w, b in J], chunksize=8))
                    R = list(O.values()); key = '%s, %s, %s, waits to %.0f us' % (c, run, 'lit' if md == 'M' else 'dark', t.max() * 1e3); a = [x['pull free'][1][4] for x in R if x['pull free'][2][4] < .25]
                    print('\n%s, counts %s | ROWS: %d waiting = %d read + %d kept shut | waiting neighbors with no recorded fall: %d; wires with no recorded pull or 0: %d of %d' % (key, list(N), len(S), len(O), len(S) - len(O), sum((w[1] == 0).sum() for w in W.values()), sum(not z for (a_, b_), z in Z.items() if a_ in S and b_ in S), sum(a_ in S and b_ in S for a_, b_ in Z))); line('ALL', R, N); OUT[key] = [float(np.median(a)) if a else None]
                    for k in ('wiring', 'falls'):
                        o = np.array([x['own ' + k] for x in R]); OUT[key] += [float(o.mean())]; print('  own pull beats a borrowed one, %s: mean %.2f, luck is .50 (%.2f); middle name %.2f; names over .9: %d, under .1: %d' % (k, o.mean(), .29 / np.sqrt(len(o)), np.median(o), sum(o > .9), sum(o < .1)))
                    if key in NONE: print('  BESIDE IT, made-up arrows with no wire at all: s %s, own beats borrowed %.2f (wiring), %.2f (falls)' % ('%.2f' % NONE[key][0] if NONE[key][0] is not None else 'none', *NONE[key][1:]))
                    print('  name | recorded pulls kHz | neighbors\' T1 us | miss: ' + ', '.join(KINDS) + ' | s (error) | own beats borrowed: wiring, falls')
                    for q, r in O.items(): print('  %s | %s | %s | %s | %.2f (%.2f) | %.2f %.2f' % (E.nm(c, q), ' '.join('%.1f' % v for v in W[q][0]), ' '.join('%.0f' % (1e3 / v) if v else 'none' for v in W[q][1]), ' '.join('%.0f' % r[k][0] for k in KINDS), r['pull free'][1][4], min(r['pull free'][2][4], 9), r['own wiring'], r['own falls']), flush=True)
    if world: json.dump(OUT, open(HERE + 'fade_%s.json' % world, 'w'), indent=0)
def real():
    h = [hashlib.sha256(open(HERE + f, 'rb').read()).hexdigest()[:16] if os.path.exists(HERE + f) else 'none' for f in ('fade.py', 'FADE_PLAN.md')]; p = open(HERE + 'fade_pass.txt').read().split() if os.path.exists(HERE + 'fade_pass.txt') else []
    if not all(x in p for x in h): raise SystemExit('STOPPED: second check has not passed this script and plan (fade_pass.txt)')
    walk()
if __name__ == '__main__':
    a = sys.argv[1:]
    if a == ['plants']: plants()
    elif len(a) == 2 and a[0] == 'made' and a[1] in ('none', 'wiring', 'falls'): print('MADE-UP ARROWS, world: %s. No arrow here is real.' % a[1]); walk(a[1])
    elif a == ['real']: real()
    else: raise SystemExit('plants | made none | made wiring | made falls | real')
