# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
None
import sys, os, json, shutil, hashlib, numpy as np
sys.path.insert(0, '~/repo/DISCO/holes'); import shut_runs, climb_flash as X, above_neighbor as A, above_lights as AL, first_lights as F, climb_lights as CL
E, Q, START, STEP, SEEN = 85, 77, -3., -60., .56; PASS = A.W + 'q77_walk_pass.txt'; OFF = X.OFF[E]
G = {'ONE': lambda k, N: k == 1, 'TWO': lambda k, N: k == 2, 'THREE OR MORE': lambda k, N: 2 < k < N, 'TWO OR MORE': lambda k, N: 1 < k < N, 'ONE OR MORE': lambda k, N: k < N, 'ALL': lambda k, N: k == N}
def shots():
    out = []
    for r, i, m, p, u, t, v in F.paths('kingston', E)[2]: k, c = CL.runs(u, t); h, d = CL.runs(u, ~t); out.append((r, i, m, np.where(p == 0, 0, np.where((p == 2) & c & (k > 0), 10 + k, np.where((p == 1) & d & (h > 0), 30 + h, 9))), u))
    return out
def fits(P, b, base): return {(N, k): f for N in (4, 8) for k in range(1, N + 1) for f in [A.fit_row(P, b, N, base + k)] if f is not None}
def line(R, g, start=START, step=STEP):
    v = []
    for (N, k), (K, C) in R.items():
        if G[g](k, N): a = np.radians(start + step * k); d, e = np.array([np.cos(a), np.sin(a)]), np.array([-np.sin(a), np.cos(a)]); v.append((d @ K, d @ C @ d, e @ K, 2 / np.trace(C)))
    if not v: return np.nan, np.inf, np.nan
    v = np.array(v); w = v[:, 3] / v[:, 3].sum(); return (w * v[:, 0]).sum(), (w ** 2 * v[:, 1]).sum() ** .5, (w * v[:, 2]).sum()
def one(R, g): a, b = line(R, g, 0., 0.), line(R, g, 90., 0.); return np.hypot(a[0], b[0])
def word(R, g='TWO OR MORE'):
    a = line(R, g)
    if a[0] > 3 * a[1]: return 'WALKS' if a[0] - one(R, g) > a[1] else 'POINTS ONE WAY AS WELL'
    return "DOESN'T WALK LIKE THAT" if a[0] + 2 * a[1] < SEEN / 2 else "CAN'T TELL"
def count(P, base, g): return sum(int(sum((k == base + j).sum() for j in range(1, m['N'] + 1) if G[g](j, m['N']))) for r, i, m, k, u in P)

rot = lambda d: np.exp(1j * np.radians(d))
WORLDS = {'walks as seen, .56': lambda k, N, z: .56 * rot(START + STEP * k), 'walks, .40': lambda k, N, z: .4 * rot(START + STEP * k), 'walks, whole': lambda k, N, z: .95 * rot(START + STEP * k), 'walks -65 a flash, .56': lambda k, N, z: .56 * rot(START - 65 * k), 'walks -50 a flash, .56': lambda k, N, z: .56 * rot(START - 50 * k), 'walks the other way, .56': lambda k, N, z: .56 * rot(START + 60 * k), 'walks -30 a flash, .56': lambda k, N, z: .56 * rot(START - 30 * k), 'gone': lambda k, N, z: 0j, 'only shrinks, .7 a flash': lambda k, N, z: .7 ** k + 0j, 'only shrinks, .9 a flash': lambda k, N, z: .9 ** k + 0j, 'one fixed angle, any, .56': lambda k, N, z: .56 * rot(z[0, 0]), 'one fixed angle, any, whole': lambda k, N, z: .95 * rot(z[0, 0]), 'any way by flash count, .56': lambda k, N, z: .56 * rot(z[N, k]), 'any way by flash count, whole': lambda k, N, z: .95 * rot(z[N, k])}
def made(P, arrows, f, g):
    z = g.uniform(0, 360, (9, 10)); ph = {}; out = []
    for r, i, m, k, u in P:
        t = ph.setdefault((r, m['N'], m['copy']), g.uniform(0, 2 * np.pi)); T = np.array([1] + [f(j, m['N'], z) for j in range(1, m['N'] + 1)], complex); up = np.where((k > 9) & (k < 30), k - 10, 0); v = np.where(k == 9, .3, np.where(k > 30, rot(-3.4 * (k - 30)), T[up])) * arrows * np.exp(1j * t); out.append((1 + (v.real if m['setting'] == 'XX' else v.imag)) / 2)
    return out
def show(d):
    P = shots(); B = X.bits(P, E, d); assert sorted(B) == sorted(OFF), 'wired neighbors changed'; R = fits(P, B[Q], 10); a = line(R, 'TWO OR MORE'); say = lambda t, v, n: print('  %s: %d shots | ALONG %+.2f +- %.2f | ACROSS %+.2f' % (t, n, v[0], v[1], v[2]))
    print('kingston q85 on q77 WORD: %s' % word(R)); print('  ONE WAY, no turning: %.2f' % one(R, 'TWO OR MORE')); say('two or more up, above 1', a, count(P, 10, 'TWO OR MORE'))
    for r in (0, 1): I = [i for i, c in enumerate(P) if c[0] != r]; p = [P[i] for i in I]; Z = fits(p, [B[Q][i] for i in I], 10); say('without %s, %s' % (AL.RUNS[r], word(Z)), line(Z, 'TWO OR MORE'), count(p, 10, 'TWO OR MORE'))
    print(' no word from here on')
    for g in ('ONE', 'TWO', 'THREE OR MORE', 'ONE OR MORE', 'ALL'): say('up %s, above 1' % g, line(R, g), count(P, 10, g))
    for t, s, q in (('no step, the start angle kept', START, 0.), ('-65 a flash', START, -65.)): say('two or more up, held to %s' % t, line(R, 'TWO OR MORE', s, q), count(P, 10, 'TWO OR MORE'))
    H = fits(P, B[Q], 30)
    for g in ('ONE OR MORE', 'ALL'): say('plain 1, up %s, on the walk line' % g, line(H, g), count(P, 30, g)); say('plain 1, up %s, on -3.4 a flash from 0' % g, line(H, g, 0., -3.4), count(P, 30, g))
    for t, Z in (('above 1', R), ('plain 1', H)):
        for N in (4, 8): print('  q77 by flashes up, %s, %d flashes: %s' % (t, N, ' | '.join('%d: %.2f@%+.0f (%.2f), foretold %+.0f' % (k, np.hypot(*Z[N, k][0]), np.degrees(np.arctan2(*Z[N, k][0][::-1])), (np.trace(Z[N, k][1]) / 2) ** .5, (START + STEP * k + 180) % 360 - 180) if (N, k) in Z else '%d: too few' % k for k in range(1, N + 1))))
    for n in OFF:
        if n != Q: say('q%d on the same line, two or more up, above 1' % n, line(fits(P, B[n], 10), 'TWO OR MORE'), count(P, 10, 'TWO OR MORE'))
    print('  shots in no group: %d' % sum(int((k == 9).sum()) for *_, k, u in P))
if __name__ == '__main__':
    a = sys.argv[1]
    if a == 'counts':
        P = shots()
        for t, b in (('above 1', 10), ('plain 1', 30)): print('q85 %s | %s' % (t, ' | '.join('%s %d' % (g, count(P, b, g)) for g in G)))
        for r in (0, 1): p = [c for c in P if c[0] == r]; print('%s, above 1 | %s' % (AL.RUNS[r], ' | '.join('%s %d' % (g, count(p, 10, g)) for g in G)))
    if a == 'plant':
        P = shots()
        for w, (kind, f) in enumerate(WORLDS.items()):
            g = np.random.default_rng([855, w]); Z = [fits(P, [np.where(g.random(len(p)) < p, 1., -1.) for p in made(P, OFF[Q], f, g)], 10) for _ in range(int(sys.argv[2]))]; V = np.array([line(z, 'TWO OR MORE') for z in Z]); s = [word(z) for z in Z]
            print("%s, %d worlds | WALKS %d | POINTS ONE WAY AS WELL %d | DOESN'T WALK LIKE THAT %d | CAN'T TELL %d | ALONG %+.2f, error printed %.2f, real scatter %.2f" % (kind, len(s), s.count('WALKS'), s.count('POINTS ONE WAY AS WELL'), s.count("DOESN'T WALK LIKE THAT"), s.count("CAN'T TELL"), V[:, 0].mean(), V[:, 1].mean(), V[:, 0].std()), flush=True)
    if a == 'fake':
        d = sys.argv[2]; assert os.path.realpath(d) != os.path.realpath(AL.R); g = np.random.default_rng(856); P = shots(); M = {n: made(P, OFF[n], WORLDS['walks as seen, .56' if n == Q else 'gone'], g) for n in OFF}; made_ = {(n, r, i): M[n][q] for n in M for q, (r, i, *_) in enumerate(P)}
        for r, run in enumerate(AL.RUNS):
            x, y = X.files(AL.R, run); x2, y2 = X.files(d, run); os.makedirs(os.path.dirname(x2), exist_ok=True); shutil.copy(x, x2); j = json.load(open(x)); z = dict(np.load(y)); c = [np.concatenate([z['c_%d' % i] for i, m in enumerate(j['meta']) if m.get('state') == t]) for t in '01']; p, q = AL.mid(c[0]), AL.mid(c[1])
            for key in [k for k in z if k.startswith('fin_')]:
                i = int(key[4:]); f = z[key].copy()
                for s, n in enumerate(j['S']): o = g.random(len(f)) >= made_.get((n, r, i), np.full(len(f), .5)); f[:, s] = np.where(o, q[n], p[n]) + abs(q[n] - p[n]) * .08 * (g.normal(size=len(f)) + 1j * g.normal(size=len(f)))
                z[key] = f
            np.savez(y2, **z)
        print('made up: q77 walks as seen, q84 and q86 gone')
    if a == 'rehearse': assert os.path.realpath(sys.argv[2]) != os.path.realpath(AL.R); print('REHEARSAL. EVERY NEIGHBOR POINT BELOW IS MADE UP'); show(sys.argv[2])
    if a == 'open':
        h = hashlib.sha256(open(__file__, 'rb').read()).hexdigest()[:16]
        try: ok = h in open(PASS).read()
        except FileNotFoundError: ok = False
        if not ok: print('SHUT: %s has not been passed; nothing opened' % h); sys.exit()
        show(AL.R)
