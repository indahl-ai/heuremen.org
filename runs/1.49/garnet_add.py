"""garnet_add.py (22 Dec): IQM Garnet, real mid-circuit readouts. Does the light add up; the S67-form call; the energy call.
Run it through rerun.py. The sending part, the made-up-data test and the one-time opener are not in this copy."""
import os, sys, json, math, hashlib, datetime
import numpy as np
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
QS = list(range(1, 21)); LIT = [4, 8, 10, 14]; CLOCK = 7
SPEC = [q for q in QS if q not in LIT and q != CLOCK]                # read in every arm
NEAR = [9, 3, 5, 13, 15, 1, 11, 18]                                  # next to at least one lit qubit (square grid)
TWO = [9, 3, 5, 13, 15]                                              # next to two or more: where adding can be told from the largest single
FAR = [q for q in SPEC if q not in NEAR]                             # next to none: the duration / like-for-like control
LINKS = {9: [4, 8, 10, 14], 3: [4, 8], 5: [4, 10], 13: [8, 14], 15: [10, 14], 1: [4], 11: [10], 18: [14]}
NS = [2, 4, 6]; SHOTS = 3000; SEED = 2026122202
SINGLES = [(q,) for q in LIT]; PAIRS = [(a, b) for i, a in enumerate(LIT) for b in LIT[i + 1:]]; ALL = tuple(LIT)

TIER = os.environ.get('TIER', 'scout')   # energy: 7 circuits | scout: + all lit vs none at N=4 (13) | full: + singles (addition) and the S67 lengths (33)

def plan():
    """(tag) list. tag = [kind, lit set as string, N, basis]"""
    key = lambda s: '+'.join(map(str, s)) or 'none'
    items = [['arm', 'none', 0, h] for h in 'XY']
    for N in NS:
        for s in ('none', key(ALL)): items += [['arm', s, N, h] for h in 'XY']
    items += [['arm', 'none', 3, h] for h in 'XY'] + [['arm', 'none2', 4, h] for h in 'XY']
    for s in SINGLES: items += [['arm', key(s), 4, h] for h in 'XY']
    items += [['energy', key(ALL), N, '-'] for N in (1, 2, 4, 6, 8)]
    items += [['cal', str(b), 0, '-'] for b in (0, 1)]
    if TIER != 'full':
        keep = [t for t in items if t[0] != 'arm' or (TIER == 'scout' and t[2] == 4 and t[1] in ('none', 'none2', key(ALL)))]
        items = keep
    return [items[i] for i in np.random.default_rng(SEED).permutation(len(items))]

def circuit(tag):
    from braket.circuits import Circuit
    kind, s, N, h = tag; lit = [] if s.startswith('none') or kind == 'cal' else [int(x) for x in s.split('+')]
    c = Circuit(); k = 0
    for q in QS: c.prx(q, 0.0, 0.0)                                  # every qubit is in the box
    if kind == 'cal' and s == '1':
        for q in QS: c.prx(q, math.pi, 0.0)
    if kind == 'energy':
        for q in lit: c.prx(q, math.pi, 0.0)
    if kind == 'arm':
        for q in SPEC: c.prx(q, math.pi / 2, math.pi / 2)            # |+>
    for _ in range(N):
        for q in [CLOCK] + lit: c.measure_ff(q, k); k += 1           # clock read in EVERY arm: same elapsed time whatever is lit
        c.barrier(QS)
    if h == 'X':
        for q in SPEC: c.prx(q, math.pi / 2, -math.pi / 2)
    if h == 'Y':
        for q in SPEC: c.prx(q, math.pi / 2, 0.0)
    out = Circuit().add_verbatim_box(c)
    for q in QS: out.measure(q)
    return out

# ------------------------------------------------------------------ data: C[tag tuple] = (2, 20) counts of 1s in the first and second half of shots
HALF = SHOTS // 2
def resample(C, g):
    return {t: g.binomial(HALF, np.clip(v / HALF, 0, 1)) for t, v in C.items()}

def expect(C):
    """readout-corrected expectation per qubit from the two cal circuits"""
    z0 = 1 - 2 * C['cal', '0', 0, '-'].sum(0) / SHOTS; z1 = 1 - 2 * C['cal', '1', 0, '-'].sum(0) / SHOTS
    c = (z0 + z1) / 2; v = np.maximum((z0 - z1) / 2, .3)
    def H_(s, N, half=None):
        r = []
        for h in 'XY':
            a = C['arm', s, N, h]; n1 = a.sum(0) if half is None else a[half]; m = SHOTS if half is None else HALF
            r.append((1 - 2 * n1 / m - c) / v)
        return r[0] - 1j * r[1]
    def power(s, N):
        out = np.abs(H_(s, N)) ** 2
        for h in 'XY':
            x = 1 - 2 * C['arm', s, N, h].sum(0) / SHOTS; out = out - (1 - x * x) / SHOTS / v ** 2
        return out
    return H_, power, v

ix = lambda qs: [q - 1 for q in qs]
allkey = '+'.join(map(str, ALL))
turn = lambda a, b: np.angle(a * np.conj(b))

def additivity(C):
    """b = sum(obs*P1)/sum(P2*P1) over the two-lit spectators. P = sum of the turns of that spectator's ADJACENT lit qubits lit alone, against
    'none' (shot halves 1 and 2); obs = the all-lit turn against 'none2' (independent shots, so noise in the prediction cannot bend the ratio).
    Rivals on the same footing: the largest single (chosen on half 1, read on half 2), half the sum."""
    H_, _, _ = expect(C)
    P = {h: {l: turn(H_(str(l), 4, h), H_('none', 4, h)) for l in LIT} for h in (0, 1)}
    obs = turn(H_(allkey, 4), H_('none2', 4))[ix(TWO)]
    p1, p2 = (np.array([sum(P[h][l][q - 1] for l in LINKS[q]) for q in TWO]) for h in (0, 1))
    mr = np.array([P[1][max(LINKS[q], key=lambda l: abs(P[0][l][q - 1]))][q - 1] for q in TWO])
    den = (p2 * p1).sum()
    return float((obs * p1).sum() / den), float((mr * p1).sum() / den), float(den / len(TWO))

def checks(C):
    """like-for-like: far spectators must not turn when the four lit ones are read; 'none2' must not turn against 'none'"""
    H_, _, _ = expect(C)
    far = float(np.degrees(np.median(turn(H_(allkey, 4), H_('none', 4))[ix(FAR)])))
    rep = float(np.degrees(np.median(turn(H_('none2', 4), H_('none', 4))[ix(NEAR)])))
    return far, rep

def time_leg(C, N):
    """(b): rms coherence of the all-lit arm over the matched wait (same N clock reads, nothing lit). Rivals: the wait at 0, N/2, 2N where run"""
    _, power, _ = expect(C); amp = lambda s, n: np.sqrt(max(np.mean(power(s, n)[ix(NEAR)]), 1e-8))
    seen = amp(allkey, N); out = {'called': seen / amp('none', N)}
    for name, n in (('light costs no time', 0), ('costs half', N // 2), ('costs double', 2 * N)):
        if n in [0, 3] + NS: out[name] = seen / amp('none', n)
    return out

def energy(C):
    """P(1) on each lit qubit after N readouts, readout-corrected; r fitted on N = 1, 2, 4 with the N = 0 point from cal1. Returns obs-pred at 6, 8
    for the law r^N and for the rivals 'stops at N = 4' and 'straight line'."""
    e0 = C['cal', '0', 0, '-'].sum(0) / SHOTS; e1 = C['cal', '1', 0, '-'].sum(0) / SHOTS
    p = {N: ((C['energy', allkey, N, '-'].sum(0) / SHOTS - e0) / (e1 - e0))[ix(LIT)] for N in (1, 2, 4, 6, 8)}
    N = np.array([1, 2, 4.]); Y = np.array([p[1], p[2], p[4]])
    lr = (N[:, None] * np.log(np.clip(Y, .05, 1.0))).sum(0) / (N ** 2).sum()
    slope = (N[:, None] * (Y - 1)).sum(0) / (N ** 2).sum()
    out = {}
    for n in (6, 8):
        out[n] = {'law r^N': float(np.mean(p[n] - np.exp(lr * n))), 'no loss past 4': float(np.mean(p[n] - p[4])), 'straight line': float(np.mean(p[n] - (1 + slope * n)))}
    return out

def both(v): return v[0] if v[0] == v[1] else 'CANNOT_TELL'

def analyze(C, say, nb=2000):
    have = lambda s, n: ('arm', s, n, 'X') in C
    if have(allkey, 4): scout_call(C, say, nb)
    if have('2', 4) or have(str(LIT[0]), 4):
        body(C, say, nb)
    energy_call(C, say, nb)

def scout(C):
    """median |all-lit turn| on spectators next to lit, minus the same on spectators next to none (deg); both against 'none2'"""
    H_, _, _ = expect(C); t = np.degrees(np.abs(turn(H_(allkey, 4), H_('none2', 4))))
    return float(np.median(t[ix(NEAR)]) - np.median(t[ix(FAR)]))

def scout_call(C, say, nb):
    H_, _, _ = expect(C); vs = []; cis = []
    for seed in (1, 2):
        g = np.random.default_rng(seed); lo, hi = np.percentile([scout(resample(C, g)) for _ in range(nb)], [2.5, 97.5]); cis.append((lo, hi))
        vs.append('HIT' if lo > 3 else 'MISS' if hi < 3 else 'CANNOT_TELL')
    say('all four lit, turn at N=4 against none, per spectator (deg): ' + ' '.join(f'{q}: {np.degrees(turn(H_(allkey, 4), H_("none", 4))[q - 1]):+.1f}' for q in SPEC))
    say(f'CALL TURN (reading Garnet qubits turns their neighbours, line 3 deg): {both(vs)} | near minus far median |turn| {scout(C):+.2f} [{cis[0][0]:+.2f}, {cis[0][1]:+.2f}] seed2 [{cis[1][0]:+.2f}, {cis[1][1]:+.2f}]')

def body(C, say, nb):
    import score7_grow as S
    H_, power, vis = expect(C)
    say(f'spectators next to lit: {len(NEAR)}; readout visibility min {vis[ix(NEAR)].min():.2f}; coherence at N=0/4/6, median next to lit: '
        + ' '.join(f'{np.median(np.abs(H_("none", n))[ix(NEAR)]):.2f}' for n in (0, 4, 6)))
    draws = []
    for seed in (1, 2):
        g = np.random.default_rng(seed); draws.append([resample(C, g) for _ in range(nb)])
    ci = lambda f: [np.percentile([f(d) for d in D], [2.5, 97.5], axis=0) for D in draws]
    # ---- known-good, like for like
    far, rep = checks(C); cf = ci(lambda d: checks(d)[0])[0]; cr = ci(lambda d: checks(d)[1])[0]
    good = all(q[0] <= 3 and q[1] >= -3 for q in (cf, cr))
    say(f'KNOWN-GOOD far spectators, all-lit minus none: {far:+.2f} deg [{cf[0]:+.2f}, {cf[1]:+.2f}]; none2 minus none, near: {rep:+.2f} [{cr[0]:+.2f}, {cr[1]:+.2f}] -> {"PASS" if good else "FAIL (more than 3 deg)"}')
    H4 = turn(H_(allkey, 4), H_('none2', 4))[ix(TWO)]
    say('singles, turn at N=4 (deg): ' + '; '.join(f'{l} on {q}: {np.degrees(turn(H_(str(l), 4), H_("none", 4))[q - 1]):+.1f}' for l in LIT for q in SPEC if q in NEAR and l in LINKS[q]))
    say('all four lit, turn at N=4 on two-lit spectators (deg): ' + ' '.join(f'{q}: {np.degrees(t):+.1f}' for q, t in zip(TWO, H4)))
    # ---- ADD
    b, bmax, scale = additivity(C); cb = ci(lambda d: additivity(d)[0]); cm = ci(lambda d: additivity(d)[1]); sc = ci(lambda d: additivity(d)[2])
    readable = all(q[0] > 0 for q in sc)
    def vadd(i):
        lo, hi = cb[i]
        if lo >= .8 and hi <= 1.2 and hi < 9 and not (lo <= bmax <= hi) and not (lo <= .5 <= hi): return 'HIT'
        return 'MISS' if hi < .8 or lo > 1.2 else 'CANNOT_TELL'
    v = 'NOT DECIDED (known-good)' if not good else 'NOT_READABLE (singles turn inside the noise)' if not readable else both([vadd(0), vadd(1)])
    say(f'CALL ADD (the light adds up, N=4): {v} | observed/sum-of-singles b = {b:+.3f} [{cb[0][0]:+.3f}, {cb[0][1]:+.3f}] seed2 [{cb[1][0]:+.3f}, {cb[1][1]:+.3f}]; rivals: largest single {bmax:+.3f}, half-sum 0.500, nothing adds 0; line 0.8 to 1.2')
    # ---- S67-form (a)
    p = lambda s, n: power(s, n)[ix(NEAR)]
    floor = float(np.sqrt(np.mean([(.5 * np.log(max(p('none2', n).mean(), 1e-6) / max(p('none', n).mean(), 1e-6))) ** 2 for n in (4,)])))
    say(f'--- S67-form (a): all lit against the matched wait, scored by score7_grow (13b has no Garnet figure and is NOT called); repeat floor {max(floor, S.FLOOR_SD):.4f}')
    S.score('garnet', [dict(job=0, ids=list(range(len(NEAR))), zero=p('none', 0), pulse={n: p(allkey, n) for n in NS}, wait={n: p('none', n) for n in NS})], out=say, nb=min(nb, 2000), floor=max(floor, S.FLOOR_SD))
    # ---- S67-form (b)
    for N in (4, 6):
        pt = time_leg(C, N); cis = [{k: np.percentile([time_leg(d, N)[k] for d in D], [2.5, 97.5]) for k in pt} for D in draws]
        vs = []
        for c in cis:
            lo, hi = c['called']; riv = [c[k] for k in c if k != 'called']
            vs.append('MISS' if hi < .97 or lo > 1.03 else 'HIT' if lo >= .97 and hi <= 1.03 and all(r[1] < .97 or r[0] > 1.03 for r in riv) else 'CANNOT_TELL')
        say(f'CALL S67(b) N={N} (a readout costs what the matched wait costs): {both(vs) if good else "NOT DECIDED (known-good)"} | ' + '; '.join(f'{k} {pt[k]:.3f} [{cis[0][k][0]:.3f}, {cis[0][k][1]:.3f}]' for k in pt))

def energy_call(C, say, nb):
    draws = []
    for seed in (1, 2):
        g = np.random.default_rng(seed); draws.append([resample(C, g) for _ in range(nb)])
    e = energy(C); ce = [{n: {k: np.percentile([energy(d)[n][k] for d in D], [2.5, 97.5]) for k in e[n]} for n in (6, 8)} for D in draws]
    for n in (6, 8):
        vs = []
        for c in ce:
            lo, hi = c[n]['law r^N']; riv = [c[n][k] for k in c[n] if k != 'law r^N']
            vs.append('MISS' if hi < -.025 or lo > .025 else 'HIT' if lo >= -.025 and hi <= .025 and all(r[0] > 0 or r[1] < 0 for r in riv) else 'CANNOT_TELL')
        say(f'CALL ENERGY N={n} (P(1) from N <= 4): {both(vs)} | observed minus predicted, mean of 4 lit qubits: ' + '; '.join(f'{k} {e[n][k]:+.3f} [{ce[0][n][k][0]:+.3f}, {ce[0][n][k][1]:+.3f}]' for k in e[n]) + ' | line +-0.025')

# ------------------------------------------------------------------ plant
CAL = {1: (27, 11.5), 2: (30, 12), 3: (26, 13.4), 5: (40, 9.3), 9: (46, 11.3), 11: (52, 15.1), 13: (54, 20), 15: (59, 14.6), 18: (36, 11.5)}
T1LIT = {4: 27, 8: 21, 10: 13, 14: 43}
WORLDS = {'adds, law holds': {}, 'largest single only': {'add': 'max'}, 'half-sum': {'add': 'half'}, 'readout costs 2% each, adds': {'cost': .02}, 'one-off fee 8%, adds': {'fee': .08}, 'energy: no loss past 4': {'stop': 4}}

def fake(world, k_deg, tr, seed):
    """k_deg = turn per readout per link; tr = microseconds per readout round (NOT on Garnet's record: two values planted)"""
    g = np.random.default_rng(seed); w = WORLDS[world]; e01 = g.uniform(.005, .03, 20); e10 = g.uniform(.02, .08, 20)
    link = {(l, q): math.radians(k_deg) * g.uniform(.5, 1.5) * (1 if g.random() < .85 else -1) for q in LINKS for l in LINKS[q]}
    ph0 = g.uniform(-math.pi, math.pi, 20); rate = g.normal(0, .3, 20); C = {}
    def sample(p1):
        p = p1 * (1 - e10) + (1 - p1) * e01; return g.binomial(HALF, p, size=(2, 20))
    for t in plan():
        kind, s, N, h = t
        if kind == 'cal': C[tuple(t)] = sample(np.full(20, float(s))); continue
        lit = [] if s.startswith('none') else [int(x) for x in s.split('+')]
        if kind == 'energy':
            p1 = np.zeros(20)
            for l in lit: p1[l - 1] = math.exp(-min(N, w.get('stop', 99)) * (tr / T1LIT[l]))
            C[tuple(t)] = sample(p1); continue
        z = np.zeros(20, complex)
        for q in SPEC:
            t2 = CAL.get(q, (35, 10))[1]; a = .93 * math.exp(-N * tr / t2) * math.exp(g.normal(0, .0042))
            turns = [N * link[l, q] for l in lit if q in LINKS and l in LINKS[q]]
            if turns:
                mode = w.get('add')
                ph = max(turns, key=abs) if mode == 'max' else .5 * sum(turns) if mode == 'half' and len(turns) > 1 else sum(turns)
                a *= math.exp(-w.get('cost', 0) * N * len(turns)) * ((1 - w.get('fee', 0)) if N else 1)
            else: ph = 0
            z[q - 1] = a * np.exp(1j * (ph0[q - 1] + rate[q - 1] * N + ph))
        v = z.real if h == 'X' else -z.imag
        C[tuple(t)] = sample((1 - np.clip(v, -1, 1)) / 2)
    return C

def one(j):
    w, k, tr, seed = j; out = []; analyze(fake(w, k, tr, seed), out.append, nb=200)
    return [l for l in out if l.startswith('CALL') or l.startswith('KNOWN')]

GRID = ((0.0, 1.5), (0.3, 1.5), (1, 1.5), (2, 1.5), (4, 1.5), (2, 3.0))

# ------------------------------------------------------------------ hardware
