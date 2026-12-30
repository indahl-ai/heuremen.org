# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
"""score3_time.py: scores CALLS_3_TIME.md.   python3 score3_time.py known      synthetic worlds + one already-read run (ruler check). Opens NO called file.
                                             python3 score3_time.py open OPEN  the called data. Refused without the word OPEN, a matching hash file, or if a result exists."""
import sys, os, json, re, glob, hashlib, multiprocessing as mp, warnings
import numpy as np
from scipy.optimize import least_squares
warnings.filterwarnings('ignore')
HERE = os.path.dirname(os.path.abspath(__file__)); H = os.path.expanduser('~/repo/')
P = H + 'parallax/out/qubit_fifth_run/data/fire/'; READS = H + 'parallax/out/qubit_fifth_run/data/reads/'
ALTS = {'call (pulse = wait)': 1.0, 'light costs no time': 0.0, 'pulse costs double': 2.0, 'pulse costs half': 0.5}
CALL = 'call (pulse = wait)'; BAND = 0.03; NB = 2000; SEEDS = (1, 2); PAINT = ['0', 'H', '1']

def power(px, py):
    None
    h = px.mean(0) - 1j * py.mean(0)
    return np.abs(h) ** 2 - (px.var(0) / len(px) + py.var(0) / len(py)), np.abs(h)

def model(t, A, tau, b): return A * np.exp(-(np.maximum(t, 0) / tau) ** b)

def fit_run(run, ids, skip=None):
    free = run['t0'] is None
    s0 = 1.0 if free else np.mean(run['t0'][ids])
    fit = [f for f in run['fit'] if not (run.get('loo') and skip is not None and abs(f[0] - skip) < 1e-6)]
    t = np.array([f[0] for f in fit], float)
    y = np.array([np.sqrt(max(np.mean(f[1][ids]) / s0, 1e-5)) for f in fit])
    if free:
        r = least_squares(lambda q: model(t, q[0], q[1], q[2]) - y, [max(y[0], .1), 60, 1.1], bounds=([.02, 5, .4], [1.5, 3000, 3]), x_scale=[.5, 50, 1])
        return r.x[0], r.x[1], r.x[2], s0
    r = least_squares(lambda q: model(t, 1.0, q[0], q[1]) - y, [60, 1.1], bounds=([5, .4], [3000, 3]), x_scale=[50, 1])
    return 1.0, r.x[0], r.x[1], s0

def stats(runs, ids, N):
    None
    out = {a: [] for a in ALTS}; extra = {'pulse/matched wait': [], 'time factor k': [], 'predicted': []}; kg = {}
    for run in runs:
        base = ids[np.isin(ids, run['W'])]
        if len(base) < 5: continue
        for label, n, p, excl in run['pulses']:
            if n != N: continue
            sub = base[~np.isin(base, excl)] if len(excl) else base
            if len(sub) < 5: continue
            A, tau, b, s0 = fit_run(run, sub, n * run['L'])
            extra['predicted'].append(model(n * run['L'], A, tau, b))
            amp = np.sqrt(max(np.mean(p[sub]) / s0, 0))
            for a, k in ALTS.items(): out[a].append(amp / model(k * N * run['L'], A, tau, b))
            x = np.clip(amp / A, 1e-4, .9999); extra['time factor k'].append(tau * (-np.log(x)) ** (1 / b) / (N * run['L']))
            for lab2, n2, t2, p2 in run['waits']:
                if n2 == N and lab2 == label.split('L')[0]:
                    d = np.sqrt(max(np.mean(p2[sub]) / s0, 1e-6)); extra['pulse/matched wait'].append(amp / d)
        for lab, n, t, p in run['waits']:
            A, tau, b, s0 = fit_run(run, base, t)
            pr = model(t, A, tau, b)
            if pr >= .3: kg.setdefault((lab, n), []).append(np.sqrt(max(np.mean(p[base]) / s0, 0)) / pr)
    m = lambda v: float(np.mean(v)) if len(v) else np.nan
    return {a: m(v) for a, v in out.items()}, {a: m(v) for a, v in extra.items()}, {k: m(v) for k, v in kg.items()}

def known_good(runs, ids, kg_labels, primary):
    None
    stripped = [dict(r, pulses=[]) for r in runs]
    _, _, kg = stats(stripped, ids, primary)
    v = {k: x for k, x in kg.items() if k[0] in kg_labels}
    at = [x for (lab, n), x in v.items() if n == primary]
    ok = bool(at) and all(abs(x - 1) <= BAND for x in at) and abs(np.median(list(v.values())) - 1) <= BAND
    return ok, kg

def outcome(cis, band=BAND):
    lo, hi = 1 - band, 1 + band
    inside = lambda c: c[0] >= lo and c[1] <= hi; wholly_out = lambda c: c[1] < lo or c[0] > hi
    if inside(cis[CALL]) and all(wholly_out(cis[a]) for a in ALTS if a != CALL): return 'HIT'
    if wholly_out(cis[CALL]): return 'MISS'
    return 'CANNOT_TELL'

def judge(runs, kg_labels, primary, N, nb=NB, seeds=SEEDS):
    ids = np.array(sorted(set().union(*[set(r['W'].tolist()) for r in runs])))
    kgok, kg = known_good(runs, ids, kg_labels, primary)
    point, extra, _ = stats(runs, ids, N)
    res = []; strip = [dict(r, waits=[]) for r in runs]
    for sd in seeds:
        g = np.random.default_rng(sd); D = {a: [] for a in ALTS}
        for _ in range(nb):
            s, _, _ = stats(strip, ids[g.integers(0, len(ids), len(ids))], N)
            for a in ALTS: D[a].append(s[a])
        cis = {a: ci(D[a]) for a in ALTS}
        res.append((outcome(cis), cis))
    v = res[0][0] if all(r[0] == res[0][0] for r in res) else 'CANNOT_TELL'
    per, matched = [], None
    if N == primary:
        if len(runs) > 1:
            for r in runs:
                g = np.random.default_rng(seeds[0])
                per.append(ci([stats([dict(r, waits=[])], ids[g.integers(0, len(ids), len(ids))], N)[0][CALL] for _ in range(nb)]))
            if max(c[0] for c in per) > min(c[1] for c in per): v = 'CANNOT_TELL'
        g = np.random.default_rng(seeds[0])
        matched = ci([stats(runs, ids[g.integers(0, len(ids), len(ids))], N)[1]['pulse/matched wait'] for _ in range(nb)])
    if not kgok: v = 'NOT DECIDED (known-good failed)'
    return dict(verdict=v, n=len(ids), point=point, extra=extra, cis=res[0][1], cis2=res[-1][1], kg=kg, kgok=kgok, per=per, matched=matched)

def ci(v): return [float(np.nanpercentile(v, q)) for q in (2.5, 97.5)]

def reading(c):
    None
    lo, hi = 1 - BAND, 1 + BAND
    if c[0] > hi: return 'ABOVE'
    if c[1] < lo: return 'BELOW'
    if c[0] >= lo and c[1] <= hi: return 'CONSISTENT'
    return 'CANNOT_TELL ' + ('TOO_WIDE_TO_RESOLVE' if c[1] - c[0] > 2 * BAND else 'STRADDLES_EDGE')

def show(title, x, N, out=print):
    out(f"{title} N={N}: {x['verdict']} | spectators {x['n']} | known-good {'PASS' if x['kgok'] else 'FAIL'} "
        + ' '.join(f"{l}{n}={v:.3f}" for (l, n), v in sorted(x['kg'].items())))
    for a in ALTS:
        c, c2 = x['cis'][a], x['cis2'][a]
        where = 'inside' if c[0] >= 1 - BAND and c[1] <= 1 + BAND else 'OUTSIDE' if c[1] < 1 - BAND or c[0] > 1 + BAND else 'straddles'
        out(f"     {a:22s} seen/predicted {x['point'][a]:.3f} [{c[0]:.3f}, {c[1]:.3f}] seed2 [{c2[0]:.3f}, {c2[1]:.3f}] {where}")
    out(f"     call reading against [{1-BAND:.2f}, {1+BAND:.2f}]: {reading(x['cis'][CALL])}")
    out(f"     no call verdict on these: pulse/matched wait {x['extra']['pulse/matched wait']:.3f}" + (f" [{x['matched'][0]:.3f}, {x['matched'][1]:.3f}] {reading(x['matched'])}" if x['matched'] else '')
        + f", time factor k {x['extra']['time factor k']:.2f}, predicted coherence {x['extra']['predicted']:.2f}" + ('  NEAR THE FLOOR, not a reading' if x['extra']['predicted'] < .2 else ''))
    if x['per']:
        apart = max(c[0] for c in x['per']) > min(c[1] for c in x['per'])
        out('     per run: ' + ' '.join(f"[{c[0]:.3f}, {c[1]:.3f}]" for c in x['per']) + ('  RUNS DISAGREE, not combined' if apart else '  overlap, combined with equal weight'))

def fire_run(chip, run, which):
    z = np.load(f'{P}{chip}/run{run}_results.npz'); meta = json.load(open(f'{P}{chip}/run{run}_meta.json'))
    A = {}
    for k in z.files:
        b, reg = k.split('__'); i = int(reg[1:])
        if b not in A or i > A[b][0]: A[b] = (i, k)
    waits_us = {}
    for c in meta['circuits']:
        w = c.get('pre_waits_realized_us', c['pre_waits_us']); w = json.loads(w) if isinstance(w, str) else w
        waits_us[c['key']] = float(sum(w))
    f0, f1 = z[A['F0'][1]], z[A['F1'][1]]; c0 = f0.mean(0); d = f1.mean(0) - c0
    sep = np.abs(d) / np.sqrt((np.abs(f0 - c0) ** 2).mean(0) / 2)
    def arm(a):
        px, py = [2 * np.real((z[A[f'{a}|{s}'][1]] - c0) * np.conj(d)) / np.abs(d) ** 2 - 1 for s in ('X', 'Y')]
        return power(px, py)
    RO = json.load(open(READS + ('lookwide_roles_reach_ibm_pittsburgh.json' if which == 'A' else 'lookwide_roles_wirepaint_ibm_kingston.json')))
    wof = {int(k): v for k, v in RO['witness_of'].items()}
    lit = set(sum(RO['source_sets'], [])) if which == 'A' else set(RO['far'])
    p0, h0 = arm('T0')
    W = np.array([w for w in sorted(wof) if w not in lit and h0[w] > .15 and sep[w] > 3 and sep[wof[w]] > 3])
    drops = f"witnesses {len(wof)}, dropped lit {sum(w in lit for w in wof)}, dropped by T0/separation gate {sum(w not in lit for w in wof) - len(W)}, kept {len(W)}"
    Ts = (10, 20, 30) if which == 'A' else (10, 20, 30, 60)
    r = dict(drops=drops, nq=len(c0), W=W, t0=p0, L=2.18, fit=[(waits_us[f'T{t}|X'], arm(f'T{t}')[0]) for t in Ts], waits=[], pulses=[])
    if which == 'A':
        for k in (1, 2, 4):
            pd = arm(f'D{k}')[0]; r['waits'].append(('D', k, waits_us[f'D{k}|X'], pd))
            for s in ('S0', 'S1'):
                r['waits'].append((s, k, waits_us[f'D{k}|X'], pd)); r['pulses'].append((f'{s}L', k, arm(f'{s}L{k}')[0], []))
    else:
        nb = {}
        for a, b in RO['edges']: nb.setdefault(a, set()).add(b); nb.setdefault(b, set()).add(a)
        fo = {int(k): v for k, v in RO['flower_of'].items()}
        for rot in range(3):
            excl = [w for w in wof if any(f in lit and PAINT[(fo[f] + rot) % 3] == 'H' for f in nb.get(w, ()))]
            for k in (1, 2, 4):
                r['waits'].append((f'P{rot}', k, waits_us[f'P{rot}D{k}|X'], arm(f'P{rot}D{k}')[0]))
                r['pulses'].append((f'P{rot}L', k, arm(f'P{rot}L{k}')[0], excl))
        for k in (1, 2, 4): r['waits'].append(('D', k, waits_us[f'D0{k}|X'], arm(f'D0{k}')[0]))
        r['drops'] += '; dropped per rotation for a half-way lit neighbour: ' + ','.join(str(int(np.isin(W, e).sum())) for _, n, _, e in r['pulses'] if n == 1)
    return r

def bits(arr, n): return np.unpackbits(np.asarray(arr, np.uint8), axis=1, bitorder='big')[:, ::-1][:, :n].astype(float)

def run_C():
    D = H + 'the_show/runs/2026-11-04-marrakesh-121/'; J = json.load(open(D + 'job_121.json')); z = np.load(D + 'raw_121.npz')
    S = json.load(open(H + 'the_show/runs/2026-10-31-keystone/committed_kicks_ibm_marrakesh.json'))['S']; n = len(S)
    idx = {(a, s, int(N)): i for i, (a, s, N) in enumerate(J['keys'])}
    arm = lambda a, N: power(1 - 2 * bits(z[f"fin_{idx[a, 'X', N]}"], n), 1 - 2 * bits(z[f"fin_{idx[a, 'Y', N]}"], n))
    Ns = sorted({k[2] for k in idx}); L = 671 * .004; p1, h1 = arm('D', Ns[0])
    W = np.array([i for i in range(n) if h1[i] > .15])
    r = dict(drops=f"spectators {n}, dropped by D(N=1) gate {n - len(W)}, kept {len(W)}", loo=True, nq=n, W=W, t0=None, L=L, fit=[], waits=[], pulses=[])
    for N in Ns:
        pd = arm('D', N)[0]; r['fit'].append((N * L, pd)); r['waits'].append(('D', N, N * L, pd)); r['waits'].append(('M', N, N * L, pd))
        r['pulses'].append(('ML', N, arm('M', N)[0], []))
    return r

def run_E(chip):
    D = H + 'arxiv_one_readout/deciding_runs/'; J = json.load(open(f'{D}job_count_ibm_{chip}.json')); z = np.load(f'{D}raw_count_ibm_{chip}.npz')
    n = len(J['info']['S']); L = {'fez': 415, 'kingston': 545, 'marrakesh': 671}[chip] * .004
    def arm(mode, N):
        v = [np.concatenate([1 - 2 * bits(z[f'fin_{i}'], n) for i, m in enumerate(J['meta']) if m['mode'] == mode and m['N'] == N and m['setting'] == s]) for s in ('XX', 'YY')]
        return power(*v)
    Ns = sorted({m['N'] for m in J['meta'] if m['N'] > 0}); p0, h0 = arm('D', 0)
    W = np.array([i for i in range(n) if h0[i] > .15])
    r = dict(drops=f"spectators {n}, dropped by D(N=0) gate {n - len(W)}, kept {len(W)}", loo=True, nq=n, W=W, t0=p0, L=L, fit=[], waits=[], pulses=[])
    for N in Ns:
        pd = arm('D', N)[0]; r['fit'].append((N * L, pd)); r['waits'].append(('D', N, N * L, pd)); r['waits'].append(('M', N, N * L, pd))
        r['pulses'].append(('ML', N, arm('M', N)[0], []))
    return r

SETS = [
    ('A pittsburgh 1271-1273', lambda: [fire_run('ibm_pittsburgh', r, 'A') for r in (1271, 1272, 1273)], ('D',), 4, (4, 1, 2), True),
    ('B kingston 1211-1213', lambda: [fire_run('ibm_kingston', r, 'B') for r in (1211, 1212, 1213)], ('D',), 4, (4, 1, 2), True),
    ('C marrakesh 121 (viewed)', lambda: [run_C()], ('D',), 12, (12, 1, 4, 8, 13, 16, 20, 24), False),
    ('E count fez (viewed)', lambda: [run_E('fez')], ('D',), 9, (9, 1, 3, 27, 54, 81), False),
    ('E count kingston (viewed)', lambda: [run_E('kingston')], ('D',), 9, (9, 1, 3, 27, 54, 81), False),
    ('E count marrakesh (viewed)', lambda: [run_E('marrakesh')], ('D',), 9, (9, 1, 3, 27, 54, 81), False)]

def synth_arm(g, a, shots, iq):
    phi = g.uniform(0, 2 * np.pi, len(a)); out = []
    for m in (a * np.cos(phi), -a * np.sin(phi)):
        s = (g.random((shots, len(a))) < (1 + m) / 2).astype(float)
        if iq: s = s + g.normal(0, .15, s.shape)
        out.append(2 * s - 1)
    return power(*out)

def synth(g, design, k, tau_med, mult=1.0):
    nq, shots, L, nrun, Tfit, Ns, has0, lay, iq = design
    tau = tau_med * np.exp(g.normal(0, .5, nq)); a0 = g.uniform(.4, .9, nq); am = lambda t: a0 * np.exp(-(t / tau) ** 1.2)
    runs = []
    for _ in range(nrun):
        arm = lambda t: synth_arm(g, am(t), shots, iq)[0]
        r = dict(nq=nq, W=np.arange(nq), t0=arm(0) if has0 else None, L=L, fit=[], waits=[], pulses=[])
        r['fit'] = [(t, arm(t)) for t in (Tfit or [n * L for n in Ns])]
        for n in Ns:
            pd = arm(n * L) if Tfit else r['fit'][Ns.index(n)][1]
            r['waits'].append(('D', n, n * L, pd))
            for j in range(lay):
                r['waits'].append((f'S{j}', n, n * L, pd)); r['pulses'].append((f'S{j}L', n, synth_arm(g, mult * am(k * n * L), shots, iq)[0], []))
        runs.append(r)
    return runs

DESIGNS = {
    'A': ((70, 400, 2.18, 3, (10, 20, 30), [1, 2, 4], True, 2, True), 4),
    'B': ((40, 400, 2.18, 3, (10, 20, 30, 60), [1, 2, 4], True, 3, True), 4),
    'C': ((100, 8000, 2.684, 1, None, [1, 4, 8, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24], False, 1, False), 12),
    'E': ((100, 2000, 2.18, 1, None, [1, 3, 9, 27, 54, 81], True, 1, False), 9)}
WORLDS = {'law true': (1.0, 1.0), 'light costs no time': (0.0, 1.0), 'pulse costs double': (2.0, 1.0), 'pulse costs half': (0.5, 1.0),
          'neither: 1.25x': (1.25, 1.0), 'one-off 7% fee': (1.0, 0.93), 'law + 2% extra': (1.0, 0.98)}
WRONG = ('light costs no time', 'pulse costs double', 'pulse costs half', 'neither: 1.25x', 'one-off 7% fee')

def one_world(a):
    name, world, tau, i = a; design, primary = DESIGNS[name]; g = np.random.default_rng([ord(name), int(tau), i, list(WORLDS).index(world)])
    x = judge(synth(g, design, WORLDS[world][0], tau, WORLDS[world][1]), ('D',), primary, primary, nb=300, seeds=(1,))
    cc = x['cis'][CALL]
    return x['verdict'], x['point'][CALL], (cc[1] - cc[0]) / 2

def known():
    sys.path.insert(0, H + 'checks/reads_seat/look_up_jumps')
    ref = [x for x in json.load(open(H + 'checks/reads_seat/look_up_jumps/turn_equation_rows.json')) if x['chip'] == 'fez' and str(x['run']) == '901'][0]
    z = np.load(P + 'ibm_fez/run901_results.npz'); A = {}
    for k in z.files:
        b, reg = k.split('__'); i = int(reg[1:])
        if b not in A or i > A[b][0]: A[b] = (i, k)
    c0 = z[A['F0'][1]].mean(0); d = z[A['F1'][1]].mean(0) - c0
    arm = lambda a: power(*[2 * np.real((z[A[f'{a}|{s}'][1]] - c0) * np.conj(d)) / np.abs(d) ** 2 - 1 for s in ('X', 'Y')])[0]
    W = np.array(ref['turn']['W']); Ts = [t for t in (10, 20, 30, 60, 120) if f'T{t}|X' in A]
    r = dict(t0=arm('T0'), fit=[(t, arm(f'T{t}')) for t in Ts]); _, tau, b, _ = fit_run(r, W)
    print(f"RULER on fez 901 (read before): tau {tau:.2f} b {b:.3f}; turn_equation_rows.json tau {ref['time']['tau']:.2f} b {ref['time']['b']:.3f}")
    print('PLANTED worlds, synthetic shots only, 20 worlds each, 300 bootstrap draws, verdict at the primary N (tau = median spectator clock, us)')
    tally = {}
    with mp.Pool(8) as pool:
        for name in DESIGNS:
            for tau in (80, 40):
                for world in WORLDS:
                    R = pool.map(one_world, [(name, world, tau, i) for i in range(20)])
                    v = [x[0] for x in R]; c = {o: v.count(o) for o in ('HIT', 'MISS', 'CANNOT_TELL', 'NOT DECIDED (known-good failed)')}
                    if world in WRONG:
                        for o, k in c.items(): tally[o] = tally.get(o, 0) + k
                    print(f"  {name} tau {tau:3d} {world:22s} HIT {c['HIT']:2d} MISS {c['MISS']:2d} CANNOT_TELL {c['CANNOT_TELL']:2d} NOT_DECIDED {c['NOT DECIDED (known-good failed)']:2d}"
                          f" | median call ratio {np.median([x[1] for x in R]):.3f}, median 95% half-width {np.median([x[2] for x in R]):.3f}", flush=True)
    print(f"TALLY, every wrong-law world ({', '.join(WRONG)}): {tally} of {sum(tally.values())}")

def sha(f): return hashlib.sha256(open(os.path.join(HERE, f), 'rb').read()).hexdigest()

def open_called():
    res = os.path.join(HERE, 'RESULT_3_TIME.txt')
    want = dict(l.split()[::-1] for l in open(os.path.join(HERE, 'HASHES_3_TIME.txt')) if len(l.split()) == 2)
    for f in ('CALLS_3_TIME.md', 'score3_time.py'):
        if want.get(f) != sha(f): sys.exit(f'REFUSED: {f} does not match its hash')
    with open(res, 'x') as out:
        def say(s): print(s); out.write(s + '\n'); out.flush()
        say(f"CALLS {sha('CALLS_3_TIME.md')}\nscorer {sha('score3_time.py')}")
        for name, load, kgl, primary, Ns, blind in SETS:
            say(f"\n=== {name} | {'BLIND' if blind else 'VIEWED BEFORE (coherence seen, never fitted)'} | primary N={primary}")
            try:
                runs = load()
                for i, r in enumerate(runs): say(f"gate, run {i + 1}: {r['drops']}")
                for N in Ns:
                    show(('VERDICT ' if N == primary else 'also    ') + name, judge(runs, kgl, primary, N), N, say)
            except Exception as e:
                say(f'NOT RUN: {type(e).__name__}: {str(e)[:200]}')

if __name__ == '__main__':
    if sys.argv[1:] == ['known']: known()
    elif sys.argv[1:] == ['open', 'OPEN']: open_called()
    else: sys.exit(__doc__)
