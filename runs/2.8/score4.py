# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
"""score4.py: CALLS_4_TIME.md.   python3 score4.py known      synthetic only, opens no data.    python3 score4.py open OPEN   write-once."""
import sys, os, json, hashlib, warnings, multiprocessing as mp
import numpy as np
warnings.filterwarnings('ignore')
HERE = os.path.dirname(os.path.abspath(__file__)); H = os.path.expanduser('~/repo/')
sys.path.insert(0, os.path.join(HERE, '..', 'clock')); sys.dont_write_bytecode = True
import score3_time as s3
P = H + 'parallax/out/qubit_fifth_run/data/fire/'; READS = H + 'parallax/out/qubit_fifth_run/data/reads/'
RESET, X, MEAS = 2.212, 0.032, 2.180
L = {'R0': RESET + MEAS, 'R1': RESET + X + MEAS}
NS = (9, 1, 2, 3, 4, 6, 12, 16); PRIMARY = 9; FIT = (10, 20, 30, 60, 120); KG = (20, 30, 60); BAND = 0.03; NB = 2000; SEEDS = (1, 2)
CALL = 'call (all elapsed time counts)'
SETS = [(f'{c} {a}', c, runs, a) for c, runs in (('pittsburgh', (1061, 1062, 1063)), ('kingston', (1071, 1072, 1073))) for a in ('R0', 'R1')]

def alts(arm): return {CALL: 1.0, 'reset time is free': MEAS / L[arm], 'light costs no time': 0.0, 'pulse costs double': 2.0}

def load(chip, run, arm):
    z = np.load(f'{P}ibm_{chip}/run{run}_results.npz'); meta = json.load(open(f'{P}ibm_{chip}/run{run}_meta.json'))
    def last(a): return z[max([k for k in z.files if k.startswith(a + '__')], key=lambda k: int(k.split('__L')[1]))]
    def us(t):
        c = next(c for c in meta['circuits'] if c['key'] == f'T{t}|X'); w = c.get('pre_waits_realized_us') or c['pre_waits_us']
        return float(sum(json.loads(w) if isinstance(w, str) else w))
    f0, f1 = last('F0'), last('F1'); c0 = f0.mean(0); d = f1.mean(0) - c0; sep = np.abs(d) / np.sqrt((np.abs(f0 - c0) ** 2).mean(0) / 2)
    def ruler(a): return s3.power(*[2 * np.real((last(f'{a}|{h}') - c0) * np.conj(d)) / np.abs(d) ** 2 - 1 for h in 'XY'])
    RO = json.load(open(f'{READS}lookwide_roles_relight_ibm_{chip}.json')); wof = {int(k): v for k, v in RO['witness_of'].items()}
    lit = set(RO['far']); p0, h0 = ruler('T0')
    W = np.array([w for w in sorted(wof) if w not in lit and h0[w] > .15 and sep[w] > 3 and sep[wof[w]] > 3])
    drops = f'witnesses {len(wof)}, lit {sum(w in lit for w in wof)}, dropped by T0/separation gate {len(wof) - sum(w in lit for w in wof) - len(W)}, kept {len(W)}'
    return dict(W=W, t0=p0, drops=drops, waits={t: (us(t), ruler(f'T{t}')[0]) for t in FIT}, pulses={n: ruler(f'{arm}{n}')[0] for n in NS})

def ratios(runs, ids, arm, N):
    None
    out = {a: [] for a in alts(arm)}; pred = []
    for r in runs:
        sub = ids[np.isin(ids, r['W'])]
        if len(sub) < 5: continue
        A, tau, b, s0 = s3.fit_run(dict(t0=r['t0'], fit=list(r['waits'].values())), sub)
        amp = np.sqrt(max(np.mean(r['pulses'][N][sub]) / s0, 0)); pred.append(s3.model(N * L[arm], A, tau, b))
        for a, k in alts(arm).items(): out[a].append(amp / s3.model(k * N * L[arm], A, tau, b))
    return {a: float(np.mean(v)) for a, v in out.items()}, float(np.mean(pred))

def known_good(runs, ids):
    None
    out = {}
    for t in KG:
        v = []
        for r in runs:
            sub = ids[np.isin(ids, r['W'])]
            A, tau, b, s0 = s3.fit_run(dict(t0=r['t0'], fit=[x for k, x in r['waits'].items() if k != t]), sub)
            us, p = r['waits'][t]; pr = s3.model(us, A, tau, b)
            if pr >= .3: v.append(np.sqrt(max(np.mean(p[sub]) / s0, 0)) / pr)
        if v: out[t] = float(np.mean(v))
    x = list(out.values())
    return len(x) >= 2 and abs(np.median(x) - 1) <= BAND and all(abs(q - 1) <= 2 * BAND for q in x), out

def outcome(cis):
    lo, hi = 1 - BAND, 1 + BAND; out = lambda c: c[1] < lo or c[0] > hi
    if out(cis[CALL]): return 'MISS'
    inside = cis[CALL][0] >= lo and cis[CALL][1] <= hi
    return 'HIT' if inside and all(out(cis[a]) for a in cis if a != CALL) else 'CANNOT_TELL'

def judge(runs, arm, N, nb=NB, seeds=SEEDS):
    ids = np.array(sorted(set().union(*[set(r['W'].tolist()) for r in runs])))
    kgok, kg = known_good(runs, ids); point, pred = ratios(runs, ids, arm, N); res = []
    for sd in seeds:
        g = np.random.default_rng(sd); D = [ratios(runs, ids[g.integers(0, len(ids), len(ids))], arm, N)[0] for _ in range(nb)]
        cis = {a: s3.ci([x[a] for x in D]) for a in point}; res.append((outcome(cis), cis))
    v = res[0][0] if all(r[0] == res[0][0] for r in res) else 'CANNOT_TELL'
    per = []
    for r in runs:
        g = np.random.default_rng(seeds[0]); per.append(s3.ci([ratios([r], ids[g.integers(0, len(ids), len(ids))], arm, N)[0][CALL] for _ in range(nb)]))
    apart = max(c[0] for c in per) > min(c[1] for c in per)
    if apart: v = 'CANNOT_TELL'
    if not kgok: v = 'NOT DECIDED (known-good failed)'
    return dict(verdict=v, n=len(ids), point=point, pred=pred, cis=res[0][1], cis2=res[-1][1], kg=kg, kgok=kgok, per=per, apart=apart)

def show(name, N, x, say):
    say(f"{'VERDICT' if N in (6, PRIMARY) else 'also   '} {name} N={N}: {x['verdict']} | spectators {x['n']} | known-good {'PASS' if x['kgok'] else 'FAIL'} "
        + ' '.join(f'T{t}={v:.3f}' for t, v in x['kg'].items()) + f" | predicted coherence {x['pred']:.2f}" + ('  NEAR THE FLOOR, not a reading' if x['pred'] < .2 else ''))
    for a, c in x['cis'].items():
        c2 = x['cis2'][a]; where = 'inside' if c[0] >= 1 - BAND and c[1] <= 1 + BAND else 'OUTSIDE' if c[1] < 1 - BAND or c[0] > 1 + BAND else 'straddles'
        say(f"     {a:32s} seen/predicted {x['point'][a]:.3f} [{c[0]:.3f}, {c[1]:.3f}] seed2 [{c2[0]:.3f}, {c2[1]:.3f}] {where}")
    say(f"     call reading: {s3.reading(x['cis'][CALL])} | per run " + ' '.join(f'[{c[0]:.3f}, {c[1]:.3f}]' for c in x['per']) + ('  RUNS DISAGREE, not combined' if x['apart'] else '  overlap'))

WORLDS = {'law true': (1.0, 1.0), 'reset time is free': (MEAS / L['R0'], 1.0), 'light costs no time': (0.0, 1.0), 'pulse costs double': (2.0, 1.0),
          'neither: 1.25x': (1.25, 1.0), 'one-off 7% fee': (1.0, 0.93), 'law + 2% extra': (1.0, 0.98)}
WRONG = ('reset time is free', 'light costs no time', 'pulse costs double', 'neither: 1.25x', 'one-off 7% fee')

def synth(g, k, tau_med, mult, nq=60, shots=400):
    tau = tau_med * np.exp(g.normal(0, .5, nq)); a0 = g.uniform(.4, .9, nq); am = lambda t: a0 * np.exp(-(t / tau) ** 1.2)
    arm = lambda a: s3.synth_arm(g, a, shots, True)[0]
    return [dict(W=np.arange(nq), t0=arm(am(0)), waits={t: (t, arm(am(t))) for t in FIT},
                 pulses={n: arm((mult if n else 1) * am(k * n * L['R0'])) for n in NS}) for _ in range(3)]

def one(a):
    world, tau, N, i = a; g = np.random.default_rng([int(tau), i, list(WORLDS).index(world)])
    k, mult = WORLDS[world]; x = judge(synth(g, k, tau, mult), 'R0', N, nb=300, seeds=(1,))
    return x['verdict']

def known():
    print('PLANTED worlds, synthetic shots only (60 spectators, 400 shots, 3 runs), 20 worlds each, 300 draws (tau = median spectator clock, us)')
    tally = {}; O = ('HIT', 'MISS', 'CANNOT_TELL', 'NOT DECIDED (known-good failed)')
    with mp.Pool(8) as pool:
        for tau, N in ((80, 6), (80, 9), (60, 6), (60, 9), (40, 6), (40, 9)):
            for world in WORLDS:
                v = pool.map(one, [(world, tau, N, i) for i in range(20)]); c = {o: v.count(o) for o in O}
                if world in WRONG:
                    for o in O: tally[o] = tally.get(o, 0) + c[o]
                print(f"  tau {tau} N={N} {world:22s} HIT {c[O[0]]:2d} MISS {c[O[1]]:2d} CANNOT_TELL {c[O[2]]:2d} NOT_DECIDED {c[O[3]]:2d}", flush=True)
    print(f'TALLY, every wrong-law world at N=6 and N=9: {tally} of {sum(tally.values())}')

def sha(f): return hashlib.sha256(open(os.path.join(HERE, f), 'rb').read()).hexdigest()

def job(a):
    i, N = a; name, chip, runs, arm = SETS[i]
    R = [load(chip, r, arm) for r in runs]
    lines = []; show(name, N, judge(R, arm, N), lines.append)
    return [r['drops'] for r in R], lines

def open_called():
    want = dict(l.split()[::-1] for l in open(os.path.join(HERE, 'HASHES_4_TIME.txt')) if len(l.split()) == 2)
    for f in ('CALLS_4_TIME.md', 'score4.py'):
        if want.get(f) != sha(f): sys.exit(f'REFUSED: {f} does not match its hash')
    with open(os.path.join(HERE, 'RESULT_4_TIME.txt'), 'x') as out, mp.Pool(8) as pool:
        def say(s): print(s); out.write(s + '\n'); out.flush()
        say(f"CALLS {sha('CALLS_4_TIME.md')}\nscorer {sha('score4.py')}")
        res = pool.map(job, [(i, N) for i in range(len(SETS)) for N in NS])
        for i, (name, *_) in enumerate(SETS):
            say(f'\n=== {name} | called at N=6 and N={PRIMARY}')
            for j, d in enumerate(res[i * len(NS)][0]): say(f'gate, run {j + 1}: {d}')
            for j in range(len(NS)):
                for line in res[i * len(NS) + j][1]: say(line)

if __name__ == '__main__':
    if sys.argv[1:] == ['known']: known()
    elif sys.argv[1:] == ['open', 'OPEN']: open_called()
    else: sys.exit(__doc__)
