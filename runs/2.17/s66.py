# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
"""s66.py: CALLS_S66.md.   python3 s66.py known   synthetic only.    python3 s66.py open OPEN   reads ONLY F0, F1, T*, A1, A2, A4, A8 of kingston 1171-1173."""
import sys, os, json, hashlib, warnings
import numpy as np
from scipy.optimize import least_squares, brentq
warnings.filterwarnings('ignore')
HERE = os.path.dirname(os.path.abspath(__file__)); H = os.path.expanduser('~/repo/')
P = H + 'parallax/out/qubit_fifth_run/data/fire/ibm_kingston/'
RUNS = (1171, 1172, 1173); WAITS = (10, 20, 30, 60, 120); PULSES = (1, 2, 4, 8); L = 2.18; NB = 2000
MEASURED = (26.7, 23.7, 29.3)

def solve(tau, b, d, r0, k):
    g = lambda N: np.exp(-(k * N * L / tau) ** b) - (1 - (1 - r0) * (1 - d) ** N)
    return brentq(g, 1e-6, 2000) if g(2000) < 0 else np.nan

def fits(wt, V, R):
    None
    f = least_squares(lambda q: np.exp(-(wt / q[0]) ** q[1]) - V, [80, 1.0], bounds=([5, .3], [3000, 3]), x_scale=[50, 1]).x
    n = np.array(PULSES, float)
    d = least_squares(lambda q: 1 - (1 - q[0]) ** n - R, [.02], bounds=([0], [.5])).x[0]
    q = least_squares(lambda q: 1 - (1 - q[0]) * (1 - q[1]) ** n - R, [.02, .02], bounds=([0, -.1], [.5, .3])).x
    return f[0], f[1], d, q

def call(runs):
    None
    nc = runs[0]['V'].shape[1]; nq = runs[0]['R'].shape[1]; wt = np.mean([r['wt'] for r in runs], axis=0)
    def one(ci, qi):
        V = np.median([np.nanmedian(r['V'][:, ci], axis=1) for r in runs], axis=0)
        R = np.median([np.nanmedian(r['R'][:, qi], axis=1) for r in runs], axis=0)
        tau, b, d, q = fits(wt, V, R)
        out = {'N* (call)': solve(tau, b, d, 0, 1), 'N* offset form': solve(tau, b, q[1], q[0], 1),
               'N* if pulse costs double': solve(tau, b, d, 0, 2), 'N* if pulse costs half': solve(tau, b, d, 0, .5)}
        return out, (tau, b, d, q)
    point, par = one(np.arange(nc), np.arange(nq))
    iv = {}
    for seed in (1, 2):
        g = np.random.default_rng(seed); D = [one(g.integers(0, nc, nc), g.integers(0, nq, nq))[0] for _ in range(NB)]
        for k in point:
            v = np.array([x[k] for x in D]); iv.setdefault(k, []).append((np.nanpercentile(v, 2.5), np.nanpercentile(v, 97.5), int(np.isnan(v).sum())))
    return point, iv, par

ALT = ('N* if pulse costs double', 'N* if pulse costs half')

def outcome(point, ivs):
    None
    a, b = MEASURED[1], MEASURED[2]; out = lambda c: c[0] > b or c[1] < a
    if out(ivs['N* (call)']): return 'MISS'
    return 'HIT' if a <= point['N* (call)'] <= b and all(out(ivs[k]) for k in ALT) else 'CANNOT_TELL'

def verdict(point, iv):
    o = [outcome(point, {k: v[s] for k, v in iv.items()}) for s in (0, 1)]
    return o[0] if o[0] == o[1] else 'CANNOT_TELL'

def show(point, iv, par, say):
    tau, b, d, q = par
    say(f'from waits: tau {tau:.2f} us, b {b:.3f}. from pulses 1-8: d {d:.4f} per pulse (offset form r0 {q[0]:.4f}, d {q[1]:.4f})')
    for k in point:
        (l1, h1, n1), (l2, h2, n2) = iv[k]
        say(f'  {k:26s} {point[k]:6.1f} [{l1:.1f}, {h1:.1f}] seed2 [{l2:.1f}, {h2:.1f}] no-cross {n1},{n2}')
    say(f'CALL S66: {verdict(point, iv)}')
    say(f'measured (known before): {MEASURED[0]} [{MEASURED[1]}, {MEASURED[2]}] pulses')

def load(run):
    z = np.load(f'{P}run{run}_results.npz'); names = z.files
    def last(a): return z[max([k for k in names if k.startswith(a + '__')], key=lambda k: int(k.split('__L')[1]))].astype(complex)
    cat = [x for x in json.load(open(H + 'checks/layout_catalog.json')) if 'ibm_kingston' in x['chips'] and run in x['runs']][0]
    wof = {int(k): v for k, v in cat['clock_to_witness'].items()}
    F0, F1 = last('F0'), last('F1'); c0 = F0.mean(0); d = F1.mean(0) - c0; sep = np.abs(d) / np.sqrt((np.abs(F0 - c0) ** 2).mean(0) / 2)
    val = lambda m: np.real((m - c0) * np.conj(d)) / np.abs(d) ** 2
    Hh = lambda a: (2 * val(last(a + '|X')).mean(0) - 1) - 1j * (2 * val(last(a + '|Y')).mean(0) - 1)
    T0 = Hh('T0'); W = [w for w in sorted(wof) if abs(T0[w]) > .15 and sep[w] > 3 and sep[wof[w]] > 3]
    Q = [q for q in sorted(set(cat['looked_at'])) if sep[q] > 3]
    meta = {c['key']: c for c in json.load(open(f'{P}run{run}_meta.json'))['circuits']}
    def us(c):
        w = c.get('pre_waits_realized_us') or c['pre_waits_us']
        return float(sum(json.loads(w) if isinstance(w, str) else w))
    wt = [us(meta[f'T{t}|X']) for t in WAITS]
    return W, Q, wt, {t: np.abs(Hh(f'T{t}') / T0) for t in WAITS}, {n: 1 - val(last(f'A{n}')).mean(0) for n in PULSES}

def open_data(say):
    raw = [load(r) for r in RUNS]
    W = sorted(set.intersection(*[set(x[0]) for x in raw])); Q = sorted(set.intersection(*[set(x[1]) for x in raw]))
    say(f'clocks {len(W)} (gate in all three runs; per run {[len(x[0]) for x in raw]}), measured qubits {len(Q)}')
    runs = [dict(wt=np.array(wt), V=np.array([T[t][W] for t in WAITS]), R=np.array([D[n][Q] for n in PULSES])) for _, _, wt, T, D in raw]
    show(*call(runs), say)

def synth(seed, k_true, tau_med=80, d_true=.018):
    g = np.random.default_rng(seed); nc, nq = 55, 20; wt = np.array(WAITS, float)
    tau = tau_med * np.exp(g.normal(0, .4, nc)); dq = d_true * np.exp(g.normal(0, .5, nq))
    runs = []
    for _ in range(3):
        amp = np.exp(-(wt[:, None] / tau) ** 1.1); ph = g.uniform(0, 6.28, nc)
        m = lambda x: 2 * g.binomial(400, (1 + x) / 2) / 400 - 1
        V = np.abs(m(amp * np.cos(ph)) + 1j * m(amp * np.sin(ph)))
        R = g.binomial(400, 1 - (1 - dq) ** np.array(PULSES)[:, None]) / 400
        runs.append(dict(wt=wt, V=V, R=R.astype(float)))

    return runs, solve(tau_med, 1.1, d_true, 0, k_true)

def known():
    print('PLANTED, synthetic only (400 shots, 55 clocks, 20 measured, 3 runs). MEASURED is set to each world\'s true N* under its own law.')
    global MEASURED, NB
    NB = 300
    for name, k in (('law true', 1.0), ('pulse costs double', 2.0), ('pulse costs half', .5)):
        tally = {}
        for s in range(20):
            runs, truth = synth(s, k); MEASURED = (truth, truth - 2.8, truth + 2.8)
            point, iv, _ = call(runs); o = verdict(point, iv); tally[o] = tally.get(o, 0) + 1
        print(f'  {name:20s} true N* {truth:.1f}: call (pulse = wait) scored {tally}', flush=True)

def sha(f): return hashlib.sha256(open(os.path.join(HERE, f), 'rb').read()).hexdigest()

if __name__ == '__main__':
    if sys.argv[1:] == ['known']: known()
    elif sys.argv[1:] == ['open', 'OPEN']:
        want = dict(l.split()[::-1] for l in open(os.path.join(HERE, 'HASHES_S66.txt')) if len(l.split()) == 2)
        for f in ('CALLS_S66.md', 's66.py'):
            if want.get(f) != sha(f): sys.exit(f'REFUSED: {f} does not match its hash')
        with open(os.path.join(HERE, 'RESULT_S66.txt'), 'x') as out:
            def say(s): print(s); out.write(s + '\n')
            say(f"CALLS {sha('CALLS_S66.md')}\nscript {sha('s66.py')}"); open_data(say)
    else: sys.exit(__doc__)
