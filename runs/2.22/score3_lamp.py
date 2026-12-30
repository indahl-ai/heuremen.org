# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
None
import sys, os, io, glob, json, contextlib, hashlib, datetime as dt
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); H = os.path.expanduser('~/repo/')
sys.path.insert(0, H + 'checks/reads_seat/bell_witness'); sys.path.insert(0, H + 'arxiv_one_readout/control_run')
from analyze import bits
_c = os.getcwd(); os.chdir(H + 'checks/reads_seat/bell_witness')
with contextlib.redirect_stdout(io.StringIO()): import build as BD
os.chdir(_c)
CLOCK = H + 'the_show/runs/2026-10-31-darkwave-clock/'; DEC = H + 'arxiv_one_readout/deciding_run/'
w = lambda x: (x + 180) % 360 - 180
FIRES = """day_20261110_1225_ibm_kingston
day_20261110_1225_ibm_marrakesh
day_20261111_1211_ibm_kingston
day_20261111_1211_ibm_marrakesh
day_20261112_1205_ibm_kingston
day_20261112_1205_ibm_marrakesh
day_20261113_1212_ibm_kingston
day_20261113_1213_ibm_marrakesh
day_20261114_1209_ibm_kingston
day_20261114_1209_ibm_marrakesh
day_20261115_1421_ibm_kingston
day_20261115_1422_ibm_marrakesh
day_20261116_1209_ibm_kingston
day_20261116_1209_ibm_marrakesh
day_20261117_1211_ibm_kingston
day_20261117_1211_ibm_marrakesh
day_20261118_1209_ibm_kingston
day_20261118_1209_ibm_marrakesh
day_20261123_1435_ibm_kingston
day_20261123_1436_ibm_marrakesh
day_20261124_1207_ibm_kingston
day_20261124_1208_ibm_marrakesh
day_20261125_1208_ibm_kingston
day_20261125_1208_ibm_marrakesh
day_20261126_1208_ibm_kingston
day_20261126_1209_ibm_marrakesh
day_20261127_1208_ibm_kingston
day_20261127_1208_ibm_marrakesh
day_20261128_1208_ibm_kingston
day_20261128_1208_ibm_marrakesh
day_20261129_1208_ibm_kingston
day_20261129_1208_ibm_marrakesh
day_20261130_1220_ibm_marrakesh
day_20261130_1245_ibm_kingston
day_20261201_1208_ibm_kingston
day_20261201_1209_ibm_marrakesh
day_20261202_1208_ibm_marrakesh
day_20261202_1244_ibm_kingston
day_20261211_1208_ibm_kingston
day_20261211_1208_ibm_marrakesh""".split()
def fires(c): return [CLOCK + d for d in FIRES if d.endswith("ibm_" + c)]

def band(f, n, seed=1, nb=2000):
    g = np.random.default_rng(seed); return np.percentile([f(g.integers(0, n, n)) for _ in range(nb)], [2.5, 97.5]).tolist()

def light(kap, zD, zM, line=3.0, N=8, seed=1):
    None
    k, c = kap[:, 0], kap[:, 1]; ok = abs(zD) > .25; k, c, r = k[ok], c[ok], zM[ok] / zD[ok]; n = len(k)
    if n < 15: return dict(n=n, turn='NOT_READABLE', cost='NOT_READABLE', miss=np.nan)
    o = np.degrees(np.angle(r)); e = abs(w(o - N * k)); e0 = abs(o); g = np.random.default_rng(seed)
    ci = band(lambda i: np.median(e[i]), n); no = float(np.median(e0))
    tr = [np.median(abs(w(o - N * k[g.permutation(n)]))) for _ in range(500)]; tl = float(np.percentile(tr, 2.5))
    turn = 'HIT' if ci[1] < line and ci[1] < tl and ci[1] < no else 'MISS' if ci[0] > line or ci[0] > np.median(tr) or ci[0] >= no else 'CANNOT_TELL'
    a = abs(r); ec = abs(a - np.exp(-N * c)); ec0 = abs(a - 1); cic = band(lambda i: np.median(ec[i]), n, seed + 1); gain = band(lambda i: np.median((ec0 - ec)[i]), n, seed + 2)
    cost = 'HIT' if cic[1] < .05 and gain[0] > 0 else 'MISS' if cic[0] > .05 or gain[1] < 0 else 'CANNOT_TELL'
    return dict(n=n, turn=turn, miss=float(np.median(e)), ci=[round(v, 2) for v in ci], trap=float(np.median(tr)), trap_lo=tl, nolight=no,
                signed=float(np.median(w(o - N * k))), cost=cost, cost_miss=float(np.median(ec)), cost_none=float(np.median(ec0)))
def sameday(zD, zM, zDc, zMc):
    None
    ok = (abs(zD) > .25) & (abs(zDc) > .25); o = np.degrees(np.angle(zM[ok] / zD[ok])); t = np.degrees(np.angle(zMc[ok] / zDc[ok])); e = abs(w(o - t)); n = len(e)
    if n < 15: return np.nan, [np.nan, np.nan]
    return float(np.median(e)), [round(v, 2) for v in band(lambda i: np.median(e[i]), n, 4)]
def chip_verdict(v):
    n = len(v)
    if n < 5: return 'NOT_READABLE'
    return 'HIT' if v.count('HIT') >= .8 * n else 'MISS' if v.count('MISS') >= .5 * n else 'CANNOT_TELL'
def drift(days, d21, dsame):
    None
    x = np.array(days, float); y = np.array(d21) - np.array(dsame); n = len(x)
    if n < 5: return 'NOT_READABLE', np.nan, [np.nan, np.nan]
    sl = lambda i: np.polyfit(x[i], y[i], 1)[0] if len(set(x[i])) > 1 else 0.
    s = sl(np.arange(n)); ci = band(sl, n, 5)
    return ('GROWS' if ci[0] > 0 else 'SHRINKS' if ci[1] < 0 else 'CANNOT_TELL'), float(s), [round(v, 4) for v in ci]
def call8(c, loader, out=print):
    T, D21, DS, days = [], [], [], []; C = []
    for name, age, kap, zD, zM, zDc, zMc in loader(c):
        x = light(kap, zD, zM); x2 = light(kap, zD, zM, seed=1001); sm, sci = sameday(zD, zM, zDc, zMc)
        for key in ('turn', 'cost'):
            if x[key] != x2[key]: x[key] = 'CANNOT_TELL'
        T.append(x['turn']); C.append(x['cost']); D21.append(x['miss']); DS.append(sm); days.append(age)
        out(f"CALL 8 {c} {name} day {age:.1f}: turn {x['turn']} | n {x['n']} (dropped by |D|<=.25: {len(kap) - x['n']}), miss {x['miss']:.2f} {x.get('ci')} deg, signed {x.get('signed', np.nan):+.2f}, swapped {x.get('trap', np.nan):.2f} (best 2.5% {x.get('trap_lo', np.nan):.2f}), light nothing {x.get('nolight', np.nan):.2f} | same-day kappa miss {sm:.2f} {sci} | cost {x['cost']} {x.get('cost_miss', np.nan):.3f} vs {x.get('cost_none', np.nan):.3f}")
    d = drift(days, D21, DS)
    out(f"CALL 8a {c} TURN: {chip_verdict(T)} | fires {len(T)}: HIT {T.count('HIT')}, MISS {T.count('MISS')}, CANNOT_TELL {T.count('CANNOT_TELL')}")
    out(f"CALL 8c {c} COST: {chip_verdict(C)} | fires {len(C)}: HIT {C.count('HIT')}, MISS {C.count('MISS')}, CANNOT_TELL {C.count('CANNOT_TELL')}")
    out(f"CALL 8d {c} DRIFT: {d[0]} | slope {d[1]:+.4f} deg/day {d[2]} | median miss 21 Oct kappa {np.median(D21):.2f}, same-day {np.median(DS):.2f}")
def clock_loader(c):
    Q = BD.singles(c); J0 = json.load(open(H + f'arxiv_one_readout/control_run/iqjob_ibm_{c}.json')); t0 = dt.datetime.fromisoformat(J0['submitted'][:10])
    for d in fires(c):
        J = json.load(open(d + '/job_clock.json')); S = J['S']; keys = [tuple(k) for k in J['keys']]
        lit_same = sorted(J['E']) == sorted(J0['E']) and J['L_dt'] == J0['L_dt']
        if not lit_same: print(f'CALL 8 {c} {os.path.basename(d)}: lit set or length differs from 21 Oct, not scored'); continue
        A = np.load(d + '/raw_A.npz'); B = np.load(d + '/raw_B.npz'); Cz = np.load(d + '/raw_C.npz')
        ex = lambda arrs: np.array([(1 - 2 * bits(np.concatenate(arrs), i)).mean() for i in range(len(S))])
        def z(arm):
            f = lambda st: ex([A[f'fin_{keys.index((arm, st))}'], B[f'fin_{keys.index((arm, st))}']]); return f('X') + 1j * f('Y')
        kc = [('CAL', a, st, N) for N in (4, 8) for st in ('X', 'Y') for a in ('D', 'M')]
        zc = lambda a: ex([Cz[f'fin_{kc.index(("CAL", a, "X", 8))}']]) + 1j * ex([Cz[f'fin_{kc.index(("CAL", a, "Y", 8))}']])
        ix = [i for i, s in enumerate(S) if s in Q]; kap = np.array([Q[S[i]][:2] for i in ix])
        day = os.path.basename(d)[4:12]; age = (dt.datetime.strptime(day, '%Y%m%d') - t0).days
        yield os.path.basename(d), float(age), kap, z('D')[ix], z('M')[ix], zc('D')[ix], zc('M')[ix]

def energy(M1, M0, line=.05, seed=1):
    None
    N = np.array([2, 4, 8]); ok = (M1[2] - M0[2]) > .5; n = int(ok.sum())
    if n < 15: return dict(n=n, u0='NOT_READABLE', u='NOT_READABLE')
    P = np.stack([M1[k][ok] for k in N]); Z = np.stack([M0[k][ok] for k in N]); seen = M1[16][ok]
    def fit(y):
        ly = np.log(np.maximum(y, .01)); x = N - 1.; xb = x - x.mean(); s = np.minimum((xb[:, None] * ly).sum(0) / (xb ** 2).sum(), 0.); return ly.mean(0) - s * x.mean(), s
    b = Z.mean(0); a, s = fit(P - b); p0 = b + np.exp(a + 15 * s); s8 = b + np.exp(a + 7 * s)
    a2, s2 = fit(P - Z); x = np.exp(np.outer(N - 1., s2)); xm = x.mean(0); v = ((x - xm) ** 2).sum(0)
    sl = np.where(v > 1e-12, ((x - xm) * (Z - Z.mean(0))).sum(0) / np.maximum(v, 1e-12), 0.); sl = np.clip(sl, -1, 0)
    pinf = np.clip(Z.mean(0) - sl * xm, 0, .5); at = lambda m: pinf + sl * np.exp((m - 1) * s2) + np.exp(a2 + (m - 1) * s2); p1, s8u = at(16), at(8)
    res = dict(n=n, seen=float(seen.mean()))
    for key, called, stop in (('u0', p0, s8), ('u', p1, s8u)):
        m = seen - called; al = seen - stop; ci = band(lambda i: m[i].mean(), n, seed)
        v_ = 'HIT' if -line < ci[0] and ci[1] < line and abs(m.mean()) < abs(al.mean()) else 'MISS' if ci[0] >= line or ci[1] <= -line else 'CANNOT_TELL'
        if v_ == 'HIT' and abs(al.mean()) < line: v_ = 'HIT_BUT_NOT_SEPARATING'
        res[key] = v_; res[key + '_txt'] = f"called {called.mean():.3f}, seen {seen.mean():.3f}, miss {m.mean():+.3f} [{ci[0]:+.3f}, {ci[1]:+.3f}] | if pulses 9 on did nothing: miss {al.mean():+.3f}"
    return res
def energy2(M1, M0):
    r, r2 = energy(M1, M0), energy(M1, M0, seed=1001)
    for k in ('u0', 'u'):
        if r[k] != r2[k]: r[k] = 'CANNOT_TELL'
    return r
def show9(t, r):
    for k, name in (('u0', 'u=0'), ('u', 'with u')): print(f"{t} ({name}): {r[k]} | qubits {r['n']} | {r.get(k + '_txt', '')}")
def decide_levels(c):
    J = json.load(open(f'{DEC}job_ibm_{c}.json')); z = np.load(f'{DEC}raw_ibm_{c}.npz'); n = len(J['E']); L = {'M0': {}, 'M1': {}}
    for mode in L:
        for N in (2, 4, 8, 16):
            a = np.concatenate([z[f'mid_{i}'] for i, m in enumerate(J['meta']) if m['mode'] == mode and m['N'] == N])
            L[mode][N] = np.array([bits(a, k).mean() for k in range(n)])
    return L['M1'], L['M0']

def fake_loader(world, nf=20, seed=7):
    def load(c):
        g = np.random.default_rng(seed); Q = BD.singles(c); kap = np.array([v[:2] for v in Q.values()]); n = len(kap)
        cD = g.uniform(.5, .9, n); phi = g.uniform(-np.pi, np.pi, n); zD = cD * np.exp(1j * phi); slow = g.normal(0, 1, n)
        shot = lambda z, m: (2 * g.binomial(m, (1 + z.real) / 2) / m - 1) + 1j * (2 * g.binomial(m, (1 + z.imag) / 2) / m - 1)
        for f in range(nf):
            age = 16 + f * 35 / max(nf - 1, 1); k = kap[:, 0] + g.normal(0, .15, n)
            if world == 'nothing': k = 0 * k
            if world == 'turn 20% too small': k = .8 * k
            if world == 'wrong qubits': k = k[g.permutation(n)]
            if world == 'drift grows with date': k = k + slow * .025 * age
            zM = zD * np.exp(-8 * (0 if world == 'nothing' else kap[:, 1]) + 1j * np.radians(8 * k))
            yield f'synthetic{f:02d}', age, kap, shot(zD, 4000), shot(zM, 4000), shot(zD, 4000), shot(zM, 4000)
    return load
def fake_energy(world, seed, dlo, dhi):
    g = np.random.default_rng(seed); n = 39; d = g.uniform(dlo, dhi, n); u = g.uniform(.001, .004, n); P1 = g.uniform(.93, .99, n)
    Pi = u / (u + np.maximum(d, 1e-9)); read = lambda p: g.binomial(4000, np.clip(.01 + .97 * p, 0, 1)) / 4000
    def p(start, N):
        e = {'law true': N - 1, 'stops after 8': min(N, 8) - 1, 'speeds up': N - 1 + N * N / 16, 'no loss': 0}[world]
        return Pi + (start - Pi) * (1 - d - u) ** e
    return {N: read(p(P1, N)) for N in (2, 4, 8, 16)}, {N: read(p(.005, N)) for N in (2, 4, 8, 16)}

def sha(f): return hashlib.sha256(open(os.path.join(HERE, f), 'rb').read()).hexdigest()
if __name__ == '__main__':
    mode = sys.argv[1]
    if mode == 'plant':
        for c in ('kingston', 'marrakesh'):
            for world in ('law true', 'nothing', 'turn 20% too small', 'wrong qubits', 'drift grows with date'):
                print(f'--- planted: {world}, {c}'); L = []
                call8(c, fake_loader(world), L.append); print('\n'.join(L[-3:]))
        for dl, dh in ((.008, .03), (.005, .02), (.003, .012)):
            for world in ('law true', 'stops after 8', 'no loss', 'speeds up'):
                V = {'u0': [], 'u': []}
                for s in range(50):
                    r = energy2(*fake_energy(world, s, dl, dh)); V['u0'].append(r['u0']); V['u'].append(r['u'])
                print(f'CALL 9 planted {world}, d {dl}-{dh}: ' + ' | '.join(f"{k}: HIT {v.count('HIT')}, HIT_BUT_NOT_SEPARATING {v.count('HIT_BUT_NOT_SEPARATING')}, MISS {v.count('MISS')}, CANNOT_TELL {v.count('CANNOT_TELL')} of 50" for k, v in V.items()))
    elif mode == 'open':
        have = open(os.path.join(HERE, 'HASHES_3_LAMP.txt')).read()
        assert sha('CALLS_3_LAMP.md') in have and sha('score3_lamp.py') in have, 'STOP: files changed since the hash'
        assert os.path.exists(os.path.join(HERE, 'OPEN_WORD')), 'STOP: held. Seat has not said OPEN.'
        for c in ('kingston', 'marrakesh'): call8(c, clock_loader)
        for c in ('fez', 'kingston', 'marrakesh', 'pittsburgh'): show9(f'CALL 9 {c} N=16', energy2(*decide_levels(c)))
