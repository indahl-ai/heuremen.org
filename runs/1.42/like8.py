# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
None
import sys, os, json, numpy as np
sys.dont_write_bytecode = True; sys.path.insert(0, os.path.expanduser('~/repo/experts/rigetti/PAIR_LOOK')); import p0_floor as F, tone8 as T
R = F.load('lookTri2'); z = np.load('tone8.npz'); mq = json.load(open('meta.json'))['measured_qubits']; sp = [q for q in T.SPECT if q in mq and q in F.IDX]; lit = T.LIT; NS = [1, 2, 3, 4, 6]
def bits(night, arm, n, h, qs):
    if night == 'oct': return R[('look', {'ON': .045, 'OFF': 0.0}[arm], n, h)][:, [F.IDX[q] for q in qs]]
    return z[json.dumps(['tone', arm, n, h])][:, [mq.index(q) for q in qs]]
def XY(night, arm, n):
    X, Y = (1 - 2 * bits(night, arm, n, h, sp).mean(0) for h in 'XY'); return X, Y, len(bits(night, arm, n, 'X', sp))
def p(v): X, Y, n = v; return X * X + Y * Y - ((1 - X * X) + (1 - Y * Y)) / n
def boot(f, s): d = np.random.default_rng(s).integers(0, len(sp), (2000, len(sp))); v = [f(i) for i in d]; return np.percentile(v, 2.5), np.percentile(v, 97.5)
def show(f): a, b = boot(f, 1), boot(f, 2); return f'{f(np.arange(len(sp))):+.3f} [{a[0]:+.3f}, {a[1]:+.3f}] seed2 [{b[0]:+.3f}, {b[1]:+.3f}]'
amp = lambda a, b: (lambda i: np.sqrt(max(a[i].mean(), 1e-9) / max(b[i].mean(), 1e-9)))
def turn(night, a, b):
    d = []
    for n in NS:
        u, v = XY(night, a, n), XY(night, b, n); d.append(np.angle((u[0] - 1j * u[1]) * np.conj(v[0] - 1j * v[1])))
    d = np.degrees(np.unwrap(np.array(d), axis=0)); k = np.array(NS, float); sl = ((k - k.mean())[:, None] * d).sum(0) / ((k - k.mean()) ** 2).sum()
    return lambda i: float(np.median(sl[i]))
print('spectators', len(sp))
for night in ('oct', 'now'):
    for n in (4, 6): print(f'{night} tone/no tone amplitude N={n}:', show(amp(p(XY(night, "ON", n)), p(XY(night, "OFF", n)))))
    print(f'{night} turn per pulse, tone - no tone, deg:', show(turn(night, "ON", "OFF")))
print('now turn per pulse, tone - missed tone:', show(turn('now', "ON", "DET"))); print('now turn per pulse, no tone repeat - no tone:', show(turn('now', "OFF2", "OFF")))
print('lit qubits N=6, P(1) no tone minus tone, per qubit (oct | now):', {q: (round(float(np.mean([bits('oct','OFF',6,h,[q]).mean() - bits('oct','ON',6,h,[q]).mean() for h in 'XY'])), 3), round(float(np.mean([bits('now','OFF',6,h,[q]).mean() - bits('now','ON',6,h,[q]).mean() for h in 'XY'])), 3)) for q in lit})
det = {7: -27.75, 22: -29.75, 27: -33.5, 57: -30.75, 62: 60.0, 72: 17.25, 104: -25.75}
print('MISSED arm lit readout test: P(1) MISSED minus NO TONE. If it is the frame phase, the error follows cos(2 pi det N x 1 us) and vanishes where det N is whole.')
whole, other = [], []
for q in lit:
    row = []
    for n in T.NS:
        e = float(np.mean([bits('now','DET',n,h,[q]).mean() - bits('now','OFF',n,h,[q]).mean() for h in 'XY'])); fr = (det[q] * n) % 1.0
        (whole if min(fr, 1 - fr) < 1e-6 else other).append(e); row.append(f'N{n}({fr:.2f}) {e:+.2f}')
    print(f'  q{q:<3d}', '  '.join(row))
print(f'where det*N is whole: mean {np.mean(whole):+.3f} (n={len(whole)}) | elsewhere: mean {np.mean(other):+.3f} (n={len(other)})')
