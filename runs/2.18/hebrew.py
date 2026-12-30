# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
None
import json, os
import numpy as np
from qiskit import QuantumCircuit, ClassicalRegister
H = os.path.expanduser('~/repo')
M20 = list(range(20))
NB = [23, 27, 31, 35, 22, 24, 26, 28, 30, 32, 34]
ONE = [21, 25, 29, 33]
NS = [1, 3, 5, 7, 13]; ARMS = ['M', 'D', 'MD', 'DD']; SETS = ['X', 'Y']
LM = 415
LG = 250
SHOTS = 6000
CTRL = json.load(open(H + '/arxiv_one_readout/control_run/job_ibm_fez.json')); E39, S117 = CTRL['E'], CTRL['S']
BAND = 99.0; S_KICK = 0.25; S_COH = 0.002

def rot(qc, q, b):
    if b == 'X': qc.h(q)
    elif b == 'Y': qc.sdg(q); qc.h(q)

def circuit(arm, N, setting, n=156):
    qc = QuantumCircuit(n); mid = ClassicalRegister(len(M20), 'mid'); fin = ClassicalRegister(len(NB) + len(ONE), 'fin')
    qc.add_register(mid); qc.add_register(fin)
    for q in NB: qc.h(q)
    for q in ONE: qc.x(q)
    qc.barrier()
    for _ in range(N):
        if arm in ('M', 'MD'): qc.measure(M20, mid)
        else: qc.delay(LM, M20, unit='dt')
        if arm in ('MD', 'DD'): qc.delay(LG, M20, unit='dt')
        qc.barrier()
    for q in NB: rot(qc, q, setting)
    qc.measure(NB + ONE, list(fin))
    return qc

def kg_circuit(arm, setting, n=156, N=8):
    qc = QuantumCircuit(n); mid = ClassicalRegister(len(E39), 'mid'); fin = ClassicalRegister(len(S117), 'fin')
    qc.add_register(mid); qc.add_register(fin)
    for q in S117: qc.h(q)
    qc.barrier()
    for _ in range(N):
        if arm == 'M': qc.measure(E39, mid)
        else: qc.delay(LM, E39, unit='dt')
        qc.barrier()
    for q in S117: rot(qc, q, setting)
    qc.measure(S117, list(fin)); return qc

def build():
    circs, meta = [], []
    for arm in ARMS:
        for N in NS:
            for st in SETS: circs.append(circuit(arm, N, st)); meta.append(dict(kind='main', arm=arm, N=N, setting=st))
    for arm in ('M', 'D'):
        for st in SETS: circs.append(kg_circuit(arm, st)); meta.append(dict(kind='kg', arm=arm, N=8, setting=st))
    return circs, meta

wrap = lambda a: (a + np.pi) % (2 * np.pi) - np.pi
def outcome(lo, hi, S):
    if lo > 0: return 'ABOVE'
    if hi < 0: return 'BELOW'
    if -S <= lo and hi <= S: return 'CONSISTENT'
    return 'CANNOT_TELL'
def boot_median(v, rng, B=4000):
    v = np.asarray(v); bs = [np.median(rng.choice(v, len(v))) for _ in range(B)]; a = (100 - BAND) / 2
    return float(np.median(v)), float(np.percentile(bs, a)), float(np.percentile(bs, 100 - a))
def expv(meta, bits, sel, nq, kind='main'):
    arrs = [bits[i] for i, m in enumerate(meta) if m['kind'] == kind and all(m[k] == v for k, v in sel.items())]
    a = np.concatenate(arrs); return np.array([(1 - 2 * a[:, k]).mean() for k in range(nq)])
def phase(meta, bits, arm, N, nq, kind='main'):
    x = expv(meta, bits, dict(arm=arm, N=N, setting='X'), nq, kind); y = expv(meta, bits, dict(arm=arm, N=N, setting='Y'), nq, kind)
    return np.arctan2(y, x), np.hypot(x, y)
def slopes(meta, bits, a, b):
    None
    d = np.array([np.degrees(wrap(phase(meta, bits, a, N, len(NB))[0] - phase(meta, bits, b, N, len(NB))[0])) for N in NS])
    c = np.array([np.log(phase(meta, bits, a, N, len(NB))[1] / phase(meta, bits, b, N, len(NB))[1]) for N in NS])
    n = np.array(NS, float)[:, None]; den = float((n ** 2).sum())
    return (n * d).sum(0) / den, (n * c).sum(0) / den, d
def readings(meta, bits, rng):
    kM, cM, dM = slopes(meta, bits, 'M', 'D'); kG, cG, dG = slopes(meta, bits, 'MD', 'DD')
    r = {}
    for name, v, S in (('R1 kick M-D (deg/readout)', kM, S_KICK), ('R2 kick MD-DD (deg/readout)', kG, S_KICK),
                       ('R2b delay effect (R1-R2 per neighbour)', kM - kG, S_KICK), ('R3 coherence ln(rM/rD) per readout', cM, S_COH),
                       ('R3b coherence with delay', cG, S_COH)):
        m, lo, hi = boot_median(v, rng); r[name] = (m, lo, hi, outcome(lo, hi, S))
    r['_profile_M_D_deg'] = np.median(dM, axis=1).round(3).tolist(); r['_profile_MD_DD_deg'] = np.median(dG, axis=1).round(3).tolist()
    r['_state_check_P1_at_N13'] = {arm: round(float(np.mean([(1 - expv(meta, bits, dict(arm=arm, N=13, setting=s), len(NB) + len(ONE))[len(NB):]) / 2
                                                            for s in SETS])), 4) for arm in ARMS}
    return r
def kg_reading(meta, bits, rng):
    pM, _ = phase(meta, bits, 'M', 8, len(S117), 'kg'); pD, _ = phase(meta, bits, 'D', 8, len(S117), 'kg')
    k = np.degrees(wrap(pM - pD)) / 8; m, lo, hi = boot_median(k, rng)
    ok = (-3.24 <= m <= -0.81) and hi < 0
    return dict(median=m, lo=lo, hi=hi, PASS=ok)
