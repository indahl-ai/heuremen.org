# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
None
import math, numpy as np
from qiskit import QuantumCircuit
from qiskit.circuit.library import RYGate, StatePreparation
EPS = (0.10, 0.15, 0.20, 0.25, 0.30, 0.40)
BOXES = ('00', '01', '10', '11')

VARIANTS = {
    'V11': {'support': ('00', '01', '11'), 'sign': {'00': 1, '01': 1, '11': -1}},
    'V10': {'support': ('00', '01', '10'), 'sign': {'00': 1, '01': 1, '10': -1}},
    'VA':  {'support': ('00', '01', '11'), 'sign': {'00': -1, '01': 1, '11': 1}},
}
def vec(support, sign=None):
    v = np.zeros(4, complex)
    for b in support: v[int(b, 2)] = (sign or {}).get(b, 1)
    return v / np.linalg.norm(v)
def textbook(var):
    V = VARIANTS[var]; psi = vec(V['support']); phi = vec(V['support'], V['sign']); den = np.vdot(phi, psi)
    return {b: float(np.real(np.conj(phi[int(b, 2)]) * psi[int(b, 2)] / den)) for b in BOXES}
def circuit(var, box, eps):
    None
    V = VARIANTS[var]; qc = QuantumCircuit(3, 3, name=f'{var}_{box}_{eps:.2f}')
    qc.append(StatePreparation(vec(V['support'])), [0, 1])
    b1, b0 = int(box[0]), int(box[1])
    if b1 == 0: qc.x(1)
    if b0 == 0: qc.x(0)
    qc.append(RYGate(2 * eps).control(2), [1, 0, 2])
    if b1 == 0: qc.x(1)
    if b0 == 0: qc.x(0)
    qc.append(StatePreparation(vec(V['support'], V['sign'])).inverse(), [0, 1])
    qc.h(2); qc.measure([0, 1, 2], [0, 1, 2]); return qc
def keys():
    return [(v, b, e) for v in VARIANTS for e in EPS for b in BOXES]
def xp_from_bits(bits):
    None
    k = ((bits & 1) == 0) & (((bits >> 1) & 1) == 0)
    return 1.0 - 2.0 * ((bits >> 2) & 1)[k]
def fit_SP(eps, y, s):
    None
    e = np.asarray(eps); X = np.column_stack([np.ones_like(e), np.sin(2 * e)]); W = 1 / np.asarray(s) ** 2
    A = X.T @ (X * W[:, None]); b = np.linalg.solve(A, X.T @ (W * np.asarray(y))); r = np.asarray(y) - X @ b
    return float(b[0]), float(b[1]), float((W * r ** 2).sum() / max(1, len(y) - 2))
