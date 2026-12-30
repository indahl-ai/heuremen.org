# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
None
import math, heapq, json, random, collections
import numpy as np
S2 = 1 / math.sqrt(2); I2 = np.eye(2, dtype=complex)
RX90 = np.array([[S2, -1j * S2], [-1j * S2, S2]]); RZ90 = np.array([[np.exp(-1j * math.pi / 4), 0], [0, np.exp(1j * math.pi / 4)]])
CZ = np.diag([1, 1, 1, -1]).astype(complex)
GENS = [('rx', 0, np.kron(RX90, I2), 10), ('rz', 0, np.kron(RZ90, I2), 1), ('rx', 1, np.kron(I2, RX90), 10), ('rz', 1, np.kron(I2, RZ90), 1), ('cz', None, CZ, 100)]
def key(U):
    f = U.flatten(); i = int(np.argmax(np.abs(f) > 1e-6)); f = f * (abs(f[i]) / f[i])
    return np.round(f, 5).astype(np.complex64).tobytes() if False else tuple(np.round(f.real, 4) + 0.0) + tuple(np.round(f.imag, 4) + 0.0)
def _table(gens, dim):
    start = np.eye(dim, dtype=complex); best = {key(start): (0, ())}; heap = [(0, 0, (), start)]; n = 0
    while heap:
        c, _, w, U = heapq.heappop(heap)
        if best[key(U)][0] < c: continue
        for gi, g in enumerate(gens):
            V = g[2] @ U; k = key(V); c2 = c + g[3]
            if k not in best or c2 < best[k][0]: n += 1; best[k] = (c2, w + (gi,)); heapq.heappush(heap, (c2, n, w + (gi,), V))
    return {k: w for k, (c, w) in best.items()}
_T2 = None
def table2():
    global _T2
    if _T2 is None: _T2 = _table(GENS, 4); assert len(_T2) == 11520, len(_T2)
    return _T2
ONEQ = sorted(_table([('rx', 0, RX90, 10), ('rz', 0, RZ90, 1)], 2).values())
assert len(ONEQ) == 24
def sequence(m, rng):
    None
    word = []; U = np.eye(4, dtype=complex)
    for _ in range(m):
        for t in (0, 1):
            for g in rng.choice(ONEQ): word.append(0 + g if t == 0 else 2 + g)
        word.append(4)
    for gi in word: U = GENS[gi][2] @ U
    word += list(table2()[key(U.conj().T)])
    bits = (rng.randint(0, 1), rng.randint(0, 1)); gates = []; pend = [0.0, 0.0]
    def flush(t):
        a = math.remainder(pend[t], 2 * math.pi); pend[t] = 0.0
        if abs(a) > 1e-9: gates.append(('rz', t, a))
    for gi in word:
        name, t = GENS[gi][0], GENS[gi][1]
        if name == 'rz': pend[t] += math.pi / 2
        elif name == 'rx': flush(t); gates.append(('rx', t, math.pi / 2))
        else: gates.append(('cz',))
    for t in (0, 1):
        if bits[t]: flush(t); gates.append(('rx', t, math.pi))
    return gates, bits, sum(1 for g in gates if g[0] == 'cz')
def simulate(gates):
    rx = lambda a: np.array([[math.cos(a / 2), -1j * math.sin(a / 2)], [-1j * math.sin(a / 2), math.cos(a / 2)]]); rz = lambda a: np.diag([np.exp(-1j * a / 2), np.exp(1j * a / 2)])
    psi = np.zeros(4, dtype=complex); psi[0] = 1
    for g in gates:
        if g[0] == 'cz': psi = CZ @ psi
        else:
            M = (rx if g[0] == 'rx' else rz)(g[2]); psi = (np.kron(M, I2) if g[1] == 0 else np.kron(I2, M)) @ psi
    return np.abs(psi) ** 2
def distances(graph, pair):
    d = {pair[0]: 0, pair[1]: 0}; q = collections.deque(pair)
    while q:
        u = q.popleft()
        for v in graph.get(u, []):
            if v not in d: d[v] = d[u] + 1; q.append(v)
    return d
if __name__ == '__main__':
    rng = random.Random(1); worst = 1.0; ncz = collections.Counter()
    for m in (0, 1, 2, 5, 12, 30):
        for _ in range(200):
            g, b, c = sequence(m, rng); p = simulate(g)[2 * b[0] + b[1]]; worst = min(worst, p); ncz[m] += c
            assert all(x[0] != 'rx' or abs(abs(x[2]) - math.pi / 2) < 1e-9 or abs(abs(x[2]) - math.pi) < 1e-9 for x in g)
    print('two-qubit Clifford table: %d elements; 1,200 random sequences return the expected bitstring with probability >= %.12f' % (len(table2()), worst))
    print('mean cz per sequence by layers m:', {m: round(v / 200, 2) for m, v in sorted(ncz.items())})
