# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
None
import os, re, numpy as np
import score3_lamp as L
H = L.HERE; have = open(os.path.join(H, 'HASHES_3_LAMP.txt')).read()
for f in ('CALLS_3_LAMP.md', 'score3_lamp.py', 'ADDENDUM_3_LAMP.md', 'run3.py'): assert L.sha(f) in have, f'STOP: {f} differs from its hash'
assert os.path.exists(os.path.join(H, 'OPEN_WORD')), 'STOP: held'
def say(x): print('POST-HOC-INFORMED | ' + x, flush=True)
for c in ('kingston', 'marrakesh'):
    lines = []; L.call8(c, L.clock_loader, lines.append)
    for l in lines:
        if c == 'marrakesh':
            if l.startswith('CALL 8a'): l = 'CALL 8a marrakesh TURN: NOT DECIDED (known-good failed; drift only, ADDENDUM rule 2)'
            else: l = re.sub(r': turn (HIT|MISS|CANNOT_TELL|NOT_READABLE) \|', ': turn (no verdict, drift only) |', l)
        say(l)
for c in ('fez', 'kingston', 'marrakesh', 'pittsburgh'):
    M1, M0 = L.decide_levels(c); N = np.array([2, 4, 8]); ok = (M1[2] - M0[2]) > .5
    P = np.stack([M1[k][ok] for k in N]); b = np.stack([M0[k][ok] for k in N]).mean(0)
    y = np.log(np.maximum(P - b, .01)); x = N - 1.; xb = x - x.mean(); s = np.minimum((xb[:, None] * y).sum(0) / (xb ** 2).sum(), 0.); d = 1 - np.exp(s)
    q = np.percentile(d, [10, 50, 90])
    say(f"CALL 9 {c} drain per read, from reads 2,4,8: median {q[1]:.4f}, 10-90% {q[0]:.4f} to {q[2]:.4f} | qubits {int(ok.sum())}, dropped {int((~ok).sum())}")
    if q[1] <= .012: say(f"CALL 9 {c} N=16: CANNOT_TELL (drain too small to separate, ADDENDUM rule 4; read 16 not scored)"); continue
    r = L.energy2(M1, M0)
    for k, name in (('u0', 'u=0'), ('u', 'with u')): say(f"CALL 9 {c} N=16 ({name}): {r[k]} | qubits {r['n']} | {r.get(k + '_txt', '')}")
