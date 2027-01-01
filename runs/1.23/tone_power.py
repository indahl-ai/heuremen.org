# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
# Three lines are changed for posting: this reads the readout frequencies from cepheus_readout_points.txt. Ours reads the same ones from a 531 MB file.
""
import hashlib, json, os, sys
from concurrent.futures import ProcessPoolExecutor
H_ = os.path.expanduser('~/repo/DISCO/holes'); sys.path.insert(0, H_)
import shut_runs
import numpy as np, per_unit
D4 = os.path.expanduser('~/repo/parallax/darkwave_disco/pack/data/rigetti_20261004/'); EM = [7, 22, 27, 57, 62, 72, 104]; AM = np.array([0, .03, .06, .12, .25, .5]); SH = 900
QS = sorted({q for e in json.load(open(D4 + 'cepheus_edges.json'))['edges'] for q in e})
CL = [q for q in QS if q not in EM]; ci = [QS.index(q) for q in CL]; N = len(CL)
POW = np.round(np.arange(.2, 3.01, .1), 1); XS = np.array([.04, .06, .09, .12, .18, .25, .4]); P1, P2 = 8, 18; LEV = slice(len(POW), len(POW) + len(XS))
F = np.array([(AM / .12) ** p for p in POW] + [(AM / .12) ** 2 * (1 + (.12 / s) ** 2) / (1 + (AM / s) ** 2) for s in XS]); F[:, 0] = 0; assert abs(POW[P1] - 1) < 1e-9 and abs(POW[P2] - 2) < 1e-9
A = np.radians(np.arange(-60, 60.01, .4)); TH = A[None, :, None] * F[:, None, :]; BAD = np.abs(TH[..., 4]) > np.pi; ROT = np.exp(-1j * TH)
def fit(H):
    ""
    r = np.abs(H); s = np.maximum(r, .02) ** 2 * SH / np.maximum(1 - r ** 2 / 2, .3); u = np.exp(1j * np.angle(H)); t = np.angle(H / H[0]); e = np.sqrt(1 / s + 1 / s[0])
    top = np.abs(t[3]) + 2 * e[3]; keep = np.array([np.ones(N, bool)] * 4 + [top * (a / .12) ** 2 < np.pi for a in (.25, .5)]); o = []
    for w in (s, s * keep):
        c = 2 * (w.sum(0)[None, None] - np.abs(np.einsum('lak,kn->lan', ROT, w * u))); c += 1e9 * (BAD[:, :, None] & keep[4]); o.append((c.min(1).T, np.degrees(A[c.argmin(1)]).T, 2 * (w.sum(0) - np.abs((w * u).sum(0)))))
    return o, np.degrees(t), np.degrees(e), keep
def pooled(C, g, B=600):
    ""
    n = len(C); C = np.minimum(C, C[:, :len(POW)].min(1)[:, None] + 25)
    W = g.multinomial(n, np.ones(n) / n, B); S = W @ C; p = POW[S[:, :len(POW)].argmin(1)]; T = C.sum(0); lev = S[:, LEV].min(1) - S[:, P1]
    return POW[T[:len(POW)].argmin()], np.percentile(p, 2.5), np.percentile(p, 97.5), np.percentile(lev, 2.5)
def one(b): p, lo, hi, lev = b; return 'UNDER' if hi < 1 else 'OVER' if lo > 2 else 'NEITHER' if lo > 1 and hi < 2 else '1' if hi < 2 and lo <= 1 else '2' if lo > 1 and hi >= 2 else 'OPEN'
def leak(gain, g, B=2000):
    ""
    rk = lambda v: np.argsort(np.argsort(v)).astype(float); a, b = rk(-X0), rk(np.maximum(gain, 0)); a -= a.mean(); b -= b.mean(); D = np.array([a[deal(g)] for _ in range(B)]); return (1 + (D @ b >= a @ b).sum()) / (B + 1)
def deal(g): i = np.arange(N); [i.__setitem__(j, g.permutation(j)) for j in NEARS]; return i
def back(H):
    ""
    L = np.abs(H); e = np.sqrt(1.5 / SH); return np.any([((L[0] - L[i]) > 3 * e) & ((L[j] - L[i]) > 3 * e) for i in range(1, 5) for j in range(i + 1, 6)], 0)
def lean():
    ""
    o = {'e': [], 'a': []}
    for f in ('read1', 'read2', 'sealA'):
        z = np.load(D4 + f + '.npz')
        for k in z.files:
            t = json.loads(k)
            if t[0] in ('cal', 'cal_shared') and t[1] in o: o[t[1]].append(1 - 2 * z[k].mean(0)[ci])
    e, a = np.array(o['e']), np.array(o['a']); return (e.mean(0) + a.mean(0)) / 2, (e[0] + a[0]) / 2, (e[-1] + a[-1]) / 2
def meter(H, g, B=2000):
    ""
    u = H[0] / np.maximum(np.abs(H[0]), .02); v = (1 - 1j) / 2 ** .5 * np.conj(u); S = 0
    for k in (3, 4, 5):
        d = (H[k] - H[0]) * np.conj(u); o = np.argsort(np.abs(d.imag)); x = d.real[o]; m = np.array([np.median(x[max(0, i - 7):i + 8]) for i in range(N)]); w = np.empty(N); w[o] = x - m; w = np.clip(w / (np.median(np.abs(w)) + 1e-9), -4, 4); y = np.clip(d.imag / (np.median(np.abs(d.imag)) + 1e-9), -4, 4); S = S + np.outer(y * np.sign(v.imag * v.real) * np.minimum(np.abs(v.imag * v.real) * 2, 1), w)
    one = np.trace(S); return (1 + sum(S[np.arange(N), g.permutation(N)].sum() >= one for _ in range(B))) / (B + 1)
def shared(H):
    ""
    s = SH ** -.5; h0 = np.sqrt(np.maximum(np.abs(H[0]) ** 2 - s * s, 1e-4)); G = np.arange(-.45, .4501, .01); Q = np.concatenate([[0], np.geomspace(.01, 12, 60)]); D = np.abs(H[1:, :, None] - G * (1 - 1j)); best = None
    for p in (1, 1.5, 2, 2.5):
        f = (AM[1:] / .5) ** p; K = np.exp(-np.outer(f, Q)); L = np.full(5, len(G) // 2)
        for _ in range(12):
            d = D[np.arange(5), :, L]; m = h0[None, :, None] * (1 - np.abs(G[L]))[:, None, None] * K[:, None, :]; c = np.minimum((d[:, :, None] - np.sqrt(m ** 2 + s * s)) ** 2 / (s * s * (1 + (d[:, :, None] * 0 + 1))), 9).sum(0); q = c.argmin(1)
            m = h0[None, :, None] * K[:, q][:, :, None] * (1 - np.abs(G)); C = np.minimum((D - np.sqrt(m ** 2 + s * s)) ** 2 / (2 * s * s), 9).sum(1); n = C.argmin(1); done = (n == L).all(); L = n
            if done: break
        t = C.min(1).sum()
        if best is None or t < best[0]: best = (t, G[L], np.array([np.ptp(G[c < c.min() + 9]) / 2 for c in C]))
    return np.r_[0, best[1]], np.r_[0, best[2]]
def off(H): return H - shared(H)[0][:, None] * (1 - 1j)
def word0(H, g):
    o, t, e, keep = fit(H); (Ca, _, za), (Cs, _, zs) = o; gain = (zs - Cs[:, [P1, P2]].min(1)); a, s = pooled(Ca, g), pooled(Cs, g); wa, ws = one(a), one(s)
    d = Cs[:, P1] - Cs[:, P2]; n1, n2 = (d < -9).sum(), (d > 9).sum(); lk = leak(gain, g); ex = (n1, n2, lk)
    if (gain > 9).sum() < 12: return "CAN'T TELL, fewer than 12 turn", a, s, o, t, e, keep, ex
    if min(n1, n2) >= 8: w = "CAN'T TELL, names pull both ways"
    elif ws == 'UNDER' and wa == 'UNDER': w = 'SLOWER THAN POWER 1, OR DRIFTING CLOCKS'
    elif ws in ('1', 'UNDER') and wa in ('1', 'UNDER'): w = 'POWER 1' if s[3] > 0 and a[3] > 0 and ws == wa == '1' else 'POWER 1, OR POWER 2 LEVELING OFF'
    elif ws == '2' and wa == '2': w = 'POWER 2' if (gain > 9).sum() >= 50 else 'POWER 2, OR LEANING READOUTS, OR A SMALL TIP'
    elif ws == 'NEITHER' and wa == 'NEITHER': w = 'BETWEEN 1 AND 2'
    else: w = "CAN'T TELL"
    return w + (', AND LEAK-OVER FITS' if lk < .01 else '') + (', AND IT CARRIES THE METER\'S MARK' if meter(H, g) < .01 else '') + (', AND SIZES COME BACK: TIPPED, OR LEANING .2' if back(H).sum() >= 15 else ''), a, s, o, t, e, keep, ex
def word(H, g):
    ""
    r = word0(H, g); w = r[0]; v = word0(off(H), g)[0]; pl = [p for p in ('POWER 1', 'POWER 2') if (w == p or w.startswith(p + ', AND'))]
    if pl and not (v == pl[0] or v.startswith(pl[0] + ', AND')): w = w.replace(pl[0], pl[0] + ', OR EVERY READOUT LEANING THE SAME WAY', 1)
    return (w, *r[1:])
def base():
    z = np.load(D4 + 'lookTri2.npz'); r = {tuple(json.loads(k)): z[k].mean(0)[ci] for k in z.files}; h = lambda a, k: (1 - 2 * r['look', a, k, 'X']) - 1j * (1 - 2 * r['look', a, k, 'Y']); K = [1, 2, 3]
    R = [h(.06, k) / h(0., k) for k in K]; ph = np.unwrap(np.angle(R), axis=0); size = np.degrees(ph[2] - ph[0]) / 2; loss = np.clip(-(np.log(np.abs(R[2])) - np.log(np.abs(R[0]))) / 2, 0, .3); return h(0., 1), np.clip(size, -15, 15), loss
SHUT = {'done': None}
def laid(kw, g):
    H0, sz, ls = SHUT['done'] = SHUT['done'] or base(); w = kw.get('w', 'p1'); x = AM / .06; q = lambda v: 2 * g.binomial(SH, np.clip((1 + v) / 2, 0, 1)) / SH - 1
    law = {'p1': x, 'p2': x ** 2, 'mix': .67 * x + .33 * x ** 2, 'lev2': x ** 2 / (1 + (AM / kw.get('xs', .12)) ** 2), 'lev1': x / (1 + AM / .12), 'none': 0 * x}
    T = np.outer(law['p1' if w in ('half', 'near') else w], sz * kw.get('k', 1))
    if w == 'half': i = g.random(N) < .5; T[:, i] = np.outer(law['p2'], sz[i])
    if w == 'near': i = X0 < np.sort(X0)[20]; T[:] = 0; T[:, i] = np.outer(law['p2'], sz[i] * kw.get('k', 1))
    if 'laps' in kw: ph = np.outer(AM / .5, g.uniform(*kw['laps'], N) * 2 * np.pi * (g.random(N) < kw.get('share', 1))); de = g.uniform(0, np.pi, N); H0 = H0 * np.exp(1j * de) * (np.cos(de) - 1j * np.sin(de) * np.cos(ph)); T = T * 0
    dr = [g.normal(0, kw.get('dr', 3), T.shape) for _ in 'XY']; m = lambda d: H0 * np.exp(1j * np.radians(T + d) - np.outer(x ** kw.get('lp', 2) * x[5] ** (2 - kw.get('lp', 2)), ls * kw.get('l', .3))); L = np.clip(g.normal(0, kw.get('lean', 0), N) + np.outer((AM / .5) ** kw.get('gp', 1), g.normal(0, kw.get('grow', 0), N)) + kw.get('same', 0) * (AM[:, None] / .5) ** kw.get('gp', 1), -.6, .6); K = 1 - np.abs(L); H = q(m(dr[0]).real * K + L) + 1j * q(m(dr[1]).imag * K - L)
    return H
def world(a):
    nm, kw, seed = a; g = np.random.default_rng(seed); H = laid(kw, g); r = word(H, g); return r[0], r[1][0], r[2][0], (r[6][4]).sum(), *r[7][:2], back(H).sum()
def pitches():
    ro = {}
    for l in open(os.path.expanduser('~/repo/papers/findings/recount_1.23/cepheus_readout_points.txt')):
        p = l.split()
        if p[0] != '#': ro.setdefault(int(p[0]), []).extend([1000 * float(p[1])] * int(p[2]))
    ro = {q: float(np.median(v)) for q, v in ro.items()}; return np.array([min(abs(ro[q] - ro[e]) for e in EM) for q in CL])
X0 = pitches()
DIST = np.array([min(abs(q // 9 - e // 9) + abs(q % 9 - e % 9) for e in EM) for q in CL]); NEARS = [np.where(DIST == d)[0] for d in np.unique(DIST)]
def load():
    z = np.load(D4 + 'lookT.npz'); r = {tuple(json.loads(k)): z[k].mean(0)[ci] for k in z.files}; return np.array([(1 - 2 * r['X', a]) - 1j * (1 - 2 * r['Y', a]) for a in AM])
WORLDS = [('no turn', dict(w='none')), ('POWER 1', dict(w='p1')), ('POWER 2', dict(w='p2')), ('MIX, two parts power 1 to one part power 2 at .06', dict(w='mix')), ('POWER 2 LEVELING past .12', dict(w='lev2')), ('POWER 2 LEVELING past .06', dict(w='lev2', xs=.06)), ('POWER 2 LEVELING past .25', dict(w='lev2', xs=.25)), ('POWER 1 LEVELING past .12', dict(w='lev1')), ('HALF THE NAMES 1, HALF 2', dict(w='half')), ('LEAK-OVER: the 20 nearest in pitch, power 2', dict(w='near')), ('LEAK-OVER: the 20 nearest in pitch, half the size', dict(w='near', k=.5)), ('POWER 1, half the size', dict(w='p1', k=.5)), ('POWER 2, half the size', dict(w='p2', k=.5)), ('POWER 1, a quarter the size', dict(w='p1', k=.25)), ('POWER 2, a quarter the size', dict(w='p2', k=.25)), ('no turn, clocks drifting 8 degrees', dict(w='none', dr=8)), ('POWER 1, clocks drifting 8 degrees', dict(w='p1', dr=8)), ('POWER 2, clocks drifting 8 degrees', dict(w='p2', dr=8)), ('no turn, readouts leaning .05', dict(w='none', lean=.05)), ('no turn, readouts leaning .1', dict(w='none', lean=.1)), ('no turn, readouts leaning .1, full loss', dict(w='none', lean=.1, l=1)), ('no turn, readouts leaning .2, full loss', dict(w='none', lean=.2, l=1)), ('POWER 1, readouts leaning .05', dict(w='p1', lean=.05)), ('POWER 2, readouts leaning .05', dict(w='p2', lean=.05)), ('POWER 1, readouts leaning .1', dict(w='p1', lean=.1)), ('POWER 2, readouts leaning .1', dict(w='p2', lean=.1)), ('TIPPED, up to half a lap at .5', dict(laps=(0, .5))), ('TIPPED, half to one and a half laps', dict(laps=(.5, 1.5))), ('TIPPED, 1 to 4 laps', dict(laps=(1, 4))), ('TIPPED, 4 to 12 laps', dict(laps=(4, 12))), ('TIPPED, 1 to 4 laps, 1 name in 5', dict(laps=(1, 4), share=.2)), ('no turn, leans growing with the tone to .1', dict(w='none', grow=.1)), ('no turn, leans growing to .2', dict(w='none', grow=.2)), ('POWER 1, leans growing to .1', dict(w='p1', grow=.1)), ('POWER 1, leans growing to .2', dict(w='p1', grow=.2)), ('POWER 2, leans growing to .1', dict(w='p2', grow=.1)), ('POWER 2, leans growing to .2', dict(w='p2', grow=.2)), *[('no turn, every readout leaning %+.1f at .5, growing as the %s of the strength' % (x, n), dict(w='none', same=x, gp=gp)) for x in (-.1, .1, -.2, .2, -.3) for gp, n in ((.5, 'root'), (.7, '.7 power'))], ('no turn, every readout leaning -.2, in step with the strength, a third of the loss', dict(w='none', same=-.2, l=.1)), ('POWER 2 at a tenth, every readout leaning -.3 as the root', dict(w='p2', k=.1, same=-.3, gp=.5)), ('POWER 2 at a tenth, every readout leaning +.3 as the root', dict(w='p2', k=.1, same=.3, gp=.5)), ('no turn, every readout leaning -.2 as the root, loss growing in step with the strength', dict(w='none', same=-.2, gp=.5, lp=1)), ('POWER 1, loss growing in step with the strength', dict(w='p1', lp=1)), ('POWER 2, loss growing in step with the strength', dict(w='p2', lp=1)), ('POWER 1, every readout leaning -.1 as the root', dict(w='p1', same=-.1, gp=.5)), ('POWER 1, every readout leaning +.1 as the root', dict(w='p1', same=.1, gp=.5)), ('POWER 1, full loss', dict(w='p1', l=1)), ('POWER 2, full loss', dict(w='p2', l=1))]
def report(H, g):
    LN, l1, l2 = lean(); w, a, s, o, t, e, keep, (n1, n2, lk) = word(H, g); (Ca, Aa, za), (Cs, As, zs) = o; d = Cs[:, P1] - Cs[:, P2]; da = Ca[:, P1] - Ca[:, P2]; gain = zs - Cs[:, [P1, P2]].min(1); L = np.abs(H) / np.abs(H[0])
    pick = np.where(gain <= 9, '-', np.where(d < -9, '1', np.where(d > 9, '2', '?')))
    f = lambda k: ', '.join('q%d' % CL[i] for i in np.where(pick == k)[0]) or 'nobody'
    print('names that turn and pick power 1, %d: %s\nnames that turn and pick power 2, %d: %s\nnames that turn and pick neither, %d: %s\nturn not past the bar, %d: %s' % ((pick == '1').sum(), f('1'), (pick == '2').sum(), f('2'), (pick == '?').sum(), f('?'), (pick == '-').sum(), f('-')))
    print('every name, biggest evidence of a turn first: pick | turn less tone off, degrees, at .03 .06 .12 .25 .5, error at .12 | strengths that cannot have wrapped | arrow kept at .03 .06 .12 .25 .5, arrow with the tone off | fit, power 1 less power 2: what cannot have wrapped, all six | steps to a tone, MHz from its own readout pitch to the closest tone | its own lean, no tone, same day')
    for i in np.argsort(-gain): print('  q%d %s | %s, %.1f | %s | %.2f %.2f %.2f %.2f %.2f, %.2f | %+.1f %+.1f | %d, %.0f | %+.2f' % (CL[i], pick[i], ' '.join('%+.1f' % v for v in t[1:, i]), e[3, i], 'to .5' if keep[5, i] else 'to .25' if keep[4, i] else 'to .12', *L[1:, i], abs(H[0, i]), d[i], da[i], DIST[i], X0[i], LN[i]))
    m = lambda v: ' '.join('%+.1f' % x for x in np.median(v, 1)); [per_unit.beside(t[k], np.abs(H[0]), 'turn less tone off, degrees, at %s' % AM[k], ids=['q%d' % q for q in CL]) for k in range(1, 6)]; print('middle turn at the five strengths, all names: %s | names that keep .25: %s (its .5 may have wrapped)' % (m(t[1:]), m(t[1:, keep[4]])))
    for nm, b in (('only what cannot have wrapped', s), ('all six, every row', a)): print('%s: best power %.1f, range %.1f to %.1f | power 1 beats a leveling power 2 by, low end %+.1f' % (nm, *b))
    b = back(H); print('sizes that come back, %d: %s' % (b.sum(), ', '.join('q%d' % CL[i] for i in np.where(b)[0]) or 'nobody'))
    print('names keeping .25: %d, keeping .5: %d | nearest in pitch turn most, dealt as strong %.4f' % (keep[4].sum(), keep[5].sum(), lk)); print('own lean over .05, no tone: %s | lean not the same in the first and last calibration by over .1: %s' % tuple(', '.join('q%d %+.2f' % (CL[i], LN[i]) for i in np.where(x)[0]) or 'nobody' for x in (abs(LN) > .05, abs(l1 - l2) > .1))); print("the meter's mark, dealt as strong: %.4f" % meter(H, g)); L, LE = shared(H); up = t[4][gain > 9]; print('one lean for every readout, from the lengths alone, at .03 .06 .12 .25 .5: %s | of the names that turn, at .25: %d go up, %d go down' % (' '.join('%+.2f (%.2f)' % (a_, b_) for a_, b_ in zip(L[1:], LE[1:])), (up > 0).sum(), (up < 0).sum())); print('beside, that shared lean taken off: ' + word0(off(H), g)[0]); print('beside, each name\'s own lean taken off: ' + word0(H - LN * (1 - 1j), g)[0]); print('THE WORD: ' + w)
if __name__ == '__main__':
    print('tone_power.py', hashlib.sha256(open(__file__, 'rb').read()).hexdigest()[:16])
    if sys.argv[1] == 'plants':
        from collections import Counter
        n = int(sys.argv[2]); b = base(); print('sizes laid, degrees at .06, from lookTri2: middle size %.1f, middle side %+.1f | contrast middle %.2f | names %d' % (np.median(abs(b[1])), np.median(b[1]), np.median(abs(b[0])), N))
        with ProcessPoolExecutor(6) as ex:
            for j, (nm, kw) in enumerate(WORLDS):
                r = list(ex.map(world, [(nm, kw, 1000 * j + i) for i in range(n)])); print('%s: %s | best power, all six %.1f, only what cannot have wrapped %.1f | names keeping .25: %d | names picking 1, 2: %d, %d | sizes that come back: %d' % (nm, dict(Counter(x[0] for x in r)), *np.median([x[1:] for x in r], 0)), flush=True)
    elif sys.argv[1] == 'rehearse':
        for nm in ('POWER 1', 'POWER 2', 'LEAK-OVER: the 20 nearest in pitch, power 2', 'TIPPED, 1 to 4 laps'): print('MADE UP, %s: the lines below are not a reading' % nm); report(laid(dict(WORLDS)[nm], np.random.default_rng(7)), np.random.default_rng(1))
    elif sys.argv[1] == 'real':
        hx = lambda f: hashlib.sha256(open(f, 'rb').read()).hexdigest()[:16]; P = H_ + '/tone_power_pass.txt'
        if not os.path.exists(P) or open(P).read().split()[:2] != [hx(__file__), hx(H_ + '/TONE_POWER_PLAN.md')]: sys.exit('REFUSED: no pass from second check holding both hashes')
        report(load(), np.random.default_rng(1))
