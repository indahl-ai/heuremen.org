# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
None
import sys, json, hashlib, numpy as np
sys.path.insert(0, '~/repo/DISCO/holes'); import shut_runs, calib as CB
sys.path.insert(0, '~/repo/checks/tools'); import qubit_columns
R = '~/repo/arxiv_one_readout/'; PASS = '~/work/clock/match_pass.txt'; BAR = .081
FILES = (('control_run', 0), ('control_run', 1), ('pairs_repeat', 0), ('pairs_repeat', 1)); PILES = ('START', 'LATE', 'STILL')
stored = lambda j: [q for p in j['pairs'] for q in p] + list(j['singles'])
def load(d, c): j, z = json.load(open(R + '%s/pairsjob_ibm_marrakesh_copy%d.json' % (d, c))), np.load(R + '%s/pairsraw_ibm_marrakesh_copy%d.npz' % (d, c)); qubit_columns.check(j, z); return j, z
def at(j, mode, N): return next(i for i, m in enumerate(j['meta']) if m['arm'] == 'P' and m['mode'] == mode and m['N'] == N and m['K'] == 39 and m['setting'] == 'ZZ')
def seat(j, z, key, order, q): return CB.place(CB.reading(z, key, order, q), CB.spots(z, j['meta'], q))
def pile(j, z, light, N):
    s = np.stack([seat(j, z, 'm%d_%d' % (k, at(j, 'M', N)), j['E'], light).real > .5 for k in range(N)], 1); return np.where(s[:, 0], 0, np.where(s.any(1), 1, 2))
def rings(j, z, q):
    i = next(i for i, m in enumerate(j['meta']) if m.get('state') == '0'); r = abs(CB.place(CB.Tag(q, z['c_%d' % i][:, q]), CB.spots(z, j['meta'], q))); return np.quantile(r, .9), np.quantile(r, .99)
def judge(m, n, day):
    e2 = (1 - m ** 2) / np.maximum(n, 1); d = m[:, 1] - m[:, 2]; v = e2[:, 1] + e2[:, 2]; f = lambda k: (float((d[k] / v[k]).sum() / (1 / v[k]).sum()), float((1 / v[k]).sum() ** -.5)); al = np.arange(len(d)); D, e = f(al)
    lo = [f(al[al != k]) for k in al]; days = [f(al[day == t])[0] for t in (0, 1)]
    return ('THEY LOSE THEIR MATCH' if D < -BAR - 2 * e and max(days) < 0 and all(a < -2 * b for a, b in lo) else 'THEY KEEP IT' if D > -BAR + 2 * e else "CAN'T TELL"), D, e, d, v ** .5, lo, days
def order_check(files):
    ok = True
    for (d, c), (j, z) in files:
        S = stored(j); i = at(j, 'D', 4); b = np.stack([1 - 2. * (seat(j, z, 'fin_%d' % i, S, q).real > .5) for q in S], 1); nP = 2 * len(j['pairs']); o = [(b[:, k] * b[:, k + 1]).mean(0) for k in range(0, nP, 2) if 23 not in S[k:k + 2]]; sh = [(b[:, k] * b[:, k + 1]).mean(0) for k in range(1, nP - 1, 2) if not {23, 24} & set(S[k:k + 2])]
        holds = np.median(o) > .5 and abs(np.median(sh)) < .2; ok &= bool(holds); print('order check, dark ZZ, %s copy %d: %d other pairs, middle match %+.2f, %d of them over .5; shifted by one %+.2f' % (d, c, len(o), np.median(o), sum(x > .5 for x in o), np.median(sh)))
    return ok
def show(files, pair, light, N, word, raw=False):
    m, n, rows = [], [], []
    for (d, c), (j, z) in files:
        S = stored(j); p = pile(j, z, light, N); P = [seat(j, z, 'fin_%d' % at(j, 'M', N), S, q) for q in pair]; b = [1 - 2. * (x.real > .5) for x in P]; s = b[0] * b[1]; m.append([s[p == k].mean(0) if (p == k).any() else 0 for k in range(3)]); n.append([(p == k).sum() for k in range(3)])
        D = [1 - 2. * (seat(j, z, 'fin_%d' % at(j, 'D', N), S, q).real > .5) for q in pair]; rows.append((p, P, b, (D[0] * D[1]).mean(0), [rings(j, z, q) for q in pair]))
    m, n = np.array(m, float), np.array(n, float); w, D, e, d, de, lo, days = judge(m, n, np.array([0, 0, 1, 1]))
    print('q%d-q%d by q%d, %d flashes | drop %+.3f +- %.3f | 21 October %+.3f, 22 October %+.3f | %s' % (*pair, light, N, D, e, *days, 'WORD: ' + w if word else 'beside, no word'))
    for k, ((dr, c), _) in enumerate(files): print('    %-12s copy %d  match: START %+.3f  LATE %+.3f  STILL %+.3f  dark %+.3f | drop %+.3f +- %.3f | left out, the rest say %+.3f +- %.3f | shots %s' % (dr, c, *m[k], rows[k][3], d[k], de[k], *lo[k], n[k].astype(int).tolist()))
    if raw:
        for t in range(3):
            g = lambda f: np.concatenate([f(r)[r[0] == t] for r in rows]); same = g(lambda r: r[2][0] * r[2][1]); near = [g(lambda r: np.minimum(abs(r[1][h]), abs(r[1][h] - 1)) / 1) for h in (0, 1)]; clean = g(lambda r: np.all([np.minimum(abs(r[1][h]), abs(r[1][h] - 1)) < r[4][h][0] for h in (0, 1)], 0)); off = [g(lambda r: np.minimum(abs(r[1][h]), abs(r[1][h] - 1)) > r[4][h][1]) for h in (0, 1)]; one = [g(lambda r: r[2][h] < 0) for h in (0, 1)]
            bad = same < 0; k = max(len(same), 1); print('    %-5s %6d shots | reads 1: q%d %.3f, q%d %.3f | OFF both spots: q%d %.3f, q%d %.3f | different %.3f | of the different ones: both CLEAN %.2f, q%d OFF %.2f, q%d OFF %.2f | match in shots where both are CLEAN %+.3f (%d shots), in the rest %+.3f (%d)' % (PILES[t], len(same), pair[0], one[0].mean(0), pair[1], one[1].mean(0), pair[0], off[0].mean(0), pair[1], off[1].mean(0), bad.mean(0), clean[bad].mean(0), pair[0], off[0][bad].mean(0), pair[1], off[1][bad].mean(0), same[clean].mean(0), clean.sum(), same[~clean].mean(0), (~clean).sum()))
    return w
def everything(files):
    if not order_check(files): print('ORDER CHECK FAILED: no word'); return 'NO WORD'
    w = show(files, (23, 24), 22, 4, True, True); show(files, (23, 24), 22, 2, False, True); show(files, (23, 24), 119, 4, False); show(files, (23, 24), 119, 2, False); show(files, (20, 21), 22, 4, False, True); return w
def made(kind, g):
    o = []
    for f in FILES:
        j = json.load(open(R + '%s/pairsjob_ibm_marrakesh_copy%d.json' % f)); S = stored(j); E = j['E']; z = {}; c0 = g.normal(0, 5, 156) + 1j * g.normal(0, 5, 156); c1 = c0 + 4 * np.exp(1j * g.uniform(0, 6.28, 156)); pt = lambda b, q: c0[q] + (c1 - c0)[q] * b + (g.normal(0, .7, b.shape) + 1j * g.normal(0, .7, b.shape))
        for i, x in enumerate(j['meta']):
            if x['arm'] == 'CAL': z['c_%d' % i] = pt(np.full((2000, 156), float(x['state'])), np.arange(156))
        for N in (2, 4):
            for mode in 'DM':
                i = at(j, mode, N); s = np.zeros((4000, N, 39), bool); s[:, 0] = g.random((4000, 39)) < .05
                for k in range(1, N): s[:, k] = s[:, k - 1] | (g.random((4000, 39)) < .018)
                late = ~s[:, 0, E.index(22)] & s[:, :, E.index(22)].any(1); b = (g.random((4000, 117)) < .5).astype(float)
                for a in range(0, 2 * len(j['pairs']), 2): b[:, a + 1] = np.where(g.random(4000) < .135, 1 - b[:, a], b[:, a])
                hit = late & (g.random(4000) < .11) if mode == 'M' else np.zeros(4000, bool); a = S.index(23)
                if kind == 'changed': b[hit, a] = 1 - b[hit, a]
                P = pt(b, np.array(S))
                if kind == 'knocked off': h2 = late & (g.random(4000) < .22) if mode == 'M' else hit; P[h2, a] = c0[23] + (c1 - c0)[23] * (1.2 + 1.2j) + g.normal(0, .7, h2.sum())
                z['fin_%d' % i] = P
                if mode == 'M': [z.__setitem__('m%d_%d' % (k, i), pt(s[:, k].astype(float), np.array(E))) for k in range(N)]
        o.append((f, (j, z)))
    return o
if __name__ == '__main__':
    a = sys.argv[1]; g = np.random.default_rng(406)
    if a == 'plant':
        print('400 made-up worlds each, 4 files of 4,000 shots, never-up match .729, late share .054'); nl, ns = 216, 3580
        for nm, dr in (('no drop', (0,) * 4), ('a quarter of the drop seen', (-.04,) * 4), ('half', (-.081,) * 4), ('the drop seen, any maker: a bit really changed, q23 misread, or one hit on q22 and q23', (-.162,) * 4), ('one and a half times it', (-.243,) * 4), ('one file carries it all', (-.65, 0, 0, 0)), ('only on 21 October', (-.162, -.162, 0, 0))):
            w = []
            for _ in range(400): m = np.array([[.6, 2 * g.binomial(nl, (1.729 + x) / 2) / nl - 1, 2 * g.binomial(ns, 1.729 / 2) / ns - 1] for x in dr]); w.append(judge(m, np.array([[200, nl, ns]] * 4), np.array([0, 0, 1, 1]))[0])
            print('%-90s LOSE %3d | KEEP %3d | CAN\'T TELL %3d' % (nm, w.count('THEY LOSE THEIR MATCH'), w.count('THEY KEEP IT'), w.count("CAN'T TELL")))
    if a == 'dry':
        for kind, want in (('nothing', ('THEY KEEP IT', "CAN'T TELL")), ('changed', ('THEY LOSE THEIR MATCH', "CAN'T TELL")), ('knocked off', ('THEY LOSE THEIR MATCH', "CAN'T TELL"))): print('MADE-UP WORLD:', kind); assert everything(made(kind, g)) in want
        print('MADE-UP SHOTS ONLY. The whole opening ran, and no world gave the opposite word.')
    if a == 'open':
        h = hashlib.sha256(open(__file__, 'rb').read()).hexdigest()[:16]
        try: ok = h in open(PASS).read()
        except FileNotFoundError: ok = False
        if not ok: print('SHUT: %s has not been passed; nothing opened' % h); sys.exit()
        everything([(f, load(*f)) for f in FILES])
