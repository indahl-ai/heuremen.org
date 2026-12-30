# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
None
import sys, json, hashlib, numpy as np
sys.path.insert(0, '~/repo/DISCO/holes'); import shut_runs, above_lights as AL, above_piles as AP, touch_match as TM
sys.path.insert(0, '~/repo/checks/tools'); import qubit_columns
W = '~/work/clock/'; PASS = W + 'above_pass.txt'; SPOTS = W + 'above_spots.json'; BAR = .64
NAMES = [('marrakesh', q) for q in (22, 100, 14, 42, 154, 32, 85, 53, 97)] + [('kingston', q) for q in (145, 85, 35)] + [('fez', q) for q in (66, 74, 129)]; CTRL = [('kingston', q) for q in (14, 22, 142)]
def sort(p, x, s0, third): k = AP.piles(p, x, s0); k[(k == 2) & (abs(x - third) >= abs(x - 1))] = 3; return k
def lit(c): return [AL.lights(r, c) for r in AL.RUNS]
def freeze():
    o = {}
    for c in AL.CHIPS:
        D = lit(c); E = D[0][0]
        for e in E:
            a = E.index(e); v = [(p[:, -1, a], x[:, a], AP.piles(p[:, :, a], x[:, a], d[1][a])) for d in D for _, _, p, x in d[3]]; L, X = (np.concatenate([t[i][t[2] == 2] for t in v]) for i in (0, 1))
            if len(L): m = lambda u: complex(np.median(u.real), np.median(u.imag)); b, f = m(L), m(X); o['%s %d' % (c, e)] = [float(v) for v in (b.real, b.imag, f.real, f.imag, len(L), min(1 / d[1][a] for d in D), abs(b - 1) / D[0][2][a])]
    t = json.dumps(o); open(SPOTS, 'w').write(t); return o
def gather(c, names):
    sp = json.load(open(SPOTS)); D = lit(c); E = D[0][0]; o = {}
    for e in names: a = E.index(e); t = sp.get('%s %d' % (c, e), [1, 1, 1, 1]); th = complex((t[0] + t[2]) / 2, (t[1] + t[3]) / 2); o[e] = [(r, i, m, sort(p[:, :, a], x[:, a], d[1][a], th), abs(p[:, :, a]) > 4 * d[1][a]) for r, d in enumerate(D) for i, m, p, x in d[3]]
    return o
def fit(cells, pile):
    A, y = [], []
    for st, k, b, k2, b2 in cells:
        m = k == pile; s = np.arange(len(k)) // 300; h = np.bincount(s[m], minlength=s[-1] + 1).astype(float)
        if not m.any(): continue
        z = lambda kk, bb: (h * np.bincount(s, np.where(kk == 0, bb, 0), minlength=len(h)) / np.maximum(np.bincount(s, kk == 0, minlength=len(h)), 1)).sum() / h.sum()
        own, oth = z(k, b), z(k2, b2); X, Y = (own, oth) if st == 'XX' else (oth, own); A.append(((X, -Y) if st == 'XX' else (Y, X), m.sum())); y.append(b[m].mean(0))
    if len(A) < 2: return None
    w = np.array([n for _, n in A], float); A = np.array([a for a, _ in A]); G = (A.T * w) @ A
    if np.linalg.cond(G) > 50: return None
    C = np.linalg.inv(G); return C @ (A.T * w) @ np.array(y), C
def square(r): K, C = r; return K @ K - np.trace(C), (4 * K @ C @ K + 2 * np.trace(C @ C)) ** .5
def fit_row(P, B, N, p):
    pair = {}; [pair.setdefault((r, m['copy']), {}).__setitem__(m['setting'], q) for q, (r, i, m, k, u) in enumerate(P) if m['N'] == N]; return fit([(st, P[d[st]][3], B[d[st]], P[d[ot]][3], B[d[ot]]) for d in pair.values() for st, ot in (('XX', 'YY'), ('YY', 'XX'))], p)
def light(P, bits, piles=(1, 2)):
    pair = {}; [pair.setdefault((r, m['N'], m['copy']), {}).__setitem__(m['setting'], q) for q, (r, i, m, k, u) in enumerate(P)]; rows = {}
    for n, B in bits.items():
        for N in (4, 8):
            cells = [(st, P[d[st]][3], B[d[st]], P[d[ot]][3], B[d[ot]]) for (r, NN, cp), d in pair.items() if NN == N for st, ot in (('XX', 'YY'), ('YY', 'XX'))]; f = [fit(cells, p) for p in piles]
            if all(v is not None for v in f): rows[n, N] = f
    if not rows: return None, rows
    w = {k: 1 / sum(np.trace(f[1] @ f[1]) + np.trace(f[1]) for f in v) for k, v in rows.items()}; T = sum(w.values()); return [(sum(w[k] * square(v[i])[0] for k, v in rows.items()) / T, sum((w[k] * square(v[i])[1]) ** 2 for k, v in rows.items()) ** .5 / T) for i in range(len(piles))], rows
def word(r):
    if r is None: return "CAN'T TELL"
    (o, eo), (a, ea) = r; d, ed = o - a, (eo ** 2 + ea ** 2) ** .5; low = a < BAR - 2 * ea
    return 'ABOVE TAKES IT' if low and d > 3 * ed else 'STAYS WHOLE' if a > BAR + 2 * ea else 'PLAIN 1 TAKES IT TOO' if low and o < BAR - 2 * eo and abs(d) < .15 - 2 * ed + 1e-9 else "CAN'T TELL"
def overall(R):
    ws = [word(r) for r in R.values()]; d = np.array([r[0][0] - r[1][0] for r in R.values() if r]); f = lambda v: (v.mean(0), v.std(ddof=1) / len(v) ** .5); m, e = f(d); lo = [f(np.delete(d, i)) for i in range(len(d))]; g, o = ws.count('ABOVE TAKES IT'), ws.count('STAYS WHOLE') + ws.count('PLAIN 1 TAKES IT TOO')
    w = ('OURS HOLDS' if m > 3 * e and all(a > 2 * b for a, b in lo) and g > o else 'OURS LOSES' if m < .1 - 2 * e or (o > g and o + g >= 3) else "CAN'T TELL"); against = [k for k, x in zip(R, ws) if x in ('STAYS WHOLE', 'PLAIN 1 TAKES IT TOO')]; ours = [k for k, x in zip(R, ws) if x == 'ABOVE TAKES IT']; nm = lambda v: ', '.join('%s q%d' % k for k in v)
    return w + (', SPLIT BY NAME (ABOVE TAKES IT: %s)' % nm(ours) if w == 'OURS LOSES' and g >= 2 else ', SPLIT BY NAME (against: %s)' % nm(against) if w == 'OURS HOLDS' and o else ''), m, e, lo
def near(c, e, S): return sorted(n for n in TM.NB[e] if n in S)
if __name__ == '__main__':
    a = sys.argv[1]
    if a == 'freeze':
        o = freeze(); froze = set()
        for k, v in sorted(o.items()): good = v[4] >= 70 and v[5] >= 4.5 and v[6] >= 1.5 and abs(complex(v[0] - v[2], v[1] - v[3])) < .15; froze |= {tuple(k.split())} if good else set(); print('%-14s spot %.2f%+.2fi, after the flip %.2f%+.2fi | %5d shots | gap %.1f | %.1f spreads off 1 | %s' % (k, *v, 'FROZEN' if good else 'no third spot'))
        assert froze == {(c, str(q)) for c, q in NAMES}, 'the name list must be exactly the lights the freeze passed'
    if a == 'counts':
        D_S = {c: json.load(open(AL.R + 'flipcheck_run/flipjob_ibm_%s.json' % c))['S'] for c in AL.CHIPS}
        for c in AL.CHIPS:
            G = gather(c, [q for d, q in NAMES + CTRL if d == c])
            for e, P in G.items(): print('%-9s q%-4d ABOVE %5d | ONE %5d | ZERO %5d | REST %5d%s' % (c, e, *[sum(int((k == p).sum()) for *_, k, u in P) for p in (2, 1, 0, 3)], ' | control' if (c, e) in CTRL else '') + ' | wired neighbors %s' % near(c, e, D_S[c]))
    if a == 'plant':
        G = {(c, e): P for c in AL.CHIPS for e, P in gather(c, [q for d, q in NAMES if d == c]).items()}
        for w, kind in enumerate(('nothing goes', 'above takes it, plain 1 does not', 'above takes half of it', 'both take it', 'above only turns it, 60 degrees', 'above turns it by when it left', 'above takes it, but not for q154', 'one light in three', 'time up takes it, whichever spot')):
            g = np.random.default_rng([95, w]); al, ws = [], {k: [] for k in NAMES}
            for _ in range(int(sys.argv[2])):
                R = {}
                for q, (key, P) in enumerate(G.items()):
                    bits = {}
                    for n in (0, 1):
                        ph = {}; B = []
                        for r, i, m, k, u in P:
                            t = ph.setdefault((r, m['N'], m['copy']), g.uniform(0, 2 * np.pi)); K = np.ones(len(k), complex); hit = {'nothing goes': 1, 'above takes it, plain 1 does not': .3, 'above takes half of it': .7, 'both take it': .3, 'above only turns it, 60 degrees': np.exp(1j * np.pi / 3), 'above takes it, but not for q154': 1 if key == ('marrakesh', 154) else .3, 'one light in three': .3 if q % 3 == 0 else 1, 'time up takes it, whichever spot': 1}.get(kind)
                            K[k == 2] = np.exp(1j * .6 * (m['N'] - u.argmax(1)))[k == 2] if hit is None else hit
                            if kind == 'both take it': K[k == 1] = .3
                            if kind.startswith('time up'): K = .85 ** (u.sum(1) * (k > 0)).astype(complex)
                            v = .6 * np.exp(1j * t) * K; B.append(np.where(g.random(len(k)) < (1 + (v.real if m['setting'] == 'XX' else v.imag)) / 2, 1., -1.))
                        bits[n] = B
                    R[key] = light(P, bits)[0]; ws[key].append(word(R[key]))
                al.append(overall(R)[0].split(' (')[0])
            print('%s, %d worlds | %s' % (kind, len(al), ', '.join('%s %d' % (t, al.count(t)) for t in sorted(set(al))))); [print('    %-9s q%-4d %s' % (*k, ', '.join('%s %d' % (t, v.count(t)) for t in sorted(set(v))))) for k, v in ws.items()]; sys.stdout.flush()
    if a in ('open', 'rehearse'):
        h = hashlib.sha256(open(__file__, 'rb').read()).hexdigest()[:16]
        if a == 'open':
            try: ok = h in open(PASS).read()
            except FileNotFoundError: ok = False
            if not ok: print('SHUT: %s has not been passed; nothing opened' % h); sys.exit()
        else: fake = sys.argv[2]; assert fake in ('none', 'above'); print('REHEARSAL, %s. EVERY NEIGHBOR POINT BELOW IS MADE UP' % ('nothing goes' if fake == 'none' else 'above takes it')); rng = np.random.default_rng([96, fake == 'above'])
        R = {}; marks = []; say = lambda f: '%.2f long, turned %+.0f' % (max(square(f)[0], 0) ** .5, np.degrees(np.arctan2(f[0][1], f[0][0]))); one = lambda P, bits, p: (light(P, bits, (p,))[0] or [None])[0]; num = lambda t: '%.2f +- %.2f' % t if t else 'too few'
        past = lambda g: any(x and x[0] > .5 and x[0] > 2.5 * x[1] for x in g[1][2])
        for c in AL.CHIPS:
            G = gather(c, [q for d, q in NAMES + CTRL if d == c]); J = []
            for r in AL.RUNS:
                j, z = json.load(open(AL.R + '%s/flipjob_ibm_%s.json' % (r, c))), np.load(AL.R + '%s/flipraw_ibm_%s.npz' % (r, c)); qubit_columns.check(j, z); C = [np.concatenate([z['c_%d' % i] for i, m in enumerate(j['meta']) if m.get('state') == t]) for t in '01']; p, q = map(AL.mid, C); J.append((j, z, p, q, *[np.median(abs((v - p) / (q - p) - t), 0) / 1.1774 for t, v in enumerate(C)]))
            S = J[0][0]['S']; made = {}
            if a == 'rehearse':
                own = {n: e for e in G for n in near(c, e, S)}
                for r in (0, 1):
                    pile = {e: {i: k for rr, i, m, k, u in P if rr == r} for e, P in G.items()}; ph = {}
                    for i, m in enumerate(J[r][0]['meta']):
                        if m.get('arm') != 'S': continue
                        t = ph.setdefault((m['mode'], m['N'], m['copy']), rng.uniform(0, 2 * np.pi, len(S))); f = np.cos if m['setting'] == 'XX' else np.sin; w = np.empty((3000, len(S)), complex)
                        for b, n in enumerate(S):
                            K = np.ones(3000)
                            if fake == 'above' and n in own and m['mode'] == 'M': K[pile[own[n]][i] == 2] = .3
                            up = rng.random(3000) > (1 + .6 * f(t[b]) * K) / 2; w[:, b] = up + np.where(up, J[r][5][n], J[r][4][n]) * (rng.normal(size=3000) + 1j * rng.normal(size=3000))
                        made[r, i] = w
            def pts(r, i, n):
                j, z, p, q, s0, s1 = J[r]; assert qubit_columns.names(j, j['meta'][i]) == S
                return made[r, i][:, S.index(n)] if a == 'rehearse' else (z['fin_%d' % i][:, S.index(n)] - p[n]) / (q[n] - p[n])
            def bit(r, i, n): return np.where(pts(r, i, n).real > .5, -1., 1.)
            def dark(n): return min(np.mean([np.hypot(*[np.mean([bit(r, i, n).mean(0) for i, m in enumerate(J[r][0]['meta']) if m.get('mode') == 'D' and m['N'] == N and m['copy'] == cp and m['setting'] == st]) for st in ('XX', 'YY')]) for r in (0, 1) for cp in (0, 1)]) for N in (4, 8))
            def guard(P, n):
                V = [(pts(r, i, n), k, J[r][4][n], J[r][5][n]) for r, i, m, k, u in P]; o = {}
                for p in (0, 1, 2): v, s0, s1 = np.concatenate([x[k == p] for x, k, _, _ in V]), np.concatenate([np.full((k == p).sum(), a0) for _, k, a0, _ in V]), np.concatenate([np.full((k == p).sum(), a1) for _, k, _, a1 in V]); up = v.real > .5; o[p] = ((abs(v) > 3 * s0) & (abs(v - 1) > 3 * s1)).mean(0) if len(v) else np.nan, [(np.median(t.real) + 1j * np.median(t.imag), len(t), s.mean(0)) if len(t) else None for t, s in ((v[~up], s0[~up]), (v[up], s1[up]))]
                return o, {p: [(abs(x[0] - y[0]) / y[2], 1.57 / x[1] ** .5) if x else None for x, y in zip(o[p][1], o[0][1])] for p in (1, 2)}
            for e, P in G.items():
                live = {n: dark(n) for n in near(c, e, S)}; bits = {n: [bit(r, i, n) for r, i, m, k, u in P] for n, d in live.items() if d > .3}; res, rows = light(P, bits); ctrl = (c, e) in CTRL; cnt = [sum(int((k == p).sum()) for *_, k, u in P) for p in (2, 1)]; gd = {n: guard(P, n) for n in bits}; bad = [n for n, (o, sh) in gd.items() if any(x and x[0] > .5 for x in sh[2])]
                if not ctrl: R[c, e] = res; marks += [(c, e, '' if any(past(gd[n]) for n in bad) else ' (luck could do it)')] if bad else []
                print('%s q%d %s | ABOVE %d, ONE %d | KEPT squared with ABOVE %s, with ONE %s | lights-off arrows %s%s' % (c, e, 'control, no word' if ctrl else 'WORD: ' + word(res), *cnt, num(one(P, bits, 2)) + (' (only %d shots)' % cnt[0] if cnt[0] < 70 else ''), num(one(P, bits, 1)), ', '.join('q%d %.2f' % t for t in live.items()), ' | COULD BE THE READING: ' + ', '.join('q%d%s' % (n, '' if past(gd[n]) else ' (few shots: luck alone moves it this far)') for n in bad) if bad else ''))
                every = {n: [bit(r, i, n) for r, i, m, k, u in P] for n in live}; print('    with every neighbor in, faint ones too: ABOVE %s, ONE %s' % (num(one(P, every, 2)), num(one(P, every, 1))))
                if res: print('    scored on rows where both piles fit: ABOVE %s, ONE %s' % (num(res[1]), num(res[0])))
                for n in bits:
                    for N in (4, 8): f = [fit_row(P, bits[n], N, p) for p in (2, 1)]; print('    q%d, %d flashes: with ABOVE %s | with ONE %s' % (n, N, *(say(v) if v else 'too few' for v in f)))
                    o, sh = gd[n]; show = lambda v: '%+.2f%+.2fi' % (v[0].real, v[0].imag) if v else 'none'; print('    q%d reading guard: far from both spots, light in ZERO %.4f, ONE %.4f, ABOVE %.4f | its 0 and 1 clouds, ZERO %s %s, ONE %s %s, ABOVE %s %s | moved with ABOVE, in spreads (luck gives about) %s' % (n, *(o[p][0] for p in (0, 1, 2)), *(show(v) for p in (0, 1, 2) for v in o[p][1]), ', '.join('%.2f (%.2f)' % x if x else 'none' for x in sh[2])))
                for lab, g in (('yes, START', lambda u: u[:, 0]), ('no, LATER', lambda u: ~u[:, 0])): Q = [(r, i, m, np.where((k == 0) | ((k == 2) | (k == 1)) & g(u), k, 3), u) for r, i, m, k, u in P]; print('    out at the first flash: %s | ABOVE %d, ONE %d | KEPT squared ABOVE %s, ONE %s' % (lab, *[sum(int(((k == p) & g(u)).sum()) for *_, k, u in P) for p in (2, 1)], *(num(one(Q, bits, p)) for p in (2, 1))))
                q = np.sum([[(u[:, t] & ~u[:, t + 1] & u[:, t + 2]).sum(), (u[:, t] & u[:, t + 2]).sum()] for *_, u in P for t in range(u.shape[1] - 2)], 0); print('    miss rate, not out between two outs: %d of %d' % tuple(q))
        w, m, e, lo = overall(R); print('ALL %d LIGHTS: %s | ONE less ABOVE %+.2f +- %.2f | least with one out %+.2f +- %.2f | marked COULD BE THE READING: %s' % (len(R), w, m, e, *min(lo, key=lambda t: t[0] / t[1]), ', '.join('%s q%d%s' % k for k in marks) or 'none'))
