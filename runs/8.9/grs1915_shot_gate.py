# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

None
import functools, os, sys, warnings; warnings.filterwarnings('ignore')
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS'): os.environ.setdefault(_k, '1')
import multiprocessing as mp
import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); mode = sys.argv[1] if __name__ == '__main__' and len(sys.argv) > 1 else ''; CORES = int(sys.argv[2]) if __name__ == '__main__' and len(sys.argv) > 2 else 4
def lib(f): a = sys.argv; sys.argv = ['x', 'none', '']; N = {'__file__': H + '/' + f, '__name__': 'x'}; exec(compile(open(H + '/' + f).read(), f, 'exec'), N); sys.argv = a; return N
N = lib('grs1915_shot_light.py'); points, ends, days, floor, rest, GRID, ledger = (N[k] for k in ('points', 'ends', 'days', 'floor', 'rest', 'GRID', 'ledger')); Q = N['record']()[0]
CURVES = [n for n in N['CURVES'] if sum(len(N['releases'](i, 'fixed')) for i, _, _ in points(n)[0])]; wave = lambda n: '%s %s' % (N['WAVE'][n.split('_')[0]], N['night'](n)); nt = lambda n: n[-5:]; NIGHTS = sorted({nt(n) for n in CURVES}); JULY = ('52482', '52483'); fork = mp.get_context('fork')
VIEW, AT, STRETCH, LOW, RATIO, SANK, LONG, RELEASE, BEGUN = range(9); TAIL = {}
def table(n):
    None
    O = []
    for v, (i, t, y) in enumerate(points(n)[0]):
        u = days()[int(Q[i]['tt'])]
        for e in ends(i)[0]:
            z = e['z']; low = z['pitch'] if z else u['start'] / (1 + u['stretch'])
            if z and (Q[i]['obs'], Q[i]['a']) in N['UNSEEN'] and N['UNSEEN'][Q[i]['obs'], Q[i]['a']] == e['at']: TAIL['%s view %d @%d, the tail' % (n, i, e['at'])] = 'stretch %.2f over its last %d s' % (e['stretch'], z['length']); continue
            O.append((v, e['at'], e['stretch'], low, low / u['release'], u['release'] - low, z['length'] if z else np.nan, e['fixed'], bool(z and z['start'])))
    return np.array(O, float)
def answers(n):
    None
    P = points(n)[0]; E = table(n); O = {}; m = sum(len(t) for _, t, _ in P)
    for g in GRID:
        C = np.zeros((m, len(E))); k = 0
        for v, (i, t, y) in enumerate(P):
            L = Q[i]['b'] - Q[i]['a']; z = np.zeros(L); z[0] = 1; h = N['through'](z, g, False); h = h / h.max() if h.max() > 0 else h
            for j in np.flatnonzero(E[:, VIEW] == v): x = np.round(t).astype(int) - int(E[j, AT]); C[k:k + len(t), j] = np.where(x >= 0, h[np.clip(x, 0, L - 1)], 0)
            k += len(t)
        O[g] = (floor(P, g), C)
    return O
T = {n: table(n) for n in CURVES}; Y = {n: np.concatenate([y for _, _, y in points(n)[0]]) for n in CURVES}
K = {n: answers(n) for n in CURVES}
def fit(n, y, rule):
    None
    x0 = rule(T[n]); V = ((y - y.mean()) ** 2).sum(); best = (np.inf, None, 0.)
    for g, (B, C) in K[n].items():
        c, r = rest(B, C @ x0), rest(B, y); a = c @ c; p = max(c @ r / a, 0) if a > 1e-9 else 0.; l = (r @ r - p * p * a) / V
        if l < best[0]: best = (l, g, p)
    return best
gate = lambda s, p: (lambda e: (e[:, STRETCH] >= s) * np.maximum(e[:, STRETCH], .02) ** p)
LINE, GATE, LEAN = gate(0, 1), gate(.4, 0), gate(.4, .25); BINS = np.array([0, .03, .08, .15, .3, .45, .7, 1.1, 1.6, 9]); RB = np.array([9, 1.1, .95, .85, .75, .69, .6, .5, .4, 0.])
def heights(YY, edges, val, cs, mem, turns=60):
    None
    X = {}; have = np.array([any((np.digitize(val(T[n]), edges) - 1 == k).any() for n in dict.fromkeys(cs)) for k in range(len(edges) - 1)]); top = [k for k in range(len(edges) - 4, len(edges) - 1) if have[k]]
    for n in dict.fromkeys(cs): B, C = K[n][mem[n]]; b = np.digitize(val(T[n]), edges) - 1; G = np.array([C[:, b == k].sum(1) for k in range(len(edges) - 1)]).T; X[n] = (rest(B, G), rest(B, YY[n]), ((YY[n] - YY[n].mean()) ** 2).sum())
    a = np.zeros(len(edges) - 1); a[top] = 1.; p = {}
    for _ in range(turns):
        for n, (G, r, _) in X.items(): c = G @ a; p[n] = max(c @ r / max(c @ c, 1e-9), 0)
        a = np.linalg.pinv(sum(p[n] ** 2 * X[n][0].T @ X[n][0] / X[n][2] for n in cs), rcond=1e-8) @ sum(p[n] * X[n][0].T @ X[n][1] / X[n][2] for n in cs); s = a[top].mean() if top else 1.; a = a / s if s > 0 else a
    return a, p
def book(show=True):
    ids, used, away = [], [], {}
    for n in CURVES:
        P = points(n)[0]
        for e in T[n]:
            w = '%s view %d @%d' % (n, P[int(e[VIEW])][0], e[AT]); ids.append(w); t = P[int(e[VIEW])][1]
            if (t > e[AT]).sum() >= 3: used.append(w)
            else: away[w] = 'stretch %.2f, %d points after it' % (e[STRETCH], (t > e[AT]).sum())
    ledger('ends of a stretch with a curve running', ids + list(TAIL), used, {'fewer than 3 points of the curve after it in that view: it stays in every fit, and can say nothing': away, 'the tail of a dip already counted': TAIL}, show=show); return used
def alone(n, rule):
    None
    l, m, p = fit(n, Y[n], rule); B, C = K[n][m]; x = rule(T[n]); deep = T[n][:, STRETCH] >= .4; full = p * np.median(x[deep]) if deep.any() else np.nan; O = []
    for j in range(len(x)):
        A = np.column_stack([B, rest(B, C @ np.where(np.arange(len(x)) == j, 0, x))]); own = lambda v: v - A @ np.linalg.lstsq(A, v, rcond=None)[0]; c, r = own(C[:, j]), own(Y[n]); s = c @ c
        if s < 1e-6: O.append((np.nan, np.nan, 0., full)); continue
        a = c @ r / s; e = r - a * c; g = np.random.default_rng(j); O.append((a, np.std([c @ np.roll(e, int(k)) / s for k in g.integers(3, len(e) - 3, 400)]), s / max(C[:, j] @ C[:, j], 1e-12), full))
    return np.array(O)
if mode == 'ends':
    book(); W, L = {n: alone(n, LEAN) for n in CURVES}, {n: alone(n, LINE) for n in CURVES}
    with open(H + '/grs1915_shot_gate.tsv', 'w') as f:
        f.write('# GRS 1915+105: every stretch of the beat that ended in view with a radio or infrared curve running, and its own shot (grs1915_shot_gate.py ends). mJy, sign free, dust as the papers print it. The last four columns: the same with the memory and prices of share for share, the rule with no gate in it\n' + '\t'.join('curve view second stretch lowest_beat lowest_over_release seconds start_seen old_rule own_shot_mJy scatter_mJy share_not_shared full_shot_mJy own_shot_line scatter_line share_line full_line'.split()) + '\n')
        for n in CURVES:
            for e, o, w in zip(T[n], W[n], L[n]): f.write('\t'.join([n, str(points(n)[0][int(e[VIEW])][0]), '%d' % e[AT], '%.3f' % e[STRETCH], '%.2f' % e[LOW], '%.2f' % e[RATIO], '%.0f' % e[LONG], '%d' % e[BEGUN], '%d' % e[RELEASE]] + ['%.2f' % v for v in (*o, *w)]) + '\n')
    print('\nEACH NIGHT: what a deep dip gets there, by a yes and no at .40 with a lean past it (power .25): memory, share left')
    for n in CURVES: l, m, p = fit(n, Y[n], LEAN); print('   %-23s full shot %6.1f mJy | %s | leaves %.2f | %d ends, %d past .40' % (wave(n), W[n][0, 3], N['tell'](m), l, len(T[n]), (T[n][:, STRETCH] >= .4).sum()))
    say = lambda o: 'the curve ends first' if not o[2] else '%+5.1f +- %4.1f mJy, on a night that pays a deep one nothing (%.2f its own)' % (o[0], o[1], o[2]) if o[3] < .5 else '%+5.1f +- %4.1f of %5.1f mJy = %+.2f (%.2f its own)' % (o[0], o[1], o[3], o[0] / o[3], o[2])
    print('\nTHE ONES IN BETWEEN, stretch .30 to .75, each by itself: its own shot, one scatter, the night\'s full shot, how much of its answer no other end shares | the same with the memory and prices of share for share, which has no gate in it')
    for n in CURVES:
        for e, o, w in zip(T[n], W[n], L[n]):
            if .3 <= e[STRETCH] <= .75: print('   %-23s view %4d @%4d  stretch %.2f, lowest %.1f a second = x%.2f of the release beat, %4.0f s%-8s | %s | %s' % (wave(n), points(n)[0][int(e[VIEW])][0], e[AT], e[STRETCH], e[LOW], e[RATIO], e[LONG], '' if e[BEGUN] else ' or more', say(o), say(w)))
    print('\nBY THE STRETCH, the middle of the ends\' own shots over the night\'s full shot (half of them between), every end that has an answer in view, on the nights that pay 5 mJy or more | the same with share for share\'s memory and prices | the two nights that pay less, in mJy'); cut = np.array([0, .03, .08, .15, .3, .4, .5, .75, 1.1, 1.6, 9])
    for a, b in zip(cut, cut[1:]):
        v = [[(o[0] / o[3], o[0], nt(n)) for n in CURVES for e, o in zip(T[n], w[n]) if a <= e[STRETCH] < b and o[2] >= .2] for w in (W, L)]; far = ('51004', '50706'); q = [[x for x, _, u in z if u not in far] for z in v]; print('   %.2f to %.2f   ' % (a, b) + ' | '.join('%+.2f (%+.2f to %+.2f) of %2d' % (np.median(z), *np.quantile(z, [.25, .75]), len(z)) if z else 'none' for z in q) + ' | ' + (', '.join('%+.1f' % y for _, y, u in v[0] if u in far) or 'none'))
    print('\nlooked at: %d' % (2 * sum(len(T[n]) for n in CURVES) + len(CURVES) + 2 * (len(cut) - 1)))
SG = [0, .1, .2, .3, .35, .4, .45, .5, .6, .7, .8]; PG = [0, .25, .5, .75, 1, 1.5]
if mode == 'forms':
    book(False); S = [.1, .15, .2, .25, .3, .35, .4, .45, .5, .55, .6, .65, .7, .8, .9, 1.]; F = {'nothing thrown at all': [(None, lambda e: 0 * e[:, 0])], 'every end alike': [(None, lambda e: 0 * e[:, 0] + 1)], 'share for share: the stretch': [(None, LINE)], 'share for share: beats under the release beat': [(None, lambda e: np.maximum(e[:, SANK], 0))], 'the stretch over a rest': [(s, lambda e, s=s: np.maximum(e[:, STRETCH] - s, 0)) for s in [0] + S], 'yes and no: the stretch': [(s, gate(s, 0)) for s in S], 'yes and no: lowest beat': [(s, lambda e, s=s: 1. * (e[:, LOW] < s)) for s in (3, 3.5, 4, 4.5, 5, 5.5, 5.75, 6, 6.5, 7, 7.5, 8)], 'yes and no: lowest over the release beat': [(s, lambda e, s=s: 1. * (e[:, RATIO] < s)) for s in (.4, .45, .5, .55, .6, .65, .69, .75, .8, .85, .9, 1.)], 'yes and no: seconds it lasted': [(s, lambda e, s=s: 1. * (np.nan_to_num(e[:, LONG], nan=999) >= s)) for s in (100, 150, 200, 300, 400, 500)], 'yes and no with a lean, power .25': [(s, gate(s, .25)) for s in S], 'yes and no with a lean, power .5': [(s, gate(s, .5)) for s in S]}
    def job(a): n, f = a; return n, f, [fit(n, Y[n], r)[0] for _, r in F[f]]
    with fork.Pool(CORES) as p: R = {(n, f): o for n, f, o in p.imap_unordered(job, [(n, f) for f in F for n in CURVES], chunksize=2)}
    print('WHAT EACH RULE LEAVES of a curve (each night its own floor, price and memory; middle of the logs over 11 curves): its best number | the same, that number chosen on the other nights | curve by curve'); looked = 0
    for f in F:
        A = np.log(np.array([R[n, f] for n in CURVES])); k = A.mean(0).argmin(); cv = [A[a, A[[b for b, m in enumerate(CURVES) if nt(m) != nt(n)]].mean(0).argmin()] for a, n in enumerate(CURVES)]; looked += A.shape[1]; print('   %-46s %-5s %.3f | %.3f | ' % (f, '' if F[f][k][0] is None else F[f][k][0], np.exp(A[:, k].mean()), np.exp(np.mean(cv))) + ' '.join('%.2f' % v for v in np.exp(A[:, k])))
    print('   curves: ' + ', '.join(wave(n) for n in CURVES)); print('\nTHE GATE AND THE LEAN: gate on the stretch down, power of the stretch past it across (0 = yes and no, 1 = share for share)\n   gate  ' + ' '.join('%-6s' % p for p in PG))
    for s in SG: print('   %-5s ' % (s or 'none') + ' '.join('%.3f ' % np.exp(np.mean([np.log(fit(n, Y[n], gate(s, p))[0]) for n in CURVES])) for p in PG)); looked += len(PG)
    print('\nlooked at: %d' % looked)
if mode == 'bins':
    book(False); looked = 0; MEM = {'its memory chosen by the yes and no': {n: fit(n, Y[n], GATE)[1] for n in CURVES}, 'its memory chosen by share for share': {n: fit(n, Y[n], LINE)[1] for n in CURVES}}; g = np.random.default_rng(0); JU = [n for n in CURVES if nt(n) in JULY]
    draws = [[n for i in g.integers(0, len(NIGHTS), len(NIGHTS)) for n in CURVES if nt(n) == NIGHTS[i]] for _ in range(400)]
    for lab, val, ed, say in (('THE STRETCH (its own start beat over its lowest, less one)', lambda e: e[:, STRETCH], BINS, lambda k: '%.2f to %.2f' % (BINS[k], BINS[k + 1])), ('THE LOWEST BEAT OVER THE DAY\'S RELEASE BEAT', lambda e: -e[:, RATIO], -RB, lambda k: 'x%.2f to x%.2f' % (RB[k], RB[k + 1]))):
        w = [np.digitize(val(T[n]), ed) - 1 for n in CURVES]
        for ml, mem in MEM.items():
            a, p = heights(Y, ed, val, CURVES, mem); f = lambda cs: heights(Y, ed, val, cs, mem, 30)[0]
            with fork.Pool(CORES) as pool: globals()['_f'] = f; B = np.array([v for v in (f(cs) for cs in draws[:200]) if np.isfinite(v).all()])
            q = np.quantile(B, [.16, .84], axis=0); no, ju = f([n for n in CURVES if n not in JU]), f(JU); print('\nTHE SHOT BY %s; %s. 1 = the three deepest bins [2 in 3, nights redrawn, not proven] | ends, nights | without July 2002 | July 2002 alone' % (lab, ml))
            for k in range(len(ed) - 1): c = sum((b == k).sum() for b in w); m = len({nt(n) for n, b in zip(CURVES, w) if (b == k).any()}); j = sum((b == k).sum() for n, b in zip(CURVES, w) if n in JU); looked += 1; print('   %-15s %+.2f [%+.2f, %+.2f] | %3d, %2d | %s | %s' % (say(k), a[k], q[0][k], q[1][k], c, m, '%+.2f' % no[k] if c > j else 'none', '%+.2f' % ju[k] if j else 'none'))
            print('   the night\'s price, mJy: ' + ', '.join('%s %.0f' % (wave(n), p[n]) for n in CURVES))
    print('\nlooked at: %d' % looked)
WIN = {'infrared': ((-150, 60), (200, 700)), 'radio15': ((-300, 200), (600, 1400)), 'radio8': ((-300, 200), (600, 1400))}
if mode == 'plain':
    book(False); g = np.random.default_rng(3); O = []; print('NO MEMORY, NO FIT: the curve\'s middle after an end less its middle before (2.2 micron: 200 to 700 s after, 150 s before to 60 s after; radio: 600 to 1,400 s, 300 s before to 200 s after), less the same thing at moments of the same curve as long after a dip of .40 or more (within 150 s; none so far in the view = a kind of its own)')
    for n in CURVES:
        P = points(n)[0]; (a, b), (c, d) = WIN[n.split('_')[0]]
        def step(v, s):
            t, y = P[v][1] - s, P[v][2]; p, q = (t >= a) & (t < b), (t >= c) & (t < d); return np.median(y[q]) - np.median(y[p]) if p.sum() >= 2 and q.sum() >= 3 else np.nan
        def since(v, s): z = [s - e[AT] for e in T[n] if e[VIEW] == v and e[STRETCH] >= .4 and e[AT] < s]; return min(z) if z else np.inf
        R = [(since(v, s), step(v, s)) for v in range(len(P)) for s in range(30, int(P[v][1].max()), 30) if not any(e[VIEW] == v and e[STRETCH] >= .4 and -100 < e[AT] - s < d for e in T[n])]; R = np.array([r for r in R if np.isfinite(r[1])]).reshape(-1, 2); big = np.nanmedian([step(int(e[VIEW]), e[AT]) for e in T[n] if e[STRETCH] >= .4] or [np.nan])
        for e in T[n]:
            x = step(int(e[VIEW]), e[AT]); u = since(e[VIEW], e[AT]); later = any(f[VIEW] == e[VIEW] and f[STRETCH] >= .4 and 0 < f[AT] - e[AT] < d for f in T[n]); r = R[np.isinf(R[:, 0]) if np.isinf(u) else np.abs(R[:, 0] - u) <= 150, 1] if len(R) else []
            O.append((n, e[STRETCH], x, np.median(r) if len(r) >= 3 else np.nan, big, later))
    ledger('ends read plainly', ['%d' % k for k in range(len(O))], ['%d' % k for k, o in enumerate(O) if np.isfinite(o[2]) and np.isfinite(o[3]) and not o[5]], {'the windows or the moments beside it are not in view': {'%d' % k: 'stretch %.2f' % o[1] for k, o in enumerate(O) if not (np.isfinite(o[2]) and np.isfinite(o[3])) and not o[5]}, 'a deep one ended inside its window, so the rise is not its own': {'%d' % k: 'stretch %.2f, rise %s' % (o[1], '%.1f mJy' % o[2] if np.isfinite(o[2]) else 'not in view') for k, o in enumerate(O) if o[5]}}, show=False)
    print('   stretch        rise less its moments, over what a deep one does that night: middle (half), ends, nights')
    for a, b in ((0, .08), (.08, .15), (.15, .3), (.3, .4), (.4, .7), (.7, 1.1), (1.1, 1.6), (1.6, 9)): v = [(o[2] - o[3]) / o[4] for o in O if a <= o[1] < b and np.isfinite(o[2]) and np.isfinite(o[3]) and not o[5] and o[4] > 3]; m = len({nt(o[0]) for o in O if a <= o[1] < b and np.isfinite(o[2]) and np.isfinite(o[3]) and not o[5] and o[4] > 3}); print('   %.2f to %.2f   %s' % (a, b, '%+.2f (%+.2f to %+.2f), %d ends, %d nights' % (np.median(v), *np.quantile(v, [.25, .75]), len(v), m) if v else 'none'))
    print('   nights whose deep ones do under 3 mJy, no scale to lay them on: %s' % (', '.join(sorted({wave(o[0]) for o in O if not o[4] > 3})) or 'none')); print('\nlooked at: 8')
KIND = {'share for share': LINE, 'its root': gate(0, .5), 'yes and no with a lean': gate(.4, .5), 'yes and no': GATE}
def summary(YY):
    m = {(s, p): np.mean([np.log(fit(n, YY[n], gate(s, p))[0]) for n in CURVES]) for s in SG for p in PG}; mem = {n: fit(n, YY[n], LEAN)[1] for n in CURVES}; b = heights(YY, BINS, lambda e: e[:, STRETCH], CURVES, mem, 40)[0]; top = min(m.values())
    return dict(b=b, best=min(m, key=m.get), v=[m[0, 1] - m[.4, 0], m[0, 1] - top, min(m[s, 0] for s in SG) - top, b[5] - b[4], b[3:5].mean(), b[8] - b[6]])
def planted(a):
    kind, seed = a; g = np.random.default_rng([seed, list(KIND).index(kind)]); YY = {}
    for n in CURVES: l, m, p = fit(n, Y[n], KIND[kind]); B, C = K[n][m]; x = p * (C @ KIND[kind](T[n])); base = Y[n] - x; fl = B @ (B.T @ base); e = base - fl; L = len(e); e = np.roll(e[::-1] if g.random() < .5 else e, int(g.integers(max(L // 8, 2), L - max(L // 8, 2)))); YY[n] = fl + x + e
    return kind, summary(YY)
if mode == 'plant':
    M = 60; h = summary(Y)
    with fork.Pool(CORES) as p: W = p.map(planted, [(k, s) for k in KIND for s in range(M)], chunksize=3)
    of = lambda q, f: [f(w) for k, w in W if k == q]; print('FOUR MADE-UP HOLES on the real ends, %d a kind, each night paid as that rule pays it and wearing its own leftovers moved round\nthe shot by the stretch: the hole | ' % M + ' | '.join(KIND) + ' (middle [2 in 3])')
    for k in range(len(BINS) - 1): print('   %.2f to %.2f  %+.2f | ' % (BINS[k], BINS[k + 1], h['b'][k]) + ' | '.join('%+.2f [%+.2f, %+.2f]' % tuple(np.quantile(of(q, lambda w: w['b'][k]), [.5, .16, .84])) for q in KIND))
    for i, nm in enumerate(('share for share leaves more than a yes and no at .40 by (logs)', 'share for share leaves more than the best rule by', 'the best yes and no leaves more than the best rule by', 'the step from .30-.45 to .45-.70', 'the height at .15 to .45', 'the deepest less those of .70 to 1.10')):
        print('   %-64s hole %+.3f | ' % (nm, h['v'][i]) + ' | '.join('%s %+.3f [%+.3f, %+.3f], %d of %d as high' % (q, *np.quantile(v, [.5, .05, .95]), sum(x >= h['v'][i] for x in v), M) for q in KIND for v in [of(q, lambda w: w['v'][i])]))
    print('   the best rule (gate, power): the hole %s | ' % (h['best'],) + ' | '.join('%s: %s' % (q, ', '.join('%s %d' % (r, c) for r, c in sorted(sorted({r: [w['best'] for k, w in W if k == q].count(r) for k, w in W if k == q for r in [w['best']]}.items()), key=lambda z: -z[1])[:4])) for q in KIND)); print('\nlooked at: %d' % (len(BINS) - 1 + 7))
