# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

""
import json, os, sys
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS', 'MKL_NUM_THREADS'): os.environ[_k] = '1'
import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); mode = (sys.argv[1:] or ['read'])[0]; keep = sys.argv; sys.argv = ['x', 'none']; lg = np.log10; ten = lambda v: 10. ** np.asarray(v)
def ex(f):
    t = open(H + '/' + f).read(); d = {'__file__': H + '/' + f, '__name__': 'x'}
    if f == 'ah46_ledger.py': a = 'a / (got * on * w).sum(1) / .05'; assert t.count(a) == 1; t = t.replace(a, 'a / np.maximum((due * pre * w).sum(1) * .05, 1e-12)')
    exec(compile(t, f, 'exec'), d); return d
FD = ex('fall_days.py')['fall_days']; L = ex('ah46_ledger.py'); COV, LEG, T0, BIG = L['COV'], L['LEG'], L['T0'], L['BIG']; G, J8, J13 = 'GX 339-4 2010/11', 'MAXI J1820+070 2018', 'MAXI J1348-630 2019'
SET = H + '/ah46_ledger_rest_set.json'; OUT = 'ah46_ledger_rest_cover_out.txt'
DAYS = {4: 'missing, share of what was due while held', 3: 'missing, share of all due over the fall', 5: 'days to the line', 6: 'came back over the line, share of all due over the fall', 7: 'times the line after'}; BEATS = {12: 'missing, share of what was due while held', 10: 'returned over missing', 11: 'missing, share of all due over the fall', 13: 'thousand beats to the line', 14: 'came back over the line, share of all due over the fall'}
RUL = {(G, 'our days'): None, (J8, 'our days'): None, (J13, 'our days'): None, (G, 'own beats, in the band'): 'plain', (G, 'own beats, no top edge'): 'slid', (J8, 'own beats, its printed humps'): 'as filed'}; WAY = {}
def way(r):
    if r not in WAY: E = ex('ah46_every_row.py'); n = 'GX339-4 2011'; WAY[r] = E['path'](n, [True] * len(E['ROWS'][n]), r)
    return WAY[r]
SELF = [H + '/' + f for f in ('ah46_ledger_rest.py', 'ah46_ledger_rest_set.json', 'fall_days.py', 'ah46_ledger.py', 'ah46_data.py', 'ah49_path.py', 'raw/ah49/rows.npz', 'raw/ah49/slid.npz', 'raw/ah46/returns.tsv')]
asks = lambda key: DAYS if key[1] == 'our days' else BEATS; NAME = lambda key: ('ah46-ledger-rest %s %s' % key).replace(' ', '-').replace('/', '-').replace('+', 'p').replace(',', '')
q3 = lambda v: np.percentile(v, [50, 2.5, 97.5]); f3 = lambda q, f='%.2f': (f + ' [' + f + ', ' + f + ']') % tuple(q); wide = lambda q, w: np.array([q[0], q[0] - w * (q[0] - q[1]), q[0] + w * (q[2] - q[0])]); need = lambda q, t: (t - q[0]) / max(q[2] - q[0], 1e-9) if t > q[0] else (q[0] - t) / max(q[0] - q[1], 1e-9)
def beat(key, g=None):
    n, w = key; d = LEG[n]
    if RUL[key] in (None, 'as filed'): return d['beat']
    t = d['down'][0] - 3.3 + np.arange(0, 70, .25); p, X = way(RUL[key]); return t, ten(p.mean(X(t)) if g is None else p.at(X(t), 1, g)[0])
def book(key, rt, ry, ab, g=None, re=None, b='mid', t0=None):
    n = key[0]; d = LEG[n]; old = d['beat'], d['down']; d['beat'] = beat(key) if isinstance(b, str) else b
    if t0 is not None: d['down'] = (t0, old[1][1])
    try: return L['book'](n, BIG[n], rt, ry, ab, 1., g, re)
    finally: d['beat'], d['down'] = old
def plant(a):
    key, w, shape, f, seed, m = a; n = key[0]; g = np.random.default_rng([seed, list(RUL).index(key), w, shape == 'slope', int(10 * f), 61]); d = LEG[n]; band = BIG[n]; v, me = L['rise'](n, band); l_, x0 = L['line'](v, me, g, 240); ab = np.median(l_, 1); cur = lambda x: ab[0] + ab[1] * (x - x0) + ab[2] * (x - x0) ** 2; rt, _, re = L['fall'](n); x = d['x'][band]; s = ab[3]; lx = lambda u: np.interp(u, x[0][x[1] > 0], lg(x[1][x[1] > 0])); ask = list(asks(key)); T, O = [], []; fine = np.arange(rt[0], rt[-1] + .01, .05); mid = beat(key)
    for _ in range(m):
        t0 = g.uniform(*T0[n]); true_b = beat(key, g); up = lambda t: np.clip((t - t0 - w / 2) / max(w, .1), 0, 1) if shape == 'slope' else (t >= t0 + w) * 1.
        def wave(t): now = ten(cur(lx(t))); then = ten(cur(lx(np.maximum(t - w, t0)))); return now * (.03 + .97 * up(t)) + f * (t > t0 + 1.5 * w) * np.maximum(then - now, 0)
        T.append(book(key, fine, lg(np.maximum(wave(fine), 1e-9)), (ab[:, None], x0), b=true_b, t0=t0)[ask, 0]); y = lg(np.maximum(wave(rt), 1e-9)) + g.normal(0, np.hypot(re, s)); u = v.copy(); u[1] = cur(v[0]) + np.array([0 if i == me else np.median((v[1] - cur(v[0]))[v[3] == i]) for i in v[3]]) + g.normal(0, np.hypot(v[2], s)); R = book(key, rt, y, L['line'](u, me, g, 240), g, re, b=mid); O.append([q3(R[i]) for i in ask])
    return key, np.array(T), np.array(O), seed, w
CASE = [(0, 'step', 0.)] + [(w, s, f) for w in (4, 8, 13) for s in ('step', 'slope') for f in (0., .6)]
def main():
    from concurrent.futures import ProcessPoolExecutor
    if mode in ('practice', 'cover'):
        seeds, m = ((61,), 30) if mode == 'practice' else ((7, 8), 40); W = json.load(open(SET)) if mode == 'cover' else {}
        if mode == 'cover': [COV['plan'](NAME(k), SELF, [(a, s) for a in asks(k).values() for s in seeds], OUT) for k in RUL]
        jobs = [(k, w, s, f, q, m) for k in RUL for w, s, f in CASE for q in seeds]
        with ProcessPoolExecutor(4) as p: P = list(p.map(plant, jobs, chunksize=2))
        print("HOLDS OF 0, 4, 8 AND 13 DAYS planted on the real radio days: read less true, how often the 95%% bracket holds the truth, %d sets a row" % (m * len(CASE) * len(seeds)))
        for k in RUL:
            for i, a in enumerate(asks(k).values()):
                r = [(sd, q[i], t[i], w) for kk, T, O, sd, w in P if kk == k for q, t in zip(O, T)]; x = np.array([q[0] - t for _, q, t, _ in r]); nd = np.array([need(q, t) for _, q, t, _ in r]); ws = '|'.join((k[0], k[1], a))
                if mode == 'practice': W[ws] = float(max(1., np.ceil(10 * np.quantile(nd, .965)) / 10))
                hit = nd <= W[ws]; print('  %-22s %-30s %-58s %+.2f (middle half %+.2f to %+.2f), widened x%.1f, held %.3f | by days held %s' % (*k, a, *np.percentile(x, [50, 25, 75]), W[ws], hit.mean(), ' '.join('%d: %.2f' % (h, np.mean([b for b, z in zip(hit, r) if z[3] == h])) for h in (0, 4, 8, 13))))
                if mode == 'cover':
                    for s in seeds: u = np.array([z[0] == s for z in r]); COV['record'](NAME(k), SELF, .95, a, int(hit[u].sum()), int(u.sum()), s, OUT, widths=[W[ws] * (z[1][2] - z[1][1]) for z, b in zip(r, u) if b])
        if mode == 'practice': json.dump(W, open(SET, 'w'), indent=1)
        else: [print('standing, %s, %s: %s' % (*k, COV['standing'](NAME(k), SELF))) for k in RUL]
    if mode == 'read':
        W = json.load(open(SET)); SAVE = {}; print("AH46's LEDGER, EVERY RANGE UNDER ITS OWN SCORE. 95% brackets; 'not proven' where its own plants say so. One bent line through every rise of the hole, the radio as filed.")
        for k in RUL:
            n = k[0]; g = np.random.default_rng(5); v, me = L['rise'](n, BIG[n]); ab = L['line'](v, me, g, 1200, 'curve'); rt, ry, re = L['fall'](n); R = book(k, rt, ry, ab, g, re); ok = COV['proven'](NAME(k), SELF); o = []
            for i, a in asks(k).items(): q = wide(q3(R[i]), W['|'.join((*k, a))]); q[1:] = np.maximum(q[1:], 0) if i in (5, 7, 13) else np.minimum(q[1:], 1) if i in (4, 12) else q[1:]; o.append('%s %s' % (a, f3(q, '%.0f' if i == 13 else '%.1f' if i == 5 else '%.2f'))); SAVE['|'.join((*k, a))] = dict(q=[float(z) for z in q], proven=bool(ok))
            d = LEG[n]; end = FD(n + ' radio', *d['down'], d['x'][BIG[n]][0], rt, ry, d['unit'], say=print if k[1] == 'our days' else lambda s: None); SAVE['|'.join((*k, 'last day'))] = float(end); print('  %-22s %-30s %s | the fall on file runs from day 0 to day %.0f%s' % (*k, ' | '.join(o), end, '' if ok else ' (not proven)'))
        json.dump(SAVE, open(H + '/raw/ah46/ledger_rest.json', 'w'), indent=1)
sys.argv = keep
if __name__ == '__main__': main()
