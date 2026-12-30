# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

None
import os, sys
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS', 'MKL_NUM_THREADS'): os.environ[_k] = '1'
import csv, json, warnings; warnings.filterwarnings('ignore')
from concurrent.futures import ProcessPoolExecutor
import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); mode = (sys.argv[1:] or ['none'])[0]; sys.argv = ['x', 'none']
def ex(f): d = {'__file__': H + '/' + f, '__name__': 'x'}; exec(compile(open(H + '/' + f).read(), f, 'exec'), d); return d
W_ = ex('ah46_both_ways.py'); COV, NOD = W_['COV'], ex('nodrop.py'); lg, solve, reach, off, Q, BURST, GX, FIVE, ALL, RULERS, SAY, RULES, GRID, B0, K, Leg, Board, board, answer, together, sides, profile, left_out, curves_, NIGHTS, ONE, NUMBER, ASK, READER, pointings, nights = [W_[k] for k in 'lg solve reach off Q BURST GX FIVE ALL RULERS SAY RULES GRID B0 K Leg Board board answer together sides profile left_out curves_ NIGHTS ONE NUMBER ASK READER pointings nights'.split()]
SET, OUTF = H + '/ah46_both_marks_set.json', 'ah46_both_marks_cover_out.txt'; SELF = [H + '/' + f for f in ('ah46_both_marks.py', 'ah46_both_marks_set.json', 'ah46_both_ways.py')]; HALF = 'ah46-both-marks-half-day'; BEAT = {'band': 'ah46-both-marks-beat-at-half-in-the-band', 'slid': 'ah46-both-marks-beat-at-half-no-top-edge'}; LEGS = [(b, w) for b in ALL for w in (0, 1)]; WAY = ('going out', 'coming back')
S_ = np.array([.15, .4, 1., 2., 4., 7.])
_L = {}
def leg(b, w, ruler='band'): k = b, w, ruler; _L.setdefault(k, None); _L[k] = _L[k] or Leg(b, w, ruler); return _L[k]
def turn(n, y, way):
    t = np.arange(n[0], n[-1] + .01, .1); G = 1 / (1 + np.exp(np.clip((1 if way == 0 else -1) * (n - t[:, None, None]) / S_[:, None], -30, 30))); c, T, f = solve(y, G); i = np.unravel_index(c.argmin(), c.shape); return t, c.min(1), (S_[i[1]], float(T[i]), float(f[i])), y - lg(T[i] * (f[i] + (1 - f[i]) * G[i]))
_H = {}
def half(b, w):
    if (b, w) not in _H: L = leg(b, w); t, p, m, r = turn(L.n, L.y, w); _H[b, w] = t, p, m, r, t[p.argmin()]
    return _H[b, w]
def sown(b, w, t0, g): L = leg(b, w); _, _, (s, T, f), r, _ = half(b, w); return lg(T * (f + (1 - f) / (1 + np.exp(np.clip((1 if w == 0 else -1) * (L.n - t0) / s, -30, 30))))) + np.roll(r, g.integers(len(r))) * g.choice((-1, 1))
_C = {}
def carried(b, w, k):
    if (b, w, k) not in _C: g = np.random.default_rng([5, ALL.index(b), w, RULERS.index(k)]); L = leg(b, w, k); m = half(b, w)[4]; wd = W_['WIDE'][k].get(L.name, W_['WIDE'][k]['default']); _C[b, w, k] = L, wd, np.array([(lambda q: q[0][q[1].argmin()])(turn(L.n, sown(b, w, m, g), w)) - m for _ in range(200)]), np.array([L.draw(g, wd) for _ in range(200)])
    return _C[b, w, k]
def beat(b, w, k, t):
    L, _, d, P = carried(b, w, k); at = np.clip(t - d, L.u[0], L.u[-1]); i = np.clip(((at - L.u[0]) / .1).round().astype(int), 0, len(L.u) - 1); return float(np.interp(t, L.u, L.lb)), P[np.arange(len(P)), i]
def reach_(m, q, wide): lo, hi = np.quantile(q, (.025, .975)); return m, m + wide * min(lo - m, 0), m + wide * max(hi - m, 0)
RUNS = [(b, k) for b in ALL for k in RULERS if k == 'band' or 'J1820' not in b]
def plant(a):
    b, k, seed, i = a; g = np.random.default_rng([seed, i, ALL.index(b), RULERS.index(k), 47]); o = {}; tr, rd_ = [], []
    for w in (0, 1): L, wd, _, _ = carried(b, w, k); m = half(b, w)[4]; t0 = float(np.clip(g.uniform(m - 5, m + 5), L.n[1], L.n[-2])); t, p, _, _ = turn(L.n, sown(b, w, t0, g), w); o['half', w] = t0, p, t, len(L.n), off(p, t, t0, len(L.n)); z, q = beat(b, w, k, float(t[p.argmin()])); f = float(np.interp(t0, L.u, L.draw(g, wd))); lo, hi = np.quantile(q, (.025, .975)); o['beat', w] = f, z, float(lo), float(hi); tr.append(f); rd_.append((z, q))
    q = rd_[0][1] - rd_[1][1]; lo, hi = np.quantile(q, (.025, .975)); o['ratio', 2] = tr[0] - tr[1], rd_[0][0] - rd_[1][0], float(lo), float(hi); return o
name_ = lambda b, w: '%s %s' % (b, (WAY + ('out over back',))[w])
def short(f, z, lo, hi): e = f - z; return max(e, 0) / max(hi - z, 1e-3) if e > 0 else max(-e, 0) / max(z - lo, 1e-3)
if __name__ == '__main__' and mode in ('practice', 'cover'):
    seeds, m = ((72,), 480) if mode == 'practice' else ((27, 28), 600); J = [(b, k, s, i) for b, k in RUNS for s in seeds for i in range(m)]
    with ProcessPoolExecutor(4) as p: O = list(p.map(plant, J, chunksize=20))
    T_ = {} if mode == 'practice' else json.load(open(SET)); D_ = COV['sha'](W_['DATA'])
    if mode == 'cover': COV['plan'](HALF, SELF, [(name_(b, w), s) for b, w in LEGS for s in seeds], OUTF, data=D_); [COV['plan'](BEAT[k], SELF, [(name_(b, w), s) for b, q in RUNS if q == k for w in (0, 1, 2) for s in seeds], OUTF, data=D_) for k in RULERS]
    print('THE DAY THE LIGHT PASSES HALF, planted within 5 days of the real one on the real nights with their own scatter, read back from the light alone; then the beat on that day along a drawn path, and the beat going out over the beat coming back; %d sets a line' % (m * len(seeds)))
    for b, w in LEGS:
        z = [(j[2], *o['half', w]) for j, o in zip(J, O) if j[:2] == (b, 'band')]
        if mode == 'practice': T_[name_(b, w)] = float(np.ceil(100 * np.quantile([q[5] for q in z], .97)) / 100)
        R = [reach(q[2], q[3], T_[name_(b, w)], q[4]) for q in z]; t = np.array([q[1] for q in z]); hit = np.array([lo - .051 <= v <= hi + .051 for (_, lo, hi), v in zip(R, t)]); wd = np.array([hi - lo + .1 for _, lo, hi in R]); x = np.array([q[0] for q in R]); print('  half day     %-34s off by %+.2f days at the middle, scatter %.2f | held %.3f, middle width %.1f days' % (name_(b, w), np.median(x - t), np.std(x - t), hit.mean(), np.median(wd)))
        if mode == 'cover':
            for s in seeds: u = np.array([q[0] == s for q in z]); COV['record'](HALF, SELF, .95, name_(b, w), int(hit[u].sum()), int(u.sum()), s, OUTF, widths=[float(q) for q in wd[u]], data=D_)
    for b, k in RUNS:
        for kind, w in (('beat', 0), ('beat', 1), ('ratio', 2)):
            z = [(j[2], *o[kind, w]) for j, o in zip(J, O) if j[:2] == (b, k)]; key = '%s|%s' % (k, name_(b, w))
            if mode == 'practice': T_[key] = float(max(1., np.ceil(100 * np.quantile([short(*q[1:]) for q in z], .97)) / 100))
            hit = np.array([short(*q[1:]) <= T_[key] for q in z]); wd = np.array([T_[key] * (q[4] - q[3]) for q in z]); e = np.array([q[2] - q[1] for q in z]); print('  %-12s %-34s off by x%.2f at the middle, scatter x%.2f | wider x%.2f, held %.3f, middle width x%.2f' % (SAY[k], name_(b, w), 10 ** np.median(e), 10 ** np.std(e), T_[key], hit.mean(), 10 ** np.median(wd)))
            if mode == 'cover':
                for s in seeds: u = np.array([q[0] == s for q in z]); COV['record'](BEAT[k], SELF, .95, name_(b, w), int(hit[u].sum()), int(u.sum()), s, OUTF, widths=[float(q) for q in wd[u]], data=D_)
    if mode == 'practice': json.dump(T_, open(SET, 'w'), indent=1)
    else: print('standing:', COV['standing'](HALF, SELF, data=D_)); [print('standing, the beat that day, %s: %s' % (SAY[k], COV['standing'](BEAT[k], SELF, data=D_))) for k in RULERS]

def cross(u, z, v, up): d = (z - v) * (1 if up else -1); a = np.concatenate([[0], np.cumsum(np.maximum(d, 0))]); b = np.concatenate([[0], np.cumsum(np.maximum(-d, 0))]); c = a + b[-1] - b; i = int(c.argmin()); return u[min(max(i, 0), len(u) - 1)] if 0 < i < len(u) else (u[0] if i == 0 else u[-1])
def dates(L, z, vals, up): return np.array([cross(L.u, z, v, up) for v in vals])
def later(L, tc, rule, v, c=None):
    X, S = c or L.c
    if rule == 'days': return tc + v
    if rule == 'shone': return np.interp(np.interp(tc, L.u, S) + v, S, L.u)
    w = v if rule == 'own' or (rule == 'back') == (L.way == 1) else 0.; return np.interp(np.interp(tc, L.u, X) + w, X, L.u)
def things(L):
    T, _, _ = W_['table'](L.hole); r = [q for q in T if L.u[0] - 3 <= float(q['mjd']) <= L.u[-1] + 3 and q['l49'] not in ('', 'nan')]; t = np.array([float(q['mjd']) for q in r]); a, b, c = (np.array([float(q[k]) for q in r]) for k in ('l24', 'l49', 'l920')); s = np.array([float(q['swing2']) if q['swing2'] not in ('', 'nan') else np.nan for q in r]); ok = np.isfinite(s); P = lambda t, y: np.interp(L.u, t, y)
    return {'hard color (9 to 20 over 4 to 9 keV)': P(t, lg(c / b)), 'soft color (4 to 9 over 2 to 4 keV)': P(t, lg(b / a)), 'soft light (2 to 4 keV)': P(t, lg(a)), 'light, 4 to 9 keV': P(t, lg(b)), 'light, 9 to 20 keV': P(t, lg(c)), 'light, all counts': P(t, lg(a + b + c)), 'flicker strength': P(t[ok], lg(np.maximum(s[ok], 1e-4)) / 2), 'light per beat': L.L - L.lb}
def tell(rows, use=GX):
    out = {}
    for name, D in rows.items():
        M = np.array([[D[b][w] - half(b, w)[4] for w in (0, 1)] for b in use]); a = (M ** 2).sum((0, 1)); i = np.unravel_index(a.argmin(), a.shape); m = []
        for j in range(len(use)): q = (np.delete(M, j, 0) ** 2).sum((0, 1)); k = np.unravel_index(q.argmin(), q.shape); m += [M[j, 0][k], M[j, 1][k]]
        out[name] = float(np.sqrt(a.min() / M[:, :, 0, 0].size)), i, np.array(m)
    return out
rms = lambda m: float(np.sqrt(np.mean(np.square(m)))); br = lambda r, ok, f=Q: '%s [%s, %s]%s' % (f(r[0]), f(r[1]), f(r[2]), '' if ok else ' not proven')
if __name__ == '__main__' and mode == 'read':
    D_ = COV['sha'](W_['DATA']); good = {k: COV['standing'](v, W_['SELF'], data=D_)[0] for k, v in READER.items()}; ok_h = COV['standing'](HALF, SELF, data=D_)[0]; T_, TAU = json.load(open(SET)), json.load(open(W_['SET'])); g = np.random.default_rng([11, 46]); LOOKS = {}
    print('THE SAME MARKS BOTH WAYS: the jet\'s light against the hole\'s own beat. GX 339-4 and XTE J1550-564: near-infrared, 1.65 um, 182 THz; MAXI J1820+070: radio, 1.93 cm, 15.5 GHz')
    print('SEATS: WITNESS the hole\'s own beats, thousands; OBSERVER our days; TIME the switch itself, read from the light alone. Brackets are 95%; "not proven" where the scoring on file does not carry them')
    print('\n1. THE MARKS. The day the light passes half between its own floor and top; the beat that day; how far that is from the flicker\'s going, or its return')
    HB, ok_b = {}, {k: COV['standing'](BEAT[k], SELF, data=D_)[0] for k in RULERS}; ten3 = lambda r, ok: '%.2f [%.2f, %.2f]%s' % (*(10 ** np.array(r)), '' if ok else ' not proven')
    for b, w in LEGS:
        t, p, m, r, t0 = half(b, w); h = reach(p, t, T_[name_(b, w)], len(r)); L = leg(b, w); edge = L.b if w == 0 else L.a; line = []
        for k in RULERS:
            if (b, k) not in RUNS: continue
            Lk = leg(b, w, k); HB[b, w, k] = beat(b, w, k, t0); line.append('%s: beat, a second, %s, %s thousand own beats' % (SAY[k] if 'J1820' not in b else 'its own ruler', ten3(reach_(*HB[b, w, k], T_['%s|%s' % (k, name_(b, w))]), ok_b[k]), Q(abs(np.interp(edge, Lk.u, Lk.c[0]) - np.interp(t0, Lk.u, Lk.c[0])))))
        sw = '' if 'J1820' in b else ', flicker %.0f%% that day' % (100 * 10 ** np.interp(t0, L.u, things(L)['flicker strength'])); print('  %-20s %-11s MJD %.1f [%.1f, %.1f]%s, %.1f of our days %s%s; top x%.2f of the line, floor %.2f of its top | %s' % (b, WAY[w], h[0], h[1], h[2], '' if ok_h else ' not proven', abs(h[0] - edge), 'before the flicker goes' if w == 0 else 'after the flicker is back', sw, m[1], m[2], ' | '.join(line)))
    for k in RULERS: print('  the beat going out over the beat coming back, %s: %s' % (SAY[k], ', '.join('%s x%s' % (b, ten3(reach_(HB[b, 0, k][0] - HB[b, 1, k][0], HB[b, 0, k][1] - HB[b, 1, k][1], T_['%s|%s' % (k, name_(b, 2))]), ok_b[k])) for b in ALL if (b, k) in RUNS)))
    for fr in (.75, .25): print('  the same with the light at %.0f%% of its own climb: %s' % (100 * fr, '; '.join('%s %s' % (SAY[k], ' '.join('x%.2f' % (lambda f: f[0] / f[1])([10 ** np.interp(half(b, w)[4] + (1 if w else -1) * half(b, w)[2][0] * np.log(fr / (1 - fr)), leg(b, w, k).u, leg(b, w, k).lb) for w in (0, 1)]) for b in ALL if (b, k) in RUNS)) for k in RULERS)))
    print('  from the flicker\'s own strength, the same mark both ways: thousand own beats in the band from the light\'s half day to the day the flicker falls through the mark (going out; a minus: the light went after), and from the day it climbs through it to the light\'s half day (coming back)')
    for sv in (.10, .15, .20, .25, .30): print('    %2.0f%%: %s' % (100 * sv, ' | '.join('%s out %s back %s' % (b, *(Q(float((1 if w else 1) * (np.interp(half(b, w)[4], L.u, L.c[0]) - np.interp(cross(L.u, things(L)['flicker strength'], lg(sv), w == 1), L.u, L.c[0])) * (-1 if w == 0 else 1))) for w in (0, 1) for L in (leg(b, w),))) for b in FIVE)))
    print('\n2. THE WAIT AT EACH SWITCH of GX 339-4, all counted from one set beat, the one that brings the eight closest together on that clock. A minus: the light turned before the crossing')
    b_ = np.round(np.arange(-1.0, 1.06, .02), 3)
    for k in RULERS:
        C_ = {(b, w): dates(leg(b, w, k), leg(b, w, k).lb, b_, w == 0) for b, w in LEGS if k == 'band' or 'J1820' not in b}
        for c, say in (('own', 'thousand own beats'), ('days', 'our days'), ('shone', 'counts x days shone out')):
            clock = lambda b, w: (lambda L: {'own': L.c[0], 'days': L.u, 'shone': L.c[1]}[c])(leg(b, w, k)); V = {q: np.interp(half(*q)[4], leg(*q, k).u, clock(*q)) - np.interp(C_[q], leg(*q, k).u, clock(*q)) for q in C_}; A = np.array([V[b, w] for b in GX for w in (0, 1)]); sc = A.std(0); D = np.array([later(leg(b, w, k), C_[b, w], c, A.mean(0)) - half(b, w)[4] for b in GX for w in (0, 1)]) if c == 'days' else np.array([[later(leg(b, w, k), C_[b, w][i], c, A[:, i].mean()) - half(b, w)[4] for i in range(len(b_))] for b in GX for w in (0, 1)]); i = int((D ** 2).sum(0).argmin()); print('  %-11s %-23s from a beat of %.2f a second: out %s | back %s | mean %s, spread %s, days off if one wait held %.1f | XTE J1550-564 from its own best beat: out %s, back %s' % (SAY[k], say, 10 ** b_[i], ' '.join(Q(V[b, 0][i]) for b in GX), ' '.join(Q(V[b, 1][i]) for b in GX), Q(A[:, i].mean()), Q(sc[i]), rms(D[:, i]), *(lambda q: (Q(V[FIVE[4], 0][q]), Q(V[FIVE[4], 1][q])))(int(np.abs(V[FIVE[4], 0] + V[FIVE[4], 1] - 2 * A[:, i].mean()).argmin()))))
    print('\n3. TELLING THE SWITCH DAYS of each GX 339-4 outburst from the other three: days off, middle of eight (out and back), all eight; then the fit to all eight')
    for k in RULERS:
        rows = {}
        for r in RULES:
            G_ = GRID[k][r]; rows['the beat, ' + r] = {b: [] for b in GX}
            for b in GX:
                for w in (0, 1):
                    L = leg(b, w, k); base = dates(L, L.lb, b_, w == 0)
                    if r in ('set', 'own', 'days', 'shone', 'back', 'out'): q = np.array([later(L, base, r if r != 'set' else 'days', v) for v in G_])
                    elif r == 'two': q = np.array([dates(L, L.lb - v * (w == 0), b_, w == 0) for v in G_])
                    elif r == 'slide': q = np.array([dates(L, L.lb - v * (L.L - 2), b_, w == 0) for v in G_])
                    else: n_ = L.n; L.n = L.u; q = np.array([dates(L, L.seen('memory', v), b_, w == 0) for v in G_]); L.n = n_
                    rows['the beat, ' + r][b].append(q)
        if k == 'band' or True:
            TH = {(b, w): things(leg(b, w, k)) for b in GX for w in (0, 1)}
            for th in TH[GX[0], 0]:
                lo, hi = min(TH[q][th].min() for q in TH), max(TH[q][th].max() for q in TH); vals = np.linspace(lo, hi, 104); up = TH[GX[0], 0][th][-1] > TH[GX[0], 0][th][0]
                for r in ('set', 'own', 'days', 'two'):
                    if k == 'slid' and r in ('set', 'days', 'two') and th != 'light per beat': continue
                    rows['%s, %s' % (th, r)] = {b: [(lambda L, z, base: np.array([dates(L, z - v * (hi - lo) * (w == 0), vals, up == (w == 0)) for v in np.linspace(-.6, .6, 41)]) if r == 'two' else np.array([later(L, base, 'days' if r == 'set' else r, v) for v in GRID[k]['set' if r == 'set' else r]]))(leg(b, w, k), TH[b, w][th], dates(leg(b, w, k), TH[b, w][th], vals, up == (w == 0))) for w in (0, 1)] for b in GX}
        O = tell(rows); LOOKS[k] = len(rows); print('  %s:' % SAY[k])
        for n_, (a, i, m) in sorted(O.items(), key=lambda q: rms(q[1][2])): r = n_.split(', ')[-1]; print('    %-52s told from the others: %4.1f days off, middle %4.1f (%s) | all eight in: %4.1f' % (n_, rms(m), np.median(np.abs(m)), ' '.join('%+.1f' % x for x in m), a))
    print('\n4. EVERY RULE\'S OWN NUMBER on the real nights (own: thousand own beats; days: our days; shone: counts x days; two: how far apart the two set beats are, in powers of ten; slide: powers of ten of beat for each ten of light)')
    B_ = {k: board(k, RULES) for k in RULERS}; C_ = {k: B_[k].cost() for k in RULERS}
    for k in RULERS:
        NIGHTS[k] = {b: len(B_[k].legs[2 * j].y) + len(B_[k].legs[2 * j + 1].y) for j, b in enumerate(ALL)}
        for r, use, name in ASK:
            if k == 'slid' and 'J1820' in name: continue
            q = r.rstrip('2'); p, n = curves_(k, r, C_[k][q], ALL, use, name); a = reach(p, GRID[k][q], TAU['%s|%s|%s' % (k, r, name)], n); full = a[1] <= GRID[k][q][0] + 1e-6 or a[2] >= GRID[k][q][-1] - 1e-6; print('  %-13s %-27s %-31s %s%s' % (SAY[k] if 'J1820' not in name else 'its own ruler', NUMBER[r], name, br(a, good[r, k]), ' (runs off the end of what was tried: a limit on that side)' if full else ''))
    print('\n5. A WAIT COMING DOWN, NONE GOING UP? GX 339-4 with a wait of its own on each side: how much worse the fit is when one side is held to none')
    for k in RULERS:
        for q, u in (('own', 'thousand own beats'), ('days', 'our days')): m = sides(C_[k][q], ALL, GX); z = int(np.abs(GRID[k][q]).argmin()); i = np.unravel_index(m.argmin(), m.shape); print('  %-11s both free: out %s, back %s %s, cost %.3f | none going out: back %s, cost x%.2f | none coming back: out %s, cost x%.2f | none either way: x%.2f' % (SAY[k], Q(GRID[k][q][i[0]]), Q(GRID[k][q][i[1]]), u, m.min(), Q(GRID[k][q][m[z].argmin()]), m[z].min() / m.min(), Q(GRID[k][q][m[:, z].argmin()]), m[:, z].min() / m.min(), m[z, z] / m.min()))
    ZZ = json.load(open(H + '/raw/ah46/both_ways_worlds.json')); print('  the same two clocks asked of planted nights, middle of 200 with 95% of them: which side seems to wait when one rule is true')
    for k in RULERS:
        for r in RULES: z = [w for w in ZZ if w[0] == k and w[1] == r and w[2] == k]; a, c = (np.array([w[6][q] for w in z]) for q in ('own', 'days')); f = lambda x: '%s [%s, %s]' % (Q(np.median(x)), Q(np.quantile(x, .025)), Q(np.quantile(x, .975))); print('    %-11s true %-7s own beats: out %s, back %s | our days: out %s, back %s' % (SAY[k], r, f(a[:, 0]), f(a[:, 1]), f(c[:, 0]), f(c[:, 1])))
    print('\n6. EACH RULE READ ON THE OUTBURST LEFT OUT (five outbursts, two holes; lower is better), and beside it planted nights where one rule is true')
    REAL = {}
    for k in RULERS:
        R = left_out(C_[k], ALL); v = {r: float(R[r][0].sum()) for r in RULES}; REAL[k] = v; low = min(v.values()); print('  %s, real nights: %s' % (SAY[k], ', '.join('%s %.3f' % (r, v[r]) for r in sorted(v, key=v.get)))); print('    planted: each line one true rule; how often each rule read the left-out outburst best; then how often a true rule does as badly against the best as it does on the real nights')
        for r in RULES: z = [w for w in ZZ if w[0] == k and w[1] == r and w[2] == k]; win = [min(w[3], key=w[3].get) for w in z]; own = np.array([w[3][r] / min(w[3].values()) for w in z]); print('      true %-7s best: %s | its own score over the best, planted middle x%.2f, real x%.2f: as bad or worse in %.2f of %d' % (r, ' '.join('%s %.2f' % (q, win.count(q) / len(win)) for q in RULES if win.count(q)), np.median(own), v[r] / low, np.mean(own >= v[r] / low), len(z)))
    print('\n7. A HOLE WITH NO LOOP: one set beat, no wait, planted on the same nights and paths, read by the same code')
    for k in RULERS:
        for tr in RULERS:
            z = [w for w in ZZ if w[0] == k and w[1] == 'set' and w[2] == tr]; ra = np.array([w[3]['set'] / min(w[3].values()) for w in z]); v = REAL[k]; now = v['set'] / min(v.values()); print('  read %s, true on the ruler %s, %d sets: no-loop rule over the best x%.2f at the middle, x%.2f at 95%%, real x%.2f, as large in %d' % (SAY[k], SAY[tr], len(z), np.median(ra), np.quantile(ra, .95), now, int((ra >= now).sum())))
            for r in ('own', 'days', 'two', 'slide'): a = np.array([w[5][r][5] for w in z]); x = float(GRID[k][r][profile(C_[k][r], ALL, GX).argmin()]); print('      %-6s shows as %s [%s, %s] on GX 339-4\'s four; real %s, as large in %d' % (r, Q(np.median(a)), Q(np.quantile(a, .025)), Q(np.quantile(a, .975)), Q(x), int((a >= x).sum())))
    print('\n8. THE CHOICES (C6): what each does to the loop and to the numbers. "no loop" is how much worse one set beat with no wait reads the left-out outburst than the best rule')
    def show(k, tag, B, C, bursts=ALL, use=FIVE, one=GX): R = left_out(C, bursts, use); v = {r: float(R[r][0].sum()) for r in RULES}; s = sorted(v, key=v.get); at = lambda r: Q(GRID[k][r][profile(C[r], bursts, one).argmin()]); print('  %-11s %-58s no loop x%.2f | wait %s thousand own beats, %s days; two beats 10^%s apart; slide %s | best read: %s' % (SAY[k], tag, v['set'] / v[s[0]], at('own'), at('days'), at('two'), at('slide'), ', '.join('%s %.2f' % (r, v[r] / v[s[0]]) for r in s[:4]))); LOOKS['choice', k, tag] = 1
    for k in RULERS:
        show(k, 'as read', B_[k], C_[k]); Bo = Board(k, odd='_out'); show(k, 'the odd detectors taken out of 24 pointings', Bo, Bo.cost()); show(k, 'every way\'s top pinned to the hole\'s line (GX 339-4)', B_[k], B_[k].cost(pinned=True)); show(k, 'a tighter shoulder on the scatter (.05)', B_[k], B_[k].cost(sc=.05)); show(k, 'a wider one (.15)', B_[k], B_[k].cost(sc=.15)); show(k, 'every night the same weight', B_[k], B_[k].cost(flat=True)); Bp = Board(k, power=.17); show(k, 'XTE J1550-564\'s light over X-ray to the .17', Bp, Bp.cost()); show(k, 'GX 339-4 alone', B_[k], C_[k], ALL, GX)
        XR = {(r['hole'].replace(' ', ''), r['wave'][:4], r['mjd']): float(r['xray_W_m2']) for r in W_['rd']('ah55/readings.tsv') if r['xray_W_m2'] not in ('', 'nan')}; near = {(h, w): np.array(sorted((float(m), lg(v)) for (h_, w__, m), v in XR.items() if h_ == h and w__ == w and v > 0)) for h, w in (('GX339-4', 'near'), ('MAXIJ1820+070', 'radi'))}
        for pw in (0., .3, .7): Y_ = [L.y if L.hole not in ('GX339-4', 'MAXIJ1820+070') else L.y + (.48 - pw) * (lambda x: x - x.mean())(np.interp(L.n, *near[L.hole, 'near' if L.hole == 'GX339-4' else 'radi'].T)) for L in B_[k].legs]; show(k, 'the light over X-ray to the %.1f%s' % (pw, ', no line at all' if pw == 0 else ''), B_[k], B_[k].cost(Y_))
        for b in GX: u = [x for x in GX if x != b]; show(k, 'without %s' % b, B_[k], C_[k], ALL, [x for x in FIVE if x != b], u)
        Bw = Board.__new__(Board); Bw.ruler, Bw.rules, Bw.bursts = k, RULES, FIVE; PAST = {'GX339-4 2002/03': ((52372., 52425.), (52700., 52762.)), 'GX339-4 2004/05': ((53182., 53248.), (53443., 53500.)), 'GX339-4 2006/07': ((54110., 54160.), (54210., 54270.)), 'GX339-4 2010/11': ((55270., 55318.), (55576., 55628.)), 'XTEJ1550-564 2000': ((51644., 51672.), (51672., 51709.))}; Bw.legs = [Leg(b, w, k, whole=PAST[b][w]) for b in FIVE for w in (0, 1)]; Bw.G = {(r, i): answer(np.array([L.seen(r, v) for v in GRID[k][r]])[:, None, None, :], B0[k][:, None, None], K[:, None]).astype(np.float32) for r in RULES for i, L in enumerate(Bw.legs)}; show(k, 'the two weeks past the flicker put back in, beat and light', Bw, Bw.cost(), FIVE)
    print('\n9. MAXI J1820+070, RADIO, ITS OWN RULER: the way out ends at MJD 58305.4; the flare that follows (thrown out, 58305.8 to 58306.1) is kept apart, then put in')
    j = ALL.index('MAXIJ1820+070 2018'); k = 'band'; print('  as read: %s' % ', '.join('%s %s (cost %.3f)' % (r, Q(GRID[k][r][profile(C_[k][r], ALL, [ALL[j]]).argmin()]), profile(C_[k][r], ALL, [ALL[j]]).min()) for r in RULES)); Bj = Board.__new__(Board); Bj.ruler, Bj.rules, Bj.bursts = k, RULES, [ALL[j]]; Bj.legs = [Leg(ALL[j], 0, k, whole=(58264., 58312.)), leg(ALL[j], 1)]; Bj.G = {(r, i): answer(np.array([L.seen(r, v) for v in GRID[k][r]])[:, None, None, :], B0[k][:, None, None], K[:, None]).astype(np.float32) for r in RULES for i, L in enumerate(Bj.legs)}; c = Bj.cost(); print('  flare and after put in: %s' % ', '.join('%s %s (cost %.3f)' % (r, Q(GRID[k][r][profile(c[r], [ALL[j]], [ALL[j]]).argmin()]), profile(c[r], [ALL[j]], [ALL[j]]).min()) for r in RULES)); a, y = nights('MAXIJ1820+070', 58305.4, 58312.); print('  the kept-apart radio, over its line: %s' % ' '.join('%.1f:%.3f' % (p, 10 ** q) for p, q in zip(a, y)))
    print('\n10. THE THREE FLARE-UPS OF GX 339-4 THAT NEVER WENT BRIGHT, read with the numbers the four outbursts give (floor 0.08 of the top, as theirs): misfit if the light simply stays on, then under each rule, with how low the rule says the light falls')
    FR = {}
    for y in ('2006', '2008', '2009'):
        al = [r for r in W_['rd']('ah55/readings.tsv') if r['wave'].startswith('near') and r['outburst'].startswith(y + ' flare')]; n = np.array(sorted((float(r['mjd']), lg(float(r['seen_over_due']))) for r in al if r['seen_over_due'] != 'nan')); FR[y] = n; no = sorted(float(r['seen_W_m2']) for r in al if r['seen_over_due'] == 'nan'); print('  %s: %d nights on file, %d with X-ray light near enough for a line%s' % (y, len(al), len(n), ', the other %d read %.2g to %.2g W/m2 of near-infrared' % (len(no), no[0], no[-1]) if no else ''))
        for k in RULERS:
            L = Leg.__new__(Leg); L.burst, L.hole, L.way, L.name, L.a, L.b, L.on, L.n, L.y = y, 'GX339-4', 0, y, n[0, 0], n[-1, 0], False, n[:, 0], n[:, 1]; t, cv, l, _ = pointings('GX339-4', L.a - 14, L.b + 1, k); L.p, X = W_['E']['lay'](t, cv); L.u = np.arange(max(L.a - 14, t[0]), L.b + .001, .1); L.ux = X(L.u); L.L = np.interp(L.u, t, l); L.lb = L.p.mean(L.ux); L.c = L.clocks(L.lb); o = []
            for r in RULES: q = together(C_[k][r], ALL, GX); i = np.unravel_index(q.argmin(), q.shape); G = answer(L.seen(r, float(GRID[k][r][i[0]])), B0[k][i[1]], K[i[2]]); z = L.y - lg(.08 + .92 * G); z = z - np.median(z); o.append('%s %.2f (to %.2f)' % (r, 2 * .08 ** 2 * (np.sqrt(1 + (z / .08) ** 2) - 1).sum() * 40 / len(z), G.min()))
            z = L.y - np.median(L.y); print('  %s, %d nights, %-11s highest beat %.2f a second: stays on %.2f | %s' % (y, len(n), SAY[k], 10 ** L.lb.max(), 2 * .08 ** 2 * (np.sqrt(1 + (z / .08) ** 2) - 1).sum() * 40 / len(z), ', '.join(o)))
    print('\n11. EVERY ROW ON FILE')
    for hole, f in (('GX339-4', 'ah49/gx/every'), ('XTEJ1550-564', 'ah49/j1550/every')):
        T, Z, IX = W_['table'](hole); own = [b for b in FIVE if BURST[b][0] == hole]; ins = lambda q: any(a - (1.9 if w else 14.) <= float(q['mjd']) <= z for b in own for w, (a, z) in ((0, BURST[b][1]), (1, BURST[b][2]))); us = [q['pointing'] for q in T if ins(q) and int(q['n']) in IX]; ap = {'light only, no curve over the beat': {q['pointing']: 'light %s counts' % q['l49'] for q in T if int(q['n']) not in IX}, 'outside the ways out and back': {q['pointing']: 'beat %s, swing2 %s' % (q['beat_band'], q['swing2']) for q in T if int(q['n']) in IX and not ins(q)}}; NOD['ledger']('%s pointings' % hole, [q['pointing'] for q in T], us, ap, show=False)
    R_ = W_['rd']('ah55/readings.tsv')
    for hole, w_ in (('GX 339-4', 'near'), ('MAXI J1820+070', 'radio')):
        own = [b for b in ALL if BURST[b][0] == hole.replace(' ', '')]; rr = [(i, q) for i, q in enumerate(R_) if q['hole'] == hole and q['wave'].startswith(w_)]; ins = lambda q: any(a <= float(q['mjd']) <= z for b in own for a, z in BURST[b][1:]) and q['seen_over_due'] != 'nan' and (w_ == 'near' or q['limit'] == '0'); ap = {}
        for i, q in rr:
            if not ins(q): ap.setdefault('an upper limit on the ways' if q['limit'] != '0' and any(a <= float(q['mjd']) <= z for b in own for a, z in BURST[b][1:]) else ('a flare-up that never went bright, read in part 10' if 'never bright' in q['outburst'] else 'outside the ways: ' + q['leg']), {})[i] = 'seen over due %s on MJD %s' % (q['seen_over_due'], q['mjd'])
        NOD['ledger']('%s, %s nights' % (hole, 'near-infrared' if w_ == 'near' else 'radio'), [i for i, _ in rr], [i for i, q in rr if ins(q)], ap, show=False)
    M_ = [(i, q) for i, q in enumerate(W_['rd']('ah49/j1550/nights.tsv'))]; a0, z0, a1, z1 = *BURST[FIVE[4]][1], *BURST[FIVE[4]][2]; ins = lambda q: q['band'] == 'H' and (a0 <= float(q['mjd']) <= z0 or a1 <= float(q['mjd']) <= z1); ap = {'another color of light': {i: '%s %s mag' % (q['band'], q['mag']) for i, q in M_ if q['band'] != 'H'}, 'H, outside the ways out and back': {i: 'H %s mag on MJD %s' % (q['mag'], q['mjd']) for i, q in M_ if q['band'] == 'H' and not ins(q)}}; NOD['ledger']('XTE J1550-564 light, every color', [i for i, _ in M_], [i for i, q in M_ if ins(q)], ap, show=False)
    print('LOOKS: %d ways of telling the day in part 3 (%d in the band, %d more with no top edge), %d rules and sides on two rulers in part 4, %d choices in part 8, one flare put in and out' % (LOOKS['band'] + LOOKS['slid'], LOOKS['band'], LOOKS['slid'], len(NUMBER), sum(1 for q in LOOKS if isinstance(q, tuple))))
