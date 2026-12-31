# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

""
import os, sys
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS', 'MKL_NUM_THREADS'): os.environ[_k] = '1'
import csv, json, re, warnings; warnings.filterwarnings('ignore')
from concurrent.futures import ProcessPoolExecutor
import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); mode = (sys.argv[1:] or ['none'])[0]; sys.argv = ['x', 'none']; lg = np.log10; CPU = int(os.environ.get('CPU', 2))
def ex(f): d = {'__file__': H + '/' + f, '__name__': 'x'}; exec(compile(open(H + '/' + f).read(), f, 'exec'), d); return d
S_ = ex('ah46_same_beat.py'); M_, W_, COV, NOD = S_['M_'], S_['W_'], S_['COV'], S_['NOD']; ALL, RULERS, SAY, Q, rd, cross, turn, half, leg, carried, sown, beat, wide, short, step, RULE, reach, off = S_['ALL'], S_['RULERS'], S_['SAY'], S_['Q'], S_['rd'], S_['cross'], S_['turn'], S_['half'], S_['leg'], S_['carried'], S_['sown'], M_['beat'], S_['wide'], S_['short'], S_['step'], S_['RULE'], M_['reach'], M_['off']
HOLE, NAME, D = '4U1543-47', '4U1543-47 2002', H + '/raw/ah49/x1543/'; FIG = H + '/raw/ah46/2002.08399/src/4u1543-lc-jet-alpha2020.eps'; FLICK, END = 52473.7, 52490.5
SEVEN = list(ALL); SET, OUTF = H + '/ah46_x1543_set.json', 'ah46_x1543_cover_out.txt'; SELF = [H + '/' + f for f in ('ah46_x1543.py', 'ah46_x1543_set.json', 'ah46_same_beat.py', 'ah46_both_marks.py', 'ah46_both_ways.py', 'ah49_path.py')]; DATA = [D + 'every.tsv', D + 'every.npz', FIG, H + '/raw/ah49/vizier/buxton2012_table3.tsv', *S_['DATA']]
def drawing(sym, key): return [(int(p[0]), int(p[1])) for p in (l.split() for l in open(FIG, encoding='latin-1')) if len(p) == 3 and p[2] == sym and re.fullmatch(r'-?\d+', p[0]) and 3800 <= int(p[1]) <= 7300 and int(p[1]) != key]
day, mag = (lambda x: 52440 + (x - 960) * 60. / (4251 - 960)), (lambda y: 12 + (7131 - y) * 4.5 / (7131 - 4037))
LIGHT = {c: np.array(sorted((day(x), mag(y)) for x, y in drawing(s, key))) for c, s, key in (('K', 'CircleF', 6995), ('J', 'Pls', 6835))}; UM = {'K': '2.2 um', 'J': '1.25 um'}
T = rd('ah49/x1543/every.tsv'); Z = np.load(D + 'every.npz'); X = [q for q in T if q['pieces']]; t = np.array([float(q['mjd']) for q in X]); counts = lambda q: sum(float(q[k]) for k in ('l24', 'l49', 'l920')); swing = lambda q: np.sign(float(q['swing2'])) * 100 * abs(float(q['swing2'])) ** .5; over = lambda q: float(q['swing2']) / float(q['swing2_error']); hard = lambda q: float(q['l920']) / float(q['l49']); l4 = lg([float(q['l49']) for q in X])
W_['_T'][HOLE] = T, Z, {int(n): j for j, n in enumerate(Z['n'])}; W_['BURST'][NAME] = (HOLE, (52442.8, 52464.5), (FLICK, END)); _n = W_['nights']; BAND = ['K']
FROM = lambda b, L: S_['TURN'] if 'J1836' in b else L.a
def nights(hole, a, b, power=.48): n, m = LIGHT[BAND[0]].T; u = (n >= a) & (n <= b); return (n[u], -.4 * (m[u] - 13) - power * (np.interp(n[u], t, l4) - 2.3)) if hole == HOLE else _n(hole, a, b, power)
W_['nights'] = nights; ALL.append(NAME)
_7 = {}
def seven(k):
    if k not in _7: _7[k] = {b: S_['gap'](b, k, half(b, 0)[4], half(b, 1)[4]) for b in SEVEN if (b, k) in S_['RUNS']}
    return _7[k]
class _On(dict):
    def __init__(o, f): o.f = f
    def __missing__(o, k): o[k] = o.f(k); return o[k]
X0 = _On(lambda k: np.array([z['x0'] for z in seven(k).values()])); ASK = ('low', 'middle', 'high'); AT = _On(lambda k: (X0[k].min(), float(np.median(X0[k])), X0[k].max()))
def later(L, lb, t1, x0): m = L.u >= L.a; return t1 - float(cross(L.u[m], lb[m], x0, False))
def reads(k, t1): L, wd, d, P = carried(NAME, 1, k); return {q: (later(L, L.lb, t1, x0), np.array([later(L, p, t1 - e, x0) for e, p in zip(d, P)])) for q, x0 in zip(ASK, AT[k])}
def plant(a):
    k, s, i = a; g = np.random.default_rng([s, i, RULERS.index(k), 1543]); L, wd, _, _ = carried(NAME, 1, k); p = L.draw(g, wd); m = half(NAME, 1)[4]; t0 = float(np.clip(g.uniform(m - 5, m + 5), L.n[1], L.n[-2])); c = turn(L.n, sown(NAME, 1, t0, g), 1); r = float(c[0][c[1].argmin()]); z, q = beat(NAME, 1, k, r); o = {'beat': (float(np.interp(t0, L.u, p)), z, *map(float, np.quantile(q, (.025, .975))))}; o['half'] = t0, c[1], c[0], len(L.n), off(c[1], c[0], t0, len(L.n))
    for w, (v, u) in reads(k, r).items(): o[w] = (later(L, p, t0, AT[k][ASK.index(w)]), v, *map(float, np.quantile(u, (.025, .975))))
    return o
RD = {('half', k): 'ah46-x1543-half-day' for k in RULERS}; RD.update({('beat', k): 'ah46-x1543-beat-at-half-' + {'band': 'in-the-band', 'slid': 'no-top-edge'}[k] for k in RULERS}); RD.update({(w, k): 'ah46-x1543-later-than-a-leaving-beat-' + {'band': 'in-the-band', 'slid': 'no-top-edge'}[k] for k in RULERS for w in ASK}); CELL = {'half': 'coming back', 'beat': 'coming back', 'low': 'slowest leaving beat of the seven', 'middle': 'middle leaving beat of the seven', 'high': 'fastest leaving beat of the seven'}
if __name__ == '__main__' and mode in ('practice', 'cover'):
    seeds, m = ((96,), 480) if mode == 'practice' else ((47, 48), 600); J = [(k, s, i) for k in RULERS for s in seeds for i in range(m)]; [reads(k, half(NAME, 1)[4]) for k in RULERS]
    with ProcessPoolExecutor(CPU) as p: O = list(p.map(plant, J, chunksize=20))
    T_ = {} if mode == 'practice' else json.load(open(SET)); D_ = COV['sha'](DATA); ask = [('half', 'band')] + [(w, k) for k in RULERS for w in ('beat', *ASK)]
    if mode == 'cover': [COV['plan'](r, SELF, [(CELL[w], s) for w, k in ask if RD[w, k] == r for s in seeds], OUTF, data=D_) for r in dict.fromkeys(RD[a] for a in ask)]
    print('4U 1543-47\'S RETURN, planted: a true path drawn, the light\'s half day thrown within 5 days of the real one and sown on the real K nights with their own scatter, read back; %d sets a line' % (m * len(seeds)))
    for w, k in ask:
        z = [(j[1], *o[w]) for j, o in zip(J, O) if j[0] == k]; key = '%s|%s' % (w, k)
        if mode == 'practice': T_[key] = float(np.ceil(100 * np.quantile([q[5] for q in z], .97)) / 100) if w == 'half' else float(max(1., np.ceil(100 * np.quantile([short(*q[1:]) for q in z], .97)) / 100))
        if w == 'half': R = [reach(q[2], q[3], T_[key], q[4]) for q in z]; tr = np.array([q[1] for q in z]); hit = np.array([lo - .051 <= v <= hi + .051 for (_, lo, hi), v in zip(R, tr)]); wd = np.array([hi - lo + .1 for _, lo, hi in R]); e = np.array([q[0] for q in R]) - tr
        else: hit = np.array([short(*q[1:]) <= T_[key] for q in z]); wd = np.array([T_[key] * (q[4] - q[3]) for q in z]); e = np.array([q[2] - q[1] for q in z])
        print('  %-7s %-12s off by %+.3f at the middle, scatter %.3f | wider x%.2f, held %.3f, middle width %.3f %s' % (w, SAY[k], np.median(e), np.std(e), T_[key], hit.mean(), np.median(wd), 'in log beat' if w == 'beat' else 'days'))
        if mode == 'cover':
            for s in seeds: u = np.array([q[0] == s for q in z]); COV['record'](RD[w, k], SELF, .95, CELL[w], int(hit[u].sum()), int(u.sum()), s, OUTF, widths=[max(float(q), 1e-6) for q in wd[u]], data=D_)
    if mode == 'practice': json.dump(T_, open(SET, 'w'), indent=1)
    else: [print('standing %s: %s' % (r, COV['standing'](r, SELF, data=D_))) for r in dict.fromkeys(RD[a] for a in ask)]
if __name__ == '__main__' and mode == 'read':
    D_ = COV['sha'](DATA); T_ = json.load(open(SET)); ok = {a: COV['standing'](RD[a], SELF, data=D_)[0] for a in RD}; np_ = lambda a: '' if ok[a] else ' (not proven)'; LOOK = 0; f2 = lambda x: '%.2f' % 10 ** x; f1 = lambda x: '%.1f' % x
    print('4U 1543-47 IN 2002: ITS JET\'S LIGHT AGAINST ITS OWN BEAT (AH46; an eighth return and a flare; prospecting, defined after the data)'); print('SEATS: WITNESS the hole\'s own beats; OBSERVER our days; TIME the day its light is back, read from the light alone. Brackets 95%')
    NOD['ledger']('pointings of 4U 1543-47', [q['pointing'] for q in T], [q['pointing'] for q in X], {'no piece long enough, light only': {q['pointing']: q['mjd'] for q in T if not q['pieces']}}); lit = {c: [('%s %.2f' % (c, n)) for n in v[:, 0]] for c, v in LIGHT.items()}; inw = lambda n: 52452 <= n <= 52473.5 or 52452 <= n <= 52464.5 or FLICK <= n <= END
    NOD['ledger']('K and J points of the drawing', lit['K'] + lit['J'], [x for c in 'KJ' for x, n in zip(lit[c], LIGHT[c][:, 0]) if inw(n)], {'read in part 6, night by night': {x: x for c in 'KJ' for x, n in zip(lit[c], LIGHT[c][:, 0]) if not inw(n)}}, show=False)
    print('\n1. THE DISK\'S LINE under the flare, off the drawing: %d K points, %d J points' % (len(LIGHT['K']), len(LIGHT['J']))); FIT = {}
    for c, said in (('K', '40 +- 3'), ('J', '40 +- 2')):
        n, m = LIGHT[c].T; k = (n >= 52452) & (n <= 52473.5) & ~((n >= 52458) & (n <= 52463)); a, cov = np.polyfit(n[k] - 52460, m[k], 1, cov=True); FIT[c] = a; s = np.std(m[k] - np.polyval(a, n[k] - 52460), ddof=2); u = (n >= 52455) & (n <= 52464.5); LOOK += 1 + int(u.sum()); print('   %s, %s: fades %.0f +- %.0f thousandths of a magnitude a day (the paper prints %s); its %d quiet nights stand x%.2f about it\n      light over the line, night by night: %s' % (c, UM[c], 1e3 * a[0], 1e3 * cov[0, 0] ** .5, said, k.sum(), 10 ** (.4 * s), '  '.join('%.2f x%.2f' % (x, 10 ** (.4 * (np.polyval(a, x - 52460) - y))) for x, y in zip(n[u], m[u]))))
    print('\n2. THE check_f UNDER THE FLARE, every pointing MJD 52452 to 52466: strength (over its error) | beat in the band | no top edge | hard color, 9 to 20 over 4 to 9 keV | counts a second a detector')
    for q in X:
        if 52452 <= float(q['mjd']) <= 52466: print('   %.2f  %5.1f%% (%3.0f) | %.3f [%.3f, %.3f] | %.3f [%.3f, %.3f] | %.3f | %5.0f' % (float(q['mjd']), swing(q), over(q), *(float(q[k]) for k in ('beat_band', 'beat_band_lo', 'beat_band_hi', 'beat_slid', 'beat_slid_lo', 'beat_slid_hi')), hard(q), counts(q)))
    n, m = LIGHT['K'].T; x = 10 ** (.4 * (np.polyval(FIT['K'], n - 52460) - m)); w = (n > 52455) & (n < 52465); on = n[w & (x > 1.25)]; before, after = n[w & (n < on[0])][-1], n[w & (n > on[-1])][0]; sw = np.array([swing(q) for q in X]); st = (t > 52455) & (t < 52465); up = t[st & (sw > 4)]; q0, q1 = t[st & (t < up[0])][-1], t[st & (t > up[-1])][0]
    print('   the light is over its disk (x1.25 or more) on every K night from %.2f to %.2f, on its line on %.2f and again on %.2f; the flicker stands over 4%% from %.2f to %.2f, under 2%% on %.2f and on %.2f' % (on[0], on[-1], before, after, up[0], up[-1], q0, q1)); LOOK += 2
    A, wA, dA, PA = (lambda L: (L, W_['WIDE']['band']['default'], None, None))(leg(NAME, 0, 'band')); L = A; print('   the beat in the band, along the path of every pointing, falls through the beats the light left at on the seven others (%s a second): %s' % (', '.join(f2(v) for v in sorted(X0['band'])), ', '.join('%.1f' % float(cross(L.u[(L.u > 52455) & (L.u < 52460)], L.lb[(L.u > 52455) & (L.u < 52460)], v, False)) for v in sorted(X0['band'])))); LOOK += 1
    lo, hi = [float(cross(L.u[(L.u > 52455) & (L.u < 52460)], L.lb[(L.u > 52455) & (L.u < 52460)], v, False)) for v in (X0['band'].max(), X0['band'].min())]
    print('   so had it left at a beat like theirs, its light was back at most %.1f days after the beat was (it came between %.1f and %.1f; the seven waited %s), and at most %.1f days after the last pointing with the flicker down' % (on[0] - lo, before, on[0], ', '.join('%.1f' % z['days'] for z in seven('band').values()), on[0] - q0)); print('   with no top edge the bright phase reads its own slow noise, 0.003 to 0.03 a second on most of these pointings, so on that ruler the beat never left and the flare can\'t be timed'); LOOK += 2
    print('\n3. THE RETURN: the day the light passes half between its own floor and its own top (K over its X-ray line, as on the other holes)')
    tt, pp = half(NAME, 1)[:2]; t1 = half(NAME, 1)[4]; print('   half day MJD %.1f [%.1f, %.1f]%s | the flicker is back on %.1f (printed), so %.1f of our days later' % (*reach(pp, tt, T_['half|band'], len(leg(NAME, 1, 'band').n)), np_(('half', 'band')), FLICK, t1 - FLICK)); LOOK += 1; ways = []; LB = {k: leg(NAME, 1, k) for k in RULERS}
    for c in ('K', 'J'):
        for p in (.48, 0.):
            for e in (52489., 52490.5, 52493., 52497.): BAND[0] = c; q = nights(HOLE, FLICK, e, p); z = turn(*q, 1); h = float(z[0][z[1].argmin()]); ways.append((c, p, e, len(q[0]), h, *(10 ** float(np.interp(h, LB[k].u, LB[k].lb)) for k in RULERS), *(later(LB['band'], LB['band'].lb, h, x) for x in AT['band'])))
    BAND[0] = 'K'; LOOK += len(ways); print('   other choices: color, power of the X-ray line taken off, last night, nights | half day | the beat that day, in the band and with no top edge | days after the beat passed the seven\'s slowest, middle, fastest leaving beat, in the band\n' + '\n'.join('      %s %.2f to %.1f, %d nights | %.1f | %.2f, %.2f | %.1f, %.1f, %.1f' % w for w in ways))
    for k in RULERS:
        z, q = beat(NAME, 1, k, t1); L = leg(NAME, 1, k); X_ = L.c[0]; own = float(np.interp(t1, L.u, X_) - np.interp(FLICK, L.u, X_)); LOOK += 2
        print('   %-11s the beat that day %s [%s, %s]%s a second; %s thousand own beats after the flicker\'s return | on the others the light came back at %s, and left at %s' % (SAY[k], *(f2(v) for v in wide(z, q, T_['beat|' + k])), np_(('beat', k)), Q(own), ', '.join(f2(v['x0'] - v['ratio']) for v in seven(k).values()), ', '.join(f2(v['x0']) for v in seven(k).values())))
        R = reads(k, t1); print('   %-11s had it left at the seven\'s slowest, middle and fastest leaving beat (%s): the light is back %s days after the beat | the seven: %s' % ('', ', '.join(f2(v) for v in AT[k]), ', '.join('%s [%s, %s]%s' % (*map(f1, wide(*R[w], T_['%s|%s' % (w, k)])), np_((w, k))) for w in ASK), ', '.join('%.1f' % v['days'] for v in seven(k).values()))); LOOK += 3
    HC = 'hard color (9 to 20 over 4 to 9 keV)'; SIX = [b for b in SEVEN if 'J1820' not in b]; hc = {b: float(np.interp(half(b, 0)[4], leg(b, 0, 'band').u, M_['things'](leg(b, 0, 'band'))[HC])) for b in SIX}; bk = lambda b, v, d: d - (lambda L: float(cross(L.u[L.u >= FROM(b, L)], M_['things'](L)[HC][L.u >= FROM(b, L)], v, True)))(leg(b, 1, 'band')); srt = sorted(hc.values()); LOOK += 3 + len(SIX)
    print('   by the hole\'s hard color instead of its beat (another reading of the state, no ceiling at 2 a second; middles, no bracket): the light left the six at %s; had it left here at the lowest, middle or highest of these, it is back %s days after the color was | the six on the same ruler: %s' % (', '.join('%.3f' % 10 ** v for v in hc.values()), ', '.join('%.1f' % bk(NAME, v, t1) for v in (srt[0], float(np.median(srt)), srt[-1])), ', '.join('%.1f' % bk(b, hc[b], half(b, 1)[4]) for b in SIX)))
    print('\n4. WHAT EACH RULE OF THE SEVEN NEEDS HERE: with its number from the seven returns, the beat this hole\'s light would have had to leave at. The light at the leaving is unseen: the first pointings of the bright phase read %d to %d counts' % (min(counts(q) for q in X[:4]), max(counts(q) for q in X[:4])))
    for k in RULERS:
        L = leg(NAME, 1, k); XX, SS = L.c; at = lambda c, u: float(np.interp(u, L.u, c)); b1, l1 = at(L.lb, t1), at(L.L, t1); R = S_['REAL'](k); print('   %s; on the seven the light left at %s to %s' % (SAY[k], f2(X0[k].min()), f2(X0[k].max())))
        for r in RULE:
            v = step(r, k)[S_['number'](k, R, r)[0]]; LOOK += 1
            if r == 'none': s = 'no wait: at %s, where it came back' % f2(b1)
            elif r == 'days': s = 'a wait of %.1f our days: the beat of MJD %.1f, %s' % (v, t1 - v, f2(at(L.lb, t1 - v)) + ' a second' if t1 - v > FLICK else 'before the flicker was back')
            elif r == 'own': u = float(np.interp(at(XX, t1) - v, XX, L.u)); s = 'a wait of %s thousand own beats: the beat of MJD %.1f, %s a second' % (Q(v), u, f2(at(L.lb, u)))
            elif r == 'ratio': s = 'a second set beat x%.2f slower than the first: at %s a second' % (10 ** v, f2(b1 + v))
            elif r == 'back': u = float(cross(L.u[L.u >= FLICK], L.lb[L.u >= FLICK], v, False)); s = 'one set beat for every return, %s a second: passed on MJD %.1f, %.1f days before this light came' % (f2(v), u, t1 - u)
            elif r == 'shone': g = [v * counts(q) for q in X[:4]]; lc = np.array([counts(q) for q in X]); uu = np.arange(t[0], t1, .05); cum = np.concatenate([[0], np.cumsum(np.interp(uu, t, lc)[1:] * .05)]); s = 'light shone out, %.1f days of the light at the leaving: the beat back by MJD %.1f to %.1f%s' % (v, *sorted(float(np.interp(cum[-1] - y, cum, uu)) for y in (min(g), max(g))), ', in the silence before the flicker\'s return' if float(np.interp(cum[-1] - min(g), cum, uu)) < FLICK else '')
            else: ll = [lg(counts(q)) for q in X[:4]]; s = 'a set beat that slides with the light to the %.2f: at %s to %s a second' % (v, f2(b1 + v * (min(ll) - l1)), f2(b1 + v * (max(ll) - l1)))
            print('      %-6s %s' % (r, s))
    print('\n5. THE STATE OF THE HOLE on the day each light was at half: flicker strength | hard color, 9 to 20 over 4 to 9 keV | counts a second a detector | beat in the band')
    def state(L, d): z = M_['things'](L); g = lambda v: float(np.interp(d, L.u, v)); return '%.0f%% | %.3f | %.0f | %s' % (100 * 10 ** g(z['flicker strength']), 10 ** g(z['hard color (9 to 20 over 4 to 9 keV)']), 10 ** g(z['light, all counts']), f2(g(L.lb)))
    for b in SEVEN:
        if 'J1820' in b: print('   %-22s its pointings are another telescope\'s: no color or strength on this ruler' % b); continue
        LOOK += 2; print('   %-22s leaving  %s\n   %-22s back     %s' % (b, state(leg(b, 0, 'band'), half(b, 0)[4]), '', state(leg(b, 1, 'band'), half(b, 1)[4])))
    LOOK += 1; print('   %-22s back     %s' % (NAME, state(leg(NAME, 1, 'band'), t1))); fl = [q for q in X if 52459 <= float(q['mjd']) <= 52461.5]; print('   %-22s %s' % (NAME + ', flare', '; '.join('MJD %.2f: %.0f%% | %.3f | %.0f | %.2f' % (float(q['mjd']), swing(q), hard(q), counts(q), float(q['beat_band'])) for q in fl)))
    print('\n6. THE NIGHTS NOT READ ABOVE, as they stand: magnitude, dereddened, companion off')
    for c in 'KJ': n, m = LIGHT[c].T; w = np.array([not inw(x) for x in n]); print('   %s: %s' % (c, '  '.join('%.1f %.2f' % z for z in zip(n[w], m[w]))))
    print('\n7. GX 339-4: ITS check_f ALSO CAME BACK FOR DAYS AT A TIME INSIDE THE BRIGHT PHASES. Every infrared night there, 1.65 um over visible (jet on 0.55 to 0.75, off 0.12 to 0.18), beside the strongest flicker of the 3 days before it')
    R = [l.rstrip('\n').split('\t') for l in open(H + '/raw/ah49/vizier/buxton2012_table3.tsv') if not l.startswith('#')][3:]; f = lambda s: float(s) if s.strip() else np.nan; N = np.array(sorted([f(r[0]) + 49999.5, f(r[15]) / f(r[3])] for r in R if len(r) > 15 and r[0].strip()[:1].isdigit())); G = [q for q in rd('ah49/gx/every.tsv') if q['pieces']]; gt = np.array([float(q['mjd']) for q in G]); gs = np.array([swing(q) for q in G]); rows, S = [], []
    PH = (('2002/03', 52412., 52717.), ('2004/05', 53234.5, 53461.), ('2006/07', 54148., 54227.), ('2010/11', 55304.5, 55593.))
    for nm, a, b in PH:
        u = (N[:, 0] >= a) & (N[:, 0] <= b); h = u & np.isfinite(N[:, 1]); bare = 0
        for d, hv in N[h]:
            p = (gt <= d) & (gt > d - 3)
            if not p.any(): bare += 1; continue
            j = np.flatnonzero(p)[gs[p].argmax()]; rows.append((nm, d, hv, gs[j], float(G[j]['beat_band']), d - gt[j], hard(G[j]), counts(G[j])))
        print('   %s, MJD %.0f to %.0f: %d infrared nights, %d with both colors; %d of these with a pointing in the 3 days before, %d without' % (nm, a, b, u.sum(), h.sum(), h.sum() - bare, bare))
    from scipy.stats import spearmanr
    A = np.array([r[1:4] for r in rows])
    for a, b, w in ((-99, 3, 'under 3%'), (3, 6, '3 to 6%'), (6, 9, '6 to 9%'), (9, 99, '9% or more')): k = (A[:, 2] >= a) & (A[:, 2] < b); LOOK += 1; print('      flicker %-11s %3d nights: color middle %.3f, highest %.3f' % (w, k.sum(), *((np.median(A[k, 1]), A[k, 1].max()) if k.any() else (np.nan, np.nan))) + (' (MJD %.2f, %.1f%% flicker, %.0f counts)' % (lambda r: (r[1], r[3], r[7]))(rows[int(np.flatnonzero(k)[A[k, 1].argmax()])]) if k.any() else ''))
    print('      the nights after 9% or more, one by one: ' + '; '.join('%s MJD %.2f color %.2f, %.1f%% at %.2f a second %.1f days before (hard color %.3f, %.0f counts)' % r for r in rows if r[3] >= 9))
    rk = lambda v: np.argsort(np.argsort(v)).astype(float); lt = np.array([r[7] for r in rows]); a_, b_, c_ = rk(A[:, 2]), rk(A[:, 1]), rk(lt); cc = lambda x, y: np.corrcoef(x, y)[0, 1]; part = (cc(a_, b_) - cc(a_, c_) * cc(b_, c_)) / np.sqrt((1 - cc(a_, c_) ** 2) * (1 - cc(b_, c_) ** 2)); LOOK += 1; print('      order of color with flicker %+.2f, of color with the X-ray light %+.2f, of flicker with the light %+.2f; color with flicker, the light held: %+.2f. The whole climb, %.3f to %.3f, is a few hundredths of the way to a lit jet (0.55 to 0.75)' % (cc(a_, b_), cc(b_, c_), cc(a_, c_), part, np.median(A[A[:, 2] < 3, 1]), np.median(A[A[:, 2] >= 9, 1])))
    H9 = [(nm, d) for nm, a, b in PH for d in gt[(gt > a) & (gt < b) & (gs >= 8)]]; print('      pointings at 8%% or more inside the bright phases: %d; every infrared night within 15 days after the first of each run, as days after: color' % len(H9)); runs = []
    for nm, d in H9:
        if not runs or nm != runs[-1][0] or d - runs[-1][2] > 6: runs.append([nm, d, d])
        runs[-1][2] = d
    says = lambda a, b: (lambda q: ', '.join('%.1f%% at %.2f a second, hard color %.3f' % (swing(z), float(z['beat_band']), hard(z)) for z in (q if len(q) < 4 else [min(q, key=lambda z: float(z['beat_band'])), max(q, key=lambda z: float(z['beat_band']))])) + ('' if len(q) < 4 else ' (slowest and fastest of %d)' % len(q)))([z for z in G if a - .001 <= float(z['mjd']) <= b + .001 and swing(z) >= 8])
    for nm, a, b in runs: e = next(z for m_, y, z in PH if m_ == nm); u = (N[:, 0] >= a) & (N[:, 0] <= min(a + 15, e)) & np.isfinite(N[:, 1]); LOOK += 1; print('         %s, flicker up MJD %.2f to %.2f (%s): %s' % (nm, a, b, says(a, b), '  '.join('%+.1f: %.2f' % (d - a, v) for d, v in N[u]) or 'no night'))
    g = np.random.default_rng(1543); W = np.arange(0, 16); seg = [N[(N[:, 0] >= a) & (N[:, 0] <= b) & np.isfinite(N[:, 1])] for _, a, b in PH]
    def by_wait(shift=None):
        o = []
        for w in W:
            x, y = [], []
            for i, s in enumerate(seg):
                c = s[:, 1] if shift is None else np.roll(s[:, 1], shift[i])
                for d, v in zip(s[:, 0], c):
                    p = (gt <= d - w + 1.5) & (gt > d - w - 1.5)
                    if p.any(): x.append(gs[p].max()); y.append(v)
            o.append((spearmanr(x, y)[0], len(x)))
        return np.array(o)
    real = by_wait(); null = np.array([by_wait([int(g.integers(3, max(4, len(s) - 3))) for s in seg])[:, 0] for _ in range(300)]); LOOK += len(W); print('      color against the strongest flicker w days before, order, for waits 0 to 15: ' + '  '.join('%d %+.2f' % (w, r) for w, r in zip(W, real[:, 0]))); print('      the strongest %+.2f at %d days; the nights slid round inside their own phases reach it at some wait in %.2f of 300' % (real[:, 0].max(), W[real[:, 0].argmax()], np.mean(null.max(1) >= real[:, 0].max())))
    print('\n8. DOES ONE SET VALUE BRING THE LIGHT BACK? What each hole showed on the day its light was at half, and the day told from the other holes\' values (one vote a hole), days off. MAXI J1820+070 is in the beat reader only (its own telescope)')
    ZZ = {}; hole = lambda b: b.split()[0]; RET = SIX + [NAME]
    for b in RET: L = leg(b, 1, 'band'); q = leg(b, 1, 'slid'); z = M_['things'](L); z['beat, in the band'] = L.lb; z['beat, no top edge'] = np.interp(L.u, q.u, q.lb); m = L.u >= FROM(b, L); ZZ[b] = L.u[m], {k: v[m] for k, v in z.items()}
    TT = {b: half(b, 1)[4] for b in RET}
    for name in ZZ[NAME][1]:
        v = {b: float(np.interp(TT[b], ZZ[b][0], ZZ[b][1][name])) for b in RET}; of = []
        for b in RET: vote = [np.mean([v[c] for c in RET if hole(c) == h]) for h in dict.fromkeys(map(hole, RET)) if h != hole(b)]; z = ZZ[b][1][name]; of.append(float(cross(ZZ[b][0], z, np.mean(vote), z[-20:].mean() > z[:20].mean())) - TT[b])
        LOOK += 1; print('   %-38s %s | spread x%.2f | days off %s | rms %.1f' % (name, ' '.join('%.3g' % 10 ** v[b] for b in RET), 10 ** np.std(list(v.values()), ddof=1), ' '.join('%+.1f' % x for x in of), np.sqrt(np.mean(np.square(of)))))
    print('   the order of the columns: ' + ', '.join(RET)); h = {b: 10 ** ZZ[b][1][HC] for b in RET}; print('   the hard color levels off: its middle over the last 8 days of each stretch %s; days from first reaching 0.95 of that to the light\'s half: %s' % (' '.join('%.3f' % np.median(h[b][-80:]) for b in RET), ' '.join('%.1f' % (TT[b] - ZZ[b][0][np.flatnonzero(h[b] >= .95 * np.median(h[b][-80:]))[0]]) for b in RET)))
    print('\nLOOKS: %d' % LOOK)
