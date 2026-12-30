# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

None
import json, os, sys
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS', 'MKL_NUM_THREADS'): os.environ[_k] = '1'
import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); mode = (sys.argv[1:] or ['read'])[0]; keep = sys.argv; sys.argv = ['x', 'none']; lg = np.log10; ten = lambda v: 10. ** np.asarray(v)
def ex(f): d = {'__file__': H + '/' + f, '__name__': 'x'}; exec(compile(open(H + '/' + f).read(), f, 'exec'), d); return d
A, B, Vv = ex('ah46_ledger.py'), ex('ah46_ledger.py'), ex('ah46_ledger.py'); lit = A['lit']; COV = A['COV']; ND = ex('nodrop.py')
SET = H + '/ah55_joules_set.json'; OUT = 'ah55_joules_cover_out.txt'; SELF = [H + '/' + f for f in ('ah55_joules.py', 'ah55_joules_set.json', 'ah46_ledger.py', 'ah46_data.py', 'raw/ah55/j1820_xray_2_10.tsv', 'raw/ah49/vizier/buxton2012_table3.tsv', 'fall_days.py')]
h_, c_, eV = 6.62607015e-34, 2.99792458e8, 1.602176634e-19; NU = {'H': c_ / 1.65e-6, 'V': c_ / 545e-9, 'i': c_ / 763e-9, '9 GHz': 9e9, '15.5 GHz': 15.5e9}; JAN = 1e-29; DAY = 86400.
WIDE3, WIDE1 = 3.3, 3.4; EX = 5.0e3 * eV

def tie():
    s = open(H + '/ah33.py').read(); T = {'__file__': H + '/ah33.py', '__name__': 'x'}; exec(s[:s.index("if 'cover' in sys.argv:")], T); R, _ = T['table'](); x = A['LEG']['GX 339-4 2010/11']['x']['4 to 9 keV']; r = np.array([(q['day'], q['x'][0] * 1e-10 / ten(lit(x, np.array([q['day']]), 3)[0])) for q in R if q['x']]); return r[np.isfinite(r[:, 1])]
TIE = tie(); K9 = float(np.median(TIE[:, 1])) * 1e-3

def nights():
    N = []
    for l in open(H + '/raw/ah49/vizier/buxton2012_table3.tsv'):
        c = l.rstrip('\n').split('\t')
        try: N.append((float(c[0]) + 49999.5, float(c[15]) * 1e3, .03 * float(c[15]) * 1e3, 0., float(c[3]) * 1e3 if c[3].strip() else np.nan, float('*' in c[16])))
        except (ValueError, IndexError): continue
    return np.array(sorted(N))
N = nights(); xg = A['LEG']['GX 339-4 2010/11']['x']; COLOR = N[:, 1] / N[:, 4]; YEAR = (('2002/03', 52298, 52420), ('2004/05', 53000, 53250), ('2006/07', 54030, 54170), ('2010/11', 55150, 55320))
def ends(rule):
    o = {}
    for y, a, z in YEAR:
        k = np.where((N[:, 0] >= a) & (N[:, 0] <= z))[0]; t, f, c = N[k, 0], N[k, 1], COLOR[k]
        if rule == 'color': e = t[np.where(c >= .5)[0][-1]]
        elif rule == 'bright': e = t[[i for i in range(len(t)) if f[i] >= .8 * f[(t <= t[i]) & (t >= t[i] - 20)].max() and f[i] >= .3 * f[:i + 1].max()][-1]]
        else: a, e = {'2002/03': (52360, 52384), '2004/05': (53000, 53100), '2006/07': (54030, 54137), '2010/11': (55200, 55296)}[y]
        o[y] = (a, float(e))
    return o
UP = ends('color'); DN = {'2002/03': (52717.8, 52790), '2004/05': (53461.3, 53530), '2006/07': (54228.0, 54283), '2010/11': (55594.0, 55660)}
def switch(o):
    t, y = N[:, 0], N[:, 1]; z = UP[o][1]; best = y[(t >= z - 60) & (t <= z)].max(); dark = np.where((t > z) & (y < .25 * best))[0][0]; return best, np.where((t < t[dark]) & (t >= z - 60) & (y >= .5 * best))[0][-1], dark
def dress(M, up, more=()):
    M['LEG'].clear(); [M['LEG'].__setitem__('GX 339-4 ' + o, dict(x=xg, radio=N[:, :4].T, up=up[o], back=DN[o][0], down=DN[o], beat=None, unit='mJy, 1.65 um')) for o in up]; [M['LEG'].__setitem__('GX 339-4 ' + o, dict(x=xg, radio=N[:, :4].T, up=(a, m), back=m, down=(m, z), beat=None, unit='mJy, 1.65 um')) for o, a, m, z in more]; M['T0'].update({'GX 339-4 2002/03': (52717.5, 52718.1), 'GX 339-4 2004/05': (53459.5, 53463.1), 'GX 339-4 2006/07': (54227.6, 54228.4)}); return M
dress(B, UP); FLARE = (('2006 flare-up, never bright', 53750, 53849.9, 53960), ('2008 flare-up, never bright', 54600, 54668.9, 54770), ('2009 flare-up, never bright', 54880, 54914.0, 55060)); dress(Vv, UP, FLARE)

S = np.loadtxt(H + '/raw/ah55/j1820_xray_2_10.tsv', skiprows=1).T; J = A['LEG']['MAXI J1820+070 2018']; J['x']['2 to 10 keV at Earth, 1e-12 W/m2'] = (S[0], S[1] * 1e9, S[2] * 1e9); BAT = 1.26e-11 / .00022 * 1e-3; TOP = 65.8; SHARE = '1 to 10 keV (share of its top)'
flux = lambda X, t, gap=15: ten(lit((X[0], np.asarray(X[1]) / 1e-12), np.atleast_1d(np.asarray(t, float)), gap)) * 1e-12

XGX = (xg['4 to 9 keV'][0], xg['4 to 9 keV'][1] * K9); XJ = (S[0], S[1] * 1e-3); HOLD = {}
for o in ('2002/03', '2004/05', '2006/07', '2010/11'): HOLD['GX 339-4 %s near-infrared 1.65 um' % o] = (B, 'GX 339-4 ' + o, '4 to 9 keV', NU['H'], 1., XGX, .04, .015, False)
for o in ('2004/05', '2006/07', '2010/11'): HOLD['GX 339-4 %s radio 3.33 cm' % o] = (A, 'GX 339-4 ' + o, '4 to 9 keV', NU['9 GHz'], 1., XGX, .02, .015, o != '2010/11')
HOLD['MAXI J1820+070 2018 radio 1.93 cm'] = (A, 'MAXI J1820+070 2018', SHARE, NU['15.5 GHz'], TOP, XJ, .02, .04, False); NAME = 'ah55-joules-held'
def hold(key, g=None, K=1200, own=None, band=None, how='curve'):
    M, n, b_, nu, mjy, X, _, _, late = HOLD[key]; band = band or b_; d = M['LEG'][n]; old = d['beat']; k = X[1] > 0; d['beat'] = own or (X[0][k], X[1][k] / 1e-12)
    try:
        g = g or np.random.default_rng(5); v, me = M['rise'](n, band); ab = M['line'](v, me, g, K, how); rt, ry, re = M['fall'](n)
        if late: assert rt.min() >= d['down'][0]; o = np.median(M['on_line'](ab, lit(d['x'][band], np.array([d['down'][0]]), 15))) - 1.5; rt, ry, re = np.append(d['down'][0] - .01, rt), np.append(o, ry), np.append(.3, re)
        return rows(key, M['book'](n, band, rt, ry, ab, 1., g, re)), (v, me, ab, rt, ry, re)
    finally: d['beat'] = old
def rows(key, R): nu, mjy = HOLD[key][3:5]; e = lg(np.maximum(R[0], 1e-9) * mjy * JAN * nu * DAY); x = lg(np.maximum(R[13], 1e-9) * 1e-12 * 1e3); return np.array([e, x, e - x, R[5], R[3], R[2], R[6], R[7]])
wide = lambda v, w: np.median(v) + (v - np.median(v)) * w; q3 = lambda v: np.percentile(v, [50, 2.5, 97.5]); ASK = ('held energy', 'share of the X-ray energy', 'given back over held'); WIDEN = (1, 1.3, 1.7, 2.2, 3, 4, 5.5, 7.5, 10)
def plant(a):
    key, w, shape, f, seed, m = a; dark = .08 if 'near' in key else .03; M, n, band, nu, mjy, X, _, _, late = HOLD[key]; d = M['LEG'][n]; g = np.random.default_rng([seed, list(HOLD).index(key), int(10 * w), shape == 'slope', int(10 * f), 55]); old = d['beat']; k = X[1] > 0; d['beat'] = (X[0][k], X[1][k] / 1e-12)
    try:
        v, me = M['rise'](n, band); l_, x0 = M['line'](v, me, g, 240); ab = np.median(l_, 1); cur = lambda x: ab[0] + ab[1] * (x - x0) + ab[2] * (x - x0) ** 2; rt, ry, re = M['fall'](n); t0 = d['down'][0]; x = d['x'][band]; s = ab[3]; lx = lambda u: np.interp(u, x[0][x[1] > 0], lg(x[1][x[1] > 0]))
        if late: rt, re = np.append(t0 - .01, rt), np.append(.3, re)
        up = lambda t: np.clip((t - t0 - w / 2) / w, 0, 1) if shape == 'slope' else (t >= t0 + w) * 1.
        def wave(t): now = ten(cur(lx(t))); then = ten(cur(lx(np.maximum(t - w, t0)))); return now * (dark + (1 - dark) * up(t)) + f * (t > t0 + 1.5 * w) * np.maximum(then - now, 0)
        fine = np.arange(rt[0], rt[-1] + .01, .05); T = rows(key, M['book'](n, band, fine, lg(np.maximum(wave(fine), 1e-9)), (ab[:, None], x0)))[:, 0]; O = []
        for _ in range(m):
            y = lg(np.maximum(wave(rt), 1e-9)) + g.normal(0, np.hypot(re, s)); u = v.copy(); u[1] = cur(v[0]) + np.array([0 if i == me else np.median((v[1] - cur(v[0]))[v[3] == i]) for i in v[3]]) + g.normal(0, np.hypot(v[2], s)); R = rows(key, M['book'](n, band, rt, y, M['line'](u, me, g, 240), 1., g, re)); O.append([q3(R[i]) for i in (0, 2, 5)])
        return key, T[[0, 2, 5]], np.array(O)
    finally: d['beat'] = old
CASE = lambda key: [(w, s, f) for w in ((12, 18, 24) if 'near' in key else (5, 9, 13)) for s in ('step', 'slope') for f in (0., .6)]
need = lambda q, t: (t - q[0]) / max(q[2] - q[0], 1e-9) if t > q[0] else (q[0] - t) / max(q[0] - q[1], 1e-9)
def main():
    from concurrent.futures import ProcessPoolExecutor
    if mode in ('practice', 'cover'):
        seeds, m = ((55,), 40) if mode == 'practice' else ((3, 4), 50); W = json.load(open(SET)) if mode == 'cover' else {}
        if mode == 'cover': COV['plan'](NAME, SELF, [('%s, %s' % (k, a), s) for k in HOLD for a in ASK for s in seeds], OUT)
        J_ = [(k, w, s, f, q, m) for k in HOLD for w, s, f in CASE(k) for q in seeds]
        with ProcessPoolExecutor(4) as p: P = list(zip(J_, p.map(plant, J_, chunksize=2)))
        print('HOLDS OF KNOWN ENERGY planted on the real days (two shapes, three lengths, two shares given back): read over true, and how often the 95%% bracket holds the truth, %d sets a hold' % (m * len(CASE(list(HOLD)[0])) * len(seeds)))
        for k in HOLD:
            for i, a in enumerate(ASK):
                r = [(j[4], q, T[i]) for j, (_, T, O) in P if j[0] == k for q in O[:, i]]; x = np.array([q[0] - t for _, q, t in r]); say = (lambda v: 'x%.2f (middle half x%.2f to x%.2f)' % tuple(ten(np.percentile(v, [50, 25, 75])))) if i < 2 else (lambda v: '%+.2f off (middle half %+.2f to %+.2f)' % tuple(np.percentile(v, [50, 25, 75]))); nd = np.array([need(q, t) for _, q, t in r])
                if mode == 'practice': W.setdefault(k, {})[a] = float(max(1., np.ceil(10 * np.quantile(nd, .965)) / 10))
                hit = nd <= W[k][a]; print('  %-44s %-26s %s, widened x%.1f, held %.3f' % (k, a, say(x), W[k][a], hit.mean()))
                if mode == 'cover':
                    for s in seeds: u = np.array([z[0] == s for z in r]); COV['record'](NAME, SELF, .95, '%s, %s' % (k, a), int(hit[u].sum()), int(u.sum()), s, OUT, widths=[W[k][a] * (z[1][2] - z[1][1]) for z, b in zip(r, u) if b])
        if mode == 'practice': json.dump(W, open(SET, 'w'), indent=1)
        else: print('standing: %s' % (COV['standing'](NAME, SELF),))
    if mode == 'read': read()
f3 = lambda q, f='%.2g': (f + ' [' + f + ', ' + f + ']') % tuple(q)
def summed(t0, a, v, t): u = np.linspace(t0, max(t, t0 + 1e-6), max(3, int((t - t0) * 20))); return np.trapezoid(ten(np.interp(u, a, lg(v))), u) * DAY
def clock(n):
    y = {'2002/03': '2003', '2004/05': '2005', '2006/07': '2007', '2010/11': '2011'}.get(n[-7:])
    if y is None: b = J['beat']; return {'NICER': (b[0], b[1])} if 'J1820' in n else {}
    L = [l.split('\t') for l in open(H + '/raw/ah46/beats/every.tsv').read().split('\n') if l]; c = {k: i for i, k in enumerate(L[0])}; r = [l for l in L[1:] if l[0] == 'GX339-4 ' + y]; t = np.array([float(l[1]) for l in r]); return {'in the band': (t, np.array([float(l[c['path']]) for l in r])), 'no top edge': (t, np.array([float(l[c['slid_path']]) for l in r]))}
def beats(n, t): d = J if 'J1820' in n else B['LEG'][n]; return [summed(d['down'][0], a, v, t) / 1e3 if d['down'][0] <= t <= a[-1] + 1 else np.nan for a, v in clock(n).values()] if t >= d['down'][0] else [np.nan, np.nan]
def place():
    T = []; gx = [('near-infrared 1.65 um', B, NU['H'], N[:, 0], N[:, 1], np.zeros(len(N))), ('radio 3.33 cm', A, NU['9 GHz'], *RADIO)]
    for wave, M, nu, t, y, l in gx:
        L = {o: hold('GX 339-4 %s %s' % (o, wave))[1][2] for o in UP if 'GX 339-4 %s %s' % (o, wave) in HOLD}; mid = {o: (np.median(ab[0], 1)[:, None], ab[1]) for o, ab in L.items()}; win = {o: M['LEG']['GX 339-4 ' + o]['up'] for o in L}
        for a, b, c in zip(t, y, l):
            ax = lit(xg['4 to 9 keV'], np.array([a]), 15); leg, o = 'quiet, or no outburst named', None
            for q in L:
                if win[q][0] <= a <= win[q][1]: leg, o = 'way up', q
                elif win[q][1] < a < DN[q][0]: leg, o = 'past the color mark, going out' if wave.startswith('near') and a < N[switch(q)[2], 0] else 'bright, the jet dark', q
                elif DN[q][0] <= a <= DN[q][1]: leg, o = 'coming back', q
            for q, u, m, z in FLARE:
                if o is None and u <= a <= z: leg, o = q[:13] + (' up' if a <= m else ' down'), q
            due = np.mean([M['on_line'](mid[q], ax)[0, 0] for q in ([o] if o in mid else mid)]); T.append((wave, 'GX 339-4', leg, o or '', a, a - (DN[o][0] if o in DN else a), ten(ax[0]) * K9, b * JAN * nu, ten(due) * JAN * nu, bool(c)))
    ab = hold('MAXI J1820+070 2018 radio 1.93 cm')[1][2]; mid = (np.median(ab[0], 1)[:, None], ab[1])
    for a, b, c in zip(*J['radio'][[0, 1, 3]]):
        leg = 'way up' if a <= 58303.5 else 'bright, the jet dark' if a < J['down'][0] else 'coming back' if a <= 58500 else 'the flare-ups after'; ax = lit(J['x'][SHARE], np.array([a]), 15); T.append(('radio 1.93 cm', 'MAXI J1820+070', leg, '2018', a, a - J['down'][0], flux(XJ, a)[0], b * TOP * JAN * NU['15.5 GHz'], ten(M_on(mid, ax)) * TOP * JAN * NU['15.5 GHz'], bool(c)))
    return T
M_on = lambda mid, ax: A['on_line'](mid, ax)[0, 0]; u_, late_ = A['D']['gx_radio'](); RADIO = np.array(sorted([(v[0], v[1], v[3]) for v in u_] + [(v[0], v[1], v[3]) for v in late_])).T
def read():
    W = json.load(open(SET)); ok = COV['proven'](NAME, SELF); tag = 'proven' if ok else 'not proven'; g = np.random.default_rng(11)
    print("AH55, THE JOULES. Energy as it lands on one square meter here; no distance until part 5, no mass anywhere. Brackets are 95%%, %s on planted holds, with the cited factors' own errors in them. A number with no bracket is a middle only; the days, own beats and share of all that was due over the fall get their proven brackets from ah55_days.py, the share missing while held from ah55_dark.py, the seconds watched from ah55_filled.py." % tag)
    print('\n1. THE FACTORS\n   GX 339-4: one count (4 to 9 keV, a detector) = %.3g W/m2 of 3 to 9 keV light, middle of %d shared days, 95%% of them x%.2f to x%.2f' % (K9, len(TIE), *(np.percentile(TIE[:, 1], [2.5, 97.5]) / np.median(TIE[:, 1]))))
    print('   one photon: X-ray 5 keV, 0.248 nm, %.2e J | near-infrared 1.65 um, %.2e Hz, %.2e J | radio 3.33 cm, 9 GHz, %.2e J | radio 1.93 cm, 15.5 GHz, %.2e J' % (EX, NU['H'], h_ * NU['H'], h_ * NU['9 GHz'], h_ * NU['15.5 GHz']))
    print('\n2. THE HOLD, from the flicker\'s return until the wave is back on its own way-up line: energy kept back, the X-ray energy of the same stretch, the share, the photons'); KEEP = {}; SAVE = {}
    for key, (M, n, band, nu, mjy, X, sw, sx, late) in HOLD.items():
        R, (v, me, ab, rt, ry, re) = hold(key); w = W[key]; E, F = wide(R[0], w[ASK[0]]) + g.normal(0, sw, R.shape[1]), R[1] + g.normal(0, sx, R.shape[1]); s = wide(R[2], w[ASK[1]]) + g.normal(0, np.hypot(sw, sx), R.shape[1]); KEEP[key] = (E, F, s, R); big = WIDE1 if 'J1820' in key else WIDE3; d = M['LEG'][n]; x = d['x'][band]; k = rt >= d['down'][0]; on = (X[0] >= d['down'][0]) & (X[0] <= d['down'][0] + np.median(R[3])); gap = np.diff(np.concatenate([[d['down'][0]], X[0][on], [d['down'][0] + np.median(R[3])]])).max(); own = [beats(n, d['down'][0] + z) for z in q3(R[3])]
        print('  %s%s' % (key, ' (no visit near the return: the jet is put at 3% of its line there, as on the falls that have one)' if late else '')); print('     dark for %s thousand own beats (%s), %.1f of our days, while %.2g J/m2 of X-ray went by (%s)' % (' | '.join('%.0f' % v for v in own[0]), ' | '.join(clock(n)), np.median(R[3]), np.median(ten(F)), '2 to 10 keV' if 'J1820' in key else '3 to 9 keV'))
        print('     kept back %s J/m2 = %s of that X-ray, %s of the whole X-ray band | %.2f of everything the line called due over the whole fall on file, day 0 to day %.0f, so the length of the file sets it (how dark the hold is while it lasts: ah55_dark.py)' % (f3(q3(ten(E))), f3(q3(ten(s))), f3(q3(ten(s) / big)), np.median(R[4]), ex('fall_days.py')['fall_days'](key, *d['down'], x[0], rt, ry, 'mJy', say=lambda _: None)))
        print('     photons kept back %s a square meter, %s for each X-ray photon | given back later %s of what was held, then x%.2f of the line' % (f3(q3(ten(E) / (h_ * nu))), f3(q3(ten(s) * EX / (h_ * nu))), f3(q3(wide(R[5], w[ASK[2]]))), np.median(R[7])))
        print('     readings: %d on the way up of this hole, %d of this wave on this fall, %d X-ray readings inside the hold, longest stretch filled in between them %.1f days' % (len(v[0]), k.sum(), on.sum(), gap))
        SAVE[key] = dict(days=list(q3(R[3])), held=list(q3(ten(E))), xray=list(q3(ten(F))), share=list(q3(ten(s))), of_due=list(q3(R[4])), back=list(q3(wide(R[5], w[ASK[2]]))), photons=list(q3(ten(E) / (h_ * nu))), per_photon=list(q3(ten(s) * EX / (h_ * nu))), beats={c: [q[i] for q in own] for i, c in enumerate(clock(n))}, proven=bool(ok), scored='held, share, back, photons, per_photon; days and of_due in raw/ah55/days.json')
    print('\n   the share again, other fair choices of the way-up line (middles only; first is the one above): which nights end the way up, how the line bends, which X-ray counts it is laid on')
    for lab, rule, how, band in (('to the color mark, bent, 4 to 9 keV', 'color', 'curve', None), ('to 0.8 of its best, bent, 4 to 9 keV', 'bright', 'curve', None), ("AH46's windows, bent, 4 to 9 keV", 'radio', 'curve', None), ('to the color mark, straight, 4 to 9 keV', 'color', 'shared', None), ('to the color mark, bent, 9 to 20 keV', 'color', 'curve', '9 to 20 keV')):
        dress(B, ends(rule)); print('     %-42s %s' % (lab, ' | '.join('%s %.3g' % (k.replace('GX 339-4 ', '').replace('MAXI J1820+070 ', 'J1820 '), ten(np.median(hold(k, band=band, how=how)[0][2]))) for k in HOLD if not (band and 'J1820' in k) and (rule == 'color' or 'near' in k))))
    dress(B, UP)
    print('\n3. EVERY READING ON FILE, on the same lines: seen over due'); T = place(); legs = {}
    for r in T: legs.setdefault((r[0], r[1], r[2]), []).append(r)
    for (wave, hole, leg), r in legs.items():
        z = np.array([q[7] / q[8] for q in r if np.isfinite(q[8])]); x = np.array([q[6] for q in r if np.isfinite(q[6])]); sh = np.array([q[7] / q[6] for q in r if np.isfinite(q[6])]); print('   %-22s %-15s %-30s %4d readings, %4d with X-ray%s | seen over due %s | share of the X-ray light %s' % (wave, hole, leg, len(r), len(z), ', %d of them limits' % sum(q[9] for q in r) if any(q[9] for q in r) else '', 'x%.2f (middle two thirds x%.2f to x%.2f)' % tuple(np.percentile(z, [50, 16, 84])) if len(z) else 'none to lay it on', '%.2g (%.2g to %.2g), %d of them' % (*np.percentile(sh, [50, 16, 84]), len(sh)) if len(sh) else 'no X-ray flux on file'))
    ids = ['%s %s %.4f %d' % (r[0], r[1], r[4], i) for i, r in enumerate(T)]; use = [i for i, r in zip(ids, T) if r[2] in ('way up', 'coming back') and np.isfinite(r[8])]; ND['ledger']('AH55 both waves', ids, use, {why: {i: ('x%.3g of its line' % (r[7] / r[8]) if np.isfinite(r[8]) else '%.3g W/m2, no X-ray reading within 15 days' % r[7]) for i, r in zip(ids, T) if i not in set(use) and (r[2] if np.isfinite(r[8]) else 'no X-ray near it') == why} for why in sorted({r[2] if np.isfinite(r[8]) else 'no X-ray near it' for i, r in zip(ids, T) if i not in set(use)})}, show=False)
    with open(H + '/raw/ah55/readings.tsv', 'w') as o:
        o.write('wave\thole\tleg\toutburst\tmjd\tdays_after_flicker_return\town_beats_thousand\town_beats_ruler_2\txray_W_m2\tseen_W_m2\tdue_W_m2\tseen_over_due\tseen_over_xray\tlimit\n')
        for r in T: b = (beats('MAXI J1820+070 2018' if 'J1820' in r[1] else 'GX 339-4 ' + r[3], r[4]) + [np.nan])[:2] if r[2] == 'coming back' else [np.nan, np.nan]; o.write('\t'.join([*r[:4], '%.4f' % r[4], '%.3f' % r[5], *('%.1f' % v for v in b), *('%.4e' % v for v in (r[6], r[7], r[8], r[7] / r[8], r[7] / r[6])), str(int(r[9]))]) + '\n')
    print('\n   coming back, reading to reading (about nine a hold; all of them in raw/ah55/readings.tsv): own beats since the flicker, thousand (days) | X-ray, then seen and due, W/m2')
    for key in HOLD:
        n = HOLD[key][1]; r = [q for q in T if q[2] == 'coming back' and key == '%s %s %s' % (q[1], q[3], q[0])]; j = np.unique(np.linspace(0, len(r) - 1, 9).astype(int)); print('     %s\n        %s' % (key, ' | '.join('%.0f (%.1f d): X %.1e, seen %.1e, due %.1e = x%.2f' % (beats(n, r[i][4])[0], r[i][5], r[i][6], r[i][7], r[i][8], r[i][7] / r[i][8]) for i in j)))
    print('\n4. THE CONTROL AND THE WHOLE DARK STRETCH\n   the same sum on flare-ups that never went bright, from their brightest X-ray reading down: near-infrared kept back over the X-ray energy of the same stretch (nothing held reads 0; not proven)')
    for q, a, m, z in FLARE:
        n = 'GX 339-4 ' + q; d = Vv['LEG'][n]; d['beat'] = (XGX[0][XGX[1] > 0], XGX[1][XGX[1] > 0] / 1e-12); v, me = Vv['rise'](n, '4 to 9 keV'); ab = Vv['line'](v, me, np.random.default_rng(5), 1200); rt, ry, re = Vv['fall'](n); k = rt >= m; X_ = lit(xg['4 to 9 keV'], rt[k], 15); t = np.arange(m, rt[k][np.isfinite(X_)].max(), .05); L_ = Vv['on_line'](ab, np.interp(t, rt[k][np.isfinite(X_)], X_[np.isfinite(X_)])); y = np.interp(t, rt[k], ry[k]); net = ((ten(L_) - ten(y)) * JAN * NU['H']).sum(1) / (ten(np.interp(t, rt[k][np.isfinite(X_)], X_[np.isfinite(X_)])) * K9).sum(); print('     %s: %s of the X-ray energy over %.0f days down, %d nights, %d with X-ray' % (q, f3(q3(net), '%+.3f'), t[-1] - m, k.sum(), np.isfinite(X_).sum())); d['beat'] = None
    print('   the whole dark stretch, from the last night the jet was on until the flicker is back: near-infrared the line calls due less what came, if the way-up line held through the bright phase (over the lines: its X-ray is the disk\'s there; brackets not proven)')
    for o in UP:
        key = 'GX 339-4 %s near-infrared 1.65 um' % o; ab = hold(key)[1][2]; a, z = float(N[switch(o)[1], 0]), DN[o][0]; t = np.arange(a, z, .25); X_ = lit(xg['4 to 9 keV'], t, 15); X_ = np.interp(t, t[np.isfinite(X_)], X_[np.isfinite(X_)]); k = (N[:, 0] >= a - 2) & (N[:, 0] <= z + 2); y = np.interp(t, N[k, 0], lg(N[k, 1])); net = ((ten(A['on_line'](ab, X_)) - ten(y)) * JAN * NU['H']).sum(1) * .25 * DAY; xs = (ten(X_) * K9).sum() * .25 * DAY; near = np.mean([np.abs(N[k, 0] - q).min() <= 2 for q in t]); print('     %s: %s J/m2 not sent over %.0f days, %s of the %.2e J/m2 of X-ray; %.0f%% of those days have a near-infrared night within 2 days' % (o, f3(q3(net)), z - a, f3(q3(net / xs)), xs, 100 * near)); SAVE[key]['whole_dark'] = [*q3(net), z - a, xs]
    print('   the switch itself, way up: the last night at half its best or more, the first under a quarter after it, every night between; the light gone is the best of the last 20 lit days less the faintest of the first five dark nights')
    for o in UP:
        best, i, j = switch(o); t, y = N[:, 0], N[:, 1]; top = y[(t >= t[i] - 20) & (t <= t[i])].max(); low = y[j:j + 5].min(); xf = flux(XGX, t[j])[0]; gone = (top - low) * JAN * NU['H']; SAVE['GX 339-4 %s near-infrared 1.65 um' % o]['switch'] = dict(lit=float(t[i]), dark=float(t[j]), before_mJy=float(top), after_mJy=float(low), gone=float(gone), xray=float(xf)); print('     %s: lit to MJD %.1f, dark from MJD %.1f, so inside %.1f days; %.1f mJy, %.2e W/m2, down to %.1f mJy, %.2e W/m2; the light that went out is %.3f of the 3 to 9 keV light on the first dark night (%.2e W/m2) | over its best, night by night: %s' % (o, t[i], t[j], t[j] - t[i], top, top * JAN * NU['H'], low, low * JAN * NU['H'], gone / xf, xf, ' '.join('%.1f x%.2f' % (t[q], y[q] / best) for q in range(i, j + 5))))
    print('   MAXI J1820+070, the five nights read at 1.65 um after its jet came back (dust out, zero point 980 Jy)'); fv = []
    for l in open(H + '/raw/ah33_time/j1820_visible.tsv'):
        c = l.split('\t')
        if c[0] == 'SMARTS' and c[2] == 'H': t = float(c[1]); f = 980e3 * ten(-.4 * (float(c[3]) - .18 * 3.1 * .19)) * JAN * NU['H']; x = flux(XJ, t)[0]; b_ = ten(np.interp(t, *(lambda k: (J['x']['15 to 50 keV'][0][k], lg(J['x']['15 to 50 keV'][1][k])))(J['x']['15 to 50 keV'][1] > 0))) * BAT; rr = ten(lit((J['radio'][0], J['radio'][1]), np.array([t]), 5)[0]) * TOP * JAN * NU['15.5 GHz']; fv.append((t, f, x, rr)); print('     %.0f thousand own beats, %.1f days, MJD %.1f: near-infrared %.2e W/m2 | X-ray 2 to 10 keV %s, 15 to 50 keV %.2e | radio 1.93 cm %.2e | shares of the 2 to 10 keV light %s and %s' % (beats('MAXI J1820+070 2018', t)[0], t - J['down'][0], t, f, '%.2e' % x if np.isfinite(x) else 'none (the figure ends MJD %.1f)' % S[0, -1], b_, rr, *('%.2g' % (v / x) if np.isfinite(x) else '-' for v in (f, rr))))
    SAVE['MAXI J1820+070 near-infrared nights'] = fv
    print('\n5. AT THE SOURCE: MAXI J1820+070 by its parallax, 2.96 +- 0.33 kpc, as if sent out evenly to all sides (brackets carry the distance\'s error; the X-ray ones are not proven on plants)'); d_ = np.clip(g.normal(2.96, .33, 1200), 1.5, None) * 3.0856775814913673e19; sph = 4 * np.pi * d_ ** 2; key = 'MAXI J1820+070 2018 radio 1.93 cm'; E, F, s, R = KEEP[key]; q = {'radio kept back, J': ten(E) * sph, 'X-ray the same stretch, 2 to 10 keV, J': ten(F) * sph, 'X-ray the same stretch, 1 to 100 keV, J': ten(F) * sph * WIDE1, 'radio photons kept back': ten(E) * sph / (h_ * NU['15.5 GHz']), 'near-infrared 1.65 um on MJD %.1f, W' % fv[0][0]: fv[0][1] * sph, 'X-ray 2 to 10 keV that day, W': fv[0][2] * sph, 'radio 1.93 cm that day, W': fv[0][3] * sph, 'brightest 2 to 10 keV light, W': S[1].max() * 1e-3 * sph}
    [print('     %-48s %s' % (k, f3(q3(v)))) for k, v in q.items()]; SAVE['at the source, MAXI J1820+070'] = {k: list(q3(v)) for k, v in q.items()}; json.dump(SAVE, open(H + '/raw/ah55/joules.json', 'w'), indent=1)
if __name__ == '__main__': sys.argv = keep; main()
