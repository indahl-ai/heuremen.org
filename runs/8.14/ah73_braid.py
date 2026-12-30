# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

None
import os, sys
ARG = sys.argv[1:] or ['none']; sys.argv = ['x', 'none']; H = os.path.dirname(os.path.abspath(__file__)); D_ = {'__file__': H + '/ah73_phase.py', '__name__': 'x'}; exec(compile(open(H + '/ah73_phase.py').read(), 'ah73_phase.py', 'exec'), D_)
import csv, glob, html, json, re
import numpy as np
from concurrent.futures import ProcessPoolExecutor
Reader, squash, TURN, turns, fitwave, drift, RAW = (D_[k] for k in ('Reader', 'squash', 'TURN', 'turns', 'fitwave', 'drift', 'RAW')); T0 = 51910.00074287 + 239889601 / 86400; NW = 959; T = (NW - 1) * 7.; GX = np.arange(NW) / (NW - 1); PRINTED = {'421': T / 285, '501': T / 332}; far = lambda d: (d + .5) % 1 - .5
week = lambda m: np.round((np.asarray(m) - T0) / 7).astype(int)
def pool(wk, f, e):
    out = []
    if not (np.isfinite(f) & np.isfinite(e) & (e > 0)).all(): raise SystemExit('STOPPED: a row with a zero or missing error')
    for w in np.unique(wk[(wk >= 0) & (wk < NW)]): q = wk == w; v = 1 / e[q] ** 2; m = (v * f[q]).sum() / v.sum(); out.append((w, q.sum(), m, max(v.sum() ** -.5, f[q].std(ddof=1) / q.sum() ** .5 if q.sum() > 2 else 0)))
    return np.array(out)
def strand(jet, nm, clean=False):
    note = ''
    if nm == 'gamma':
        d = json.load(open(RAW + 'fermi_%s_weekly.json' % jet)); E = {a[0]: abs(float(a[2]) - float(a[1])) / 2 for a in d['flux_error']}; R = [(s, float(f), E[s]) for s, f in d['flux']]; have = {r[0] for r in R}; U = [(s, float(u) / 2, float(u) / 2) for s, u in d['flux_upper_limits'] if s not in have]; R = np.array(sorted(R + U)); z = R[:, 2] <= 0; R[z, 2] = R[z, 1] * np.median(R[~z, 2] / R[~z, 1]); P = pool(week(51910.00074287 + R[:, 0] / 86400), R[:, 1], R[:, 2]); note = '%d rows, %d upper limits kept at half, give or take half%s' % (len(R), len(U), ''.join('; the row at MJD %.1f has a printed error of zero and is kept with the usual share, %.2f of its light' % (51910.00074287 + v[0] / 86400, v[2] / v[1]) for v in R[z]))
    elif nm == 'X-ray': B = np.array([[float(v) for v in l.split()[:8]] for l in open(RAW + 'bat%sw.txt' % jet) if l.strip() and not l.startswith('#')]); P = pool(week(B[:, 0] + .5), B[:, 1], B[:, 2]); note = '%d days, %d flagged and kept' % (len(B), (B[:, 7] != 0).sum())
    elif nm == 'V':
        R = []
        for f in sorted(glob.glob(RAW + 'visible/ALLphot*.html')):
            for r in re.findall(r'<tr[^>]*>(.*?)</tr>', open(f, errors='replace').read(), re.S | re.I):
                c = [html.unescape(re.sub('<[^>]*>', '', v)).strip() for v in re.findall(r'<td[^>]*>(.*?)</td>', r, re.S | re.I)]
                if c and c[0] == 'Mrk ' + jet: R.append((float(c[3]) - 2400000.5, float(c[7]), float(c[6])))
        R = np.array(R); f = 10 ** (-.4 * (R[:, 1] - 13)); P = pool(week(R[:, 0]), f, f * np.maximum(R[:, 2], .005) * .921); note = '%d rows' % len(R)
    else:
        R = [(float(r['mjd']), float(r['mag']), float(r['magerr']), int(r['catflags'])) for r in csv.DictReader(open(RAW + 'visible/ztf_%s_%s.csv' % (jet, nm)))]; R = np.array(R); k = R[:, 3] == 0; note = '%d rows, %d flagged and %s' % (len(R), (~k).sum(), 'left out in this copy' if clean else 'kept'); R = R[k] if clean else R
        if len(R) < 60: return dict(nm=nm, note=note, few=1)
        f = 10 ** (-.4 * (R[:, 1] - 13)); P = pool(week(R[:, 0]), f, f * np.maximum(R[:, 2], .005) * .921)
    y, s = squash(P[:, 2], P[:, 3]); return dict(nm=nm, w=P[:, 0].astype(int), n=P[:, 1].astype(int), y=y, s=s, sd=np.sqrt(max(y.var() - np.mean(s ** 2), .1 * y.var())), swing=P[:, 2].std() / P[:, 2].mean(), note=note)
def grid(o, Y, N=NW):
    n = np.zeros(N, int); n[o['w']] = o['n']; w = np.zeros(N); w[o['w']] = 1 / (o['s'] ** 2 + Y.var(0).mean()); G = np.zeros((N, Y.shape[1])); G[o['w']] = Y
    if (n[o['w']] == 0).any() or (w[n == 0] != 0).any() or not (w[n > 0] > 0).all() or not np.isfinite(Y).all(): raise SystemExit('STOPPED: a week with no reading carries weight, or a filled one carries none (%s)' % o['nm'])
    return G, w
def flat(G, w, x=GX): d = drift(x); q = np.sqrt(w)[:, None]; return G - d @ np.linalg.lstsq(d * q, G * q, rcond=None)[0]
def match(A, B, K=(0,), slow=False, x=GX, least=0):
    (a, wa), (b, wb) = A, B; a, b = (flat(a, wa, x), flat(b, wb, x)) if slow else (a, b); n, m, out = len(a), len(b), []; full = ((wa[:min(n, m)] > 0) & (wb[:min(n, m)] > 0)).sum()
    for k in K:
        i = np.arange(max(0, -k), min(n, m - k)); w = np.sqrt(wa[i] * wb[i + k]); u = w > 0
        if u.sum() < max(20, least * full): out.append(np.full(max(a.shape[1], b.shape[1]), np.nan)); continue
        i = i[u]; w = w[u][:, None]; p, q = a[i], b[i + k]; p = p - (w * p).sum(0) / w.sum(); q = q - (w * q).sum(0) / w.sum(); out.append((w * p * q).sum(0) / np.sqrt((w * p * p).sum(0) * (w * q * q).sum(0)))
    return np.array(out)
def apart(v): v = v - v.mean(); c = np.array([(v[:len(v) - k] * v[k:]).sum() for k in range(len(v) // 3)]) / (v ** 2).sum(); z = np.argmax(c < 0) or len(c); return len(v) / (1 + 2 * c[1:z].sum())
def beat(a):
    jet, nm = a; o = strand(jet, nm)
    if 'few' in o: return o
    g = np.random.default_rng([73, int(jet), len(nm), ord(nm[0])]); R = Reader(o['w'] * 7., o['s'], o['sd'], T); R.x, R.top = GX[o['w']], NW; gn, fit0, wave = R.gain(o['y'][:, None]); c0 = PRINTED[jet]; amp = np.hypot(*wave[np.argmin(abs(TURN - c0))]); n0, per = 1000, 100; Y = R.flicker(fit0, n0 + 3 * per, g); Y = Y + g.normal(size=Y.shape) * o['s'][:, None]
    for i, m in enumerate((.5, 1, 2)): Y[:, n0 + i * per:n0 + (i + 1) * per] += m * amp * np.cos(2 * np.pi * (c0 * R.x[:, None] + g.random(per)))
    W = R.gain(Y)[0]; bar = np.percentile(W[:, :n0].max(0), 99); near = np.abs(TURN / c0 - 1) <= .15; k = gn[:, 0].argmax(); o.update(fit0=fit0, th=R.th[int(np.argmax(fit0))], amp=amp, best=TURN[k], gain=gn[k, 0], p=(W[:, :n0].max(0) >= gn[k, 0]).mean(), bar=bar, near=TURN[near][gn[near, 0].argmax()], near_p=(W[near, :n0].max(0) >= gn[near, 0].max()).mean(), plants=[(W[:, n0 + i * per:n0 + (i + 1) * per].max(0) > bar).mean() for i in range(3)], year=gn[np.argmin(abs(TURN - T / 365.25)), 0]); return o
def norm(R, o, n, g): F = R.flicker(o['fit0'], n, g); return F / np.sqrt(F.var(0).mean())
def lit(o, F, g, N=NW): Y = o['sd'] * F[o['w']] + g.normal(size=(len(o['w']), F.shape[1])) * o['s'][:, None]; return grid(o, Y, N)
def rd(N, x=None): r = Reader(np.arange(N) * 1., np.ones(N), 1., N - 1.); r.x, r.top = np.arange(N) / (N - 1) if x is None else x, NW; return r
def gaps(A, B, rho, taus, R, LA, LB, unit, K, g, n=400):
    N, out = len(R.x), {}
    for t in taus: q = rd(2 * N, np.r_[R.x, R.x + t / unit / (N - 1)]); q.t = R.t; L = np.linalg.cholesky(q.shape(*A['th'][:2]) + 1e-6 * np.eye(2 * N)); F = L @ g.normal(size=(2 * N, n)); out[t] = match(lit(A, F[N:], g, N), lit(B, rho * F[:N] + np.sqrt(max(1 - rho ** 2, 0)) * (LB @ g.normal(size=(N, n))), g, N), K, x=R.x)
    return out
def fits(G, obs):
    M = {t: (v.mean(1), np.linalg.inv(np.cov(v) + 1e-6 * np.eye(len(v)))) for t, v in G.items()}; c2 = lambda v, t: np.einsum('ik,ij,jk->k', v - M[t][0][:, None], M[t][1], v - M[t][0][:, None]); lim = {t: np.percentile(c2(v, t), 95) for t, v in G.items()}
    return [t for t in G if c2(obs[:, None], t)[0] <= lim[t]], {t: (c2(v, 0) > lim[0]).mean() for t, v in G.items() if t}
one = lambda o, R: np.linalg.cholesky(R.shape(*o['th'][:2]) + 1e-6 * np.eye(len(R.x)))
say = lambda ok, see: 'planted gaps told from none: %s | gaps the real curve allows, plus = gamma first: %s' % ('; '.join('%+g %.2f' % (t, v) for t, v in sorted(see.items())), ', '.join('%+g' % t for t in sorted(ok)) or 'none of those planted')
if __name__ == '__main__' and ARG[0] == 'guard':
    for jet in ('421', '501'):
        for nm in ('gamma', 'X-ray', 'V', 'r', 'g'): o = strand(jet, nm); print('Mrk %s %-5s: %3d weeks of %d with a reading, %3d empty; %s' % (jet, nm, len(o['w']), NW, NW - len(o['w']), o['note']) if 'few' not in o else 'Mrk %s %s: too few, %s' % (jet, nm, o['note']))
    try: pool(np.array([1, 1]), np.array([1., 2.]), np.array([.1, 0.])); raise RuntimeError('GUARD FAILED: a planted zero error went through')
    except SystemExit as x: print('planted zero error, refused: %s' % x)
    o = strand('501', 'X-ray'); e = np.setdiff1d(np.arange(NW), o['w'])[0]; grid(o, o['y'][:, None]); o = dict(o, w=np.r_[o['w'], e], n=np.r_[o['n'], 0], y=np.r_[o['y'], 1.], s=np.r_[o['s'], 9.])
    try: grid(o, o['y'][:, None]); raise RuntimeError('GUARD FAILED: a planted empty week went through')
    except SystemExit as x: print('planted empty week (number %d), refused: %s' % (e, x))
if __name__ == '__main__' and ARG[0] == 'read':
    jet = ARG[1]; assert jet in PRINTED, 'Mrk 180 is read last, and not here'; g = np.random.default_rng([73, int(jet), 1]); GAM = 'gamma 0.1-100 GeV'; NAME = {'gamma': GAM, 'X-ray': 'X-ray 15-50 keV', 'V': 'visible V', 'r': 'visible r', 'g': 'visible g'}
    with ProcessPoolExecutor(3) as p: S = {o['nm']: o for o in p.map(beat, [(jet, n) for n in ('gamma', 'X-ray', 'V', 'r', 'g')])}
    print('MRK %s. %d weeks of 7 days. LEDGER' % (jet, NW)); [print('  %-18s %s; weeks with a reading %d, empty %d (no weight anywhere)%s' % (NAME[k], o['note'], len(o['w']) if 'w' in o else 0, NW - len(o['w']) if 'w' in o else NW, '; spread of brightness %.3f of its mean, glow in' % o['swing'] if k in 'Vrg' and 'w' in o else '')) for k, o in S.items()]; S = {k: o for k, o in S.items() if 'few' not in o}
    print('\n1. THE BEAT, whole record only, %d lights looked at' % len(S))
    for k, o in S.items(): half = np.ptp(o['w']) / (NW - 1); print('  %-18s best %.1f turns a record (it covers %.2f of the record), gain %.1f, beat-free worlds as strong %.3f | near the printed %.1f turns: worlds as strong %.3f; a wave of the strength fitted there passes 1 in 100 in %.2f of plants, half as strong %.2f, twice %.2f | gain at a turn a year %.1f | %s' % (NAME[k], o['best'], half, o['gain'], o['p'], PRINTED[jet], o['near_p'], o['plants'][1], o['plants'][0], o['plants'][2], o['year'], 'PASSES 1 IN 100: read its halves' if o['p'] < .01 else 'A LEAD' if o['p'] < .05 else "CAN'T TELL" if o['plants'][1] < .5 else 'NO BEAT SEEN'))
    c = PRINTED[jet]; print('\n2. THE PHASE, what this record could tell at the printed %.1f turns, waves planted in all three strands' % c); three = [S[k] for k in ('gamma', 'X-ray', 'V')]; n = 600; RR = []
    for o in three: R = Reader(o['w'] * 7., o['s'], o['sd'], T); R.x, R.top = GX[o['w']], NW; RR.append((R, o, R.flicker(o['fit0'], n, g) + g.normal(size=(len(o['w']), n)) * o['s'][:, None]))
    CASE = {'in step': (0, 0), 'half a turn': (.5, 0), '1/pi, visible anywhere': (1 / np.pi, None), 'braid, one way round': (1 / 3, 2 / 3), 'braid, the other': (2 / 3, 1 / 3)}
    for m in (1, 2, 4):
        E = {}
        for nm, (px, pv) in CASE.items(): z = g.random(n) if pv is None else np.full(n, pv); P = [turns(fitwave(R, o['th'], Y + m * o['amp'] * np.cos(2 * np.pi * (c * R.x[:, None] - q)), c)) for (R, o, Y), q in zip(RR, (np.zeros(n), np.full(n, px), z))]; E[nm] = (P[0] - P[1]) % 1, (P[0] - P[2]) % 1
        d = lambda e, p: np.hypot(far(e[0] - p[0]), far(e[1] - p[1])); br = lambda e: np.minimum(d(e, (1 / 3, 2 / 3)), d(e, (2 / 3, 1 / 3))); st = lambda e: d(e, (0, 0)); hb = np.percentile(np.r_[br(E['braid, one way round']), br(E['braid, the other'])], 95); hs = np.percentile(st(E['in step']), 95); call = lambda e: (br(e) <= hb) & (st(e) > hs); h = np.percentile(np.abs(far(E['in step'][0])), 95); u = np.arange(0, 1, .001); luck = np.any([np.abs(far(u - p)) <= h for p in (0, .5, 1 / np.pi, 1 - 1 / np.pi, 1 / 3, 2 / 3)], 0).mean(); U = g.random((2, 40000))
        print('  waves at %g x the strength fitted: gamma to X-ray phase good to %.3f of a turn (95 in 100; 1/3 and 1/pi part only below about 0.004); a phase at random lands in reach of one of the four answers %.2f of the time\n    braid named on both free gaps: %s | random pairs of gaps %.2f' % (m, h, luck, '; '.join('planted %s %.2f' % (k, call(e).mean()) for k, e in E.items()), call(U).mean()))
    print('   LEDGER days: X-ray %d on file' % sum(1 for l in open(RAW + 'bat%sw.txt' % jet) if l.strip() and l[0] != '#'))
    print('\n3. THE SAME-TIME MATCH. Clean waves apart by 0: +1.00; 1/pi: -0.42; 1/3: -0.50; 1/2: -1.00. Called only if outside 99 in 100 of BOTH the made-up lights and the real ones slid 30 weeks or more'); RG = rd(NW); n = 1000; Z = {k: [norm(RG, o, n, g) for _ in range(2)] for k, o in S.items()}; far_k = [k for k in range(-(NW - 60), NW - 60) if abs(k) >= 30]; PAIR = [('gamma', 'X-ray'), ('gamma', 'V'), ('V', 'X-ray')] + [(a, b) for v in ('r', 'g') if v in S for a, b in (('gamma', v), (v, 'X-ray'))]; KEEP = {}
    for a, b in PAIR:
        A, B = S[a], S[b]; ga, gb = grid(A, A['y'][:, None]), grid(B, B['y'][:, None]); WA, WB = lit(A, Z[a][0], g), lit(B, Z[b][1], g); print('  %s against %s, %d weeks with both' % (NAME[a], NAME[b], ((ga[1] > 0) & (gb[1] > 0)).sum()))
        for nm, sl in (('drift in', False), ('drift slower than 4 turns out', True)):
            r = match(ga, gb, slow=sl)[0, 0]; w = match(WA, WB, slow=sl)[0]; s = match(ga, gb, far_k, sl, least=.67)[:, 0]; s = s[np.isfinite(s)]; near = match(ga, gb, range(-26, 27), sl, least=.5)[:, 0]; lo, hi = np.percentile(w, [.5, 99.5]); lo2, hi2 = np.percentile(s, [.5, 99.5]) if len(s) > 50 else (np.nan, np.nan); k = int(np.nanargmax(np.abs(near))) - 26; KEEP[a, b, sl] = r
            print('    %-30s %+.3f | made-up lights %+.2f to %+.2f, as strong %.3f | slid real ones %+.2f to %+.2f, as strong %.3f, about %.0f separate slides in %d | strongest within half a year %+.2f, %s | %s' % (nm, r, lo, hi, (np.abs(w) >= abs(r)).mean(), lo2, hi2, (np.abs(s) >= abs(r)).mean() if len(s) else np.nan, apart(s) if len(s) > 50 else 0, len(s), near[k + 26], 'same week' if k == 0 else '%s first by %d weeks' % (a if k > 0 else b, abs(k)), 'IN STEP' if r > max(hi, hi2) else 'MINUS' if r < min(lo, lo2) else "CAN'T TELL"))
        f = np.arange(0, 1, .05); q = 400; F, F2 = Z[a][0][:, :q], Z[b][1][:, :q]; V = np.arange(-1, 1.01, .1)
        for nm, sl in (('drift in', False), ('slow drift out', True)):
            r = KEEP[a, b, sl]; M = np.array([match(lit(A, F, g), lit(B, v * F + np.sqrt(max(1 - v * v, 0)) * F2, g), slow=sl)[0] for v in V]); ok = [round(float(v), 1) for v, mm in zip(V, M) if np.percentile(mm, 2.5) <= r <= np.percentile(mm, 97.5)]; mid = V[np.abs(np.median(M, 1) - r).argmin()]; KEEP[a, b, 'share'] = mid if not sl else KEEP[a, b, 'share']; txt = []
            for w_, ph in (('1/3', 1 / 3), ('1/pi', 1 / np.pi), ('1/2', .5)):
                rate = []
                for v in f: cy = g.uniform(4, 60, q); u = g.random(q); sg = g.choice([-1, 1], q); wv = lambda e: np.sqrt(2) * np.cos(2 * np.pi * (GX[:, None] * cy + u + e)); rate.append((match(lit(A, np.sqrt(1 - v) * F + np.sqrt(v) * wv(0), g), lit(B, np.sqrt(1 - v) * F + np.sqrt(v) * wv(sg * ph), g), slow=sl)[0] >= r).mean())
                good = [x for x, y in zip(f, rate) if y >= .05]; txt.append('%s: %.2f' % (w_, max(good)) if good else '%s: none' % w_)
            print('    %-15s shared part that gives %+.3f, plus in step, minus opposite: %+.1f, range %s to %s; lights wholly in step would match at %+.2f [%+.2f, %+.2f], and reach the real match %.2f of the time | largest hidden part still giving this match 5 times in 100, all the rest in step: %s' % (nm, r, mid, min(ok, default='none'), max(ok, default='none'), np.median(M[-1]), *np.percentile(M[-1], [2.5, 97.5]), (M[-1] >= r).mean(), '; '.join(txt)))
    A, B = S['gamma'], S['X-ray']; K = range(-6, 7); obs = match(grid(A, A['y'][:, None]), grid(B, B['y'][:, None]), K)[:, 0]; print('\n4. THE SHORTEST GAP, gamma 0.1-100 GeV against X-ray 15-50 keV, weekly, the whole match curve from 6 weeks before to 6 after. Days: ' + say(*fits(gaps(A, B, abs(KEEP['gamma', 'X-ray', 'share']), (0, 3.5, -3.5, 7, -7, 10.5, -10.5, 14, -14, 21, -21, 28, -28), RG, None, one(B, RG), 7, K, g), obs))); print('   match by gap, weeks -6 to +6: ' + ' '.join('%+.2f' % v for v in obs))
    R = [r for r in csv.DictReader(open(RAW + 'pairs_%s.tsv' % jet), delimiter='\t')]; d0 = 53416; N = 7918; day = np.array([int(float(r['mjd_start'])) for r in R]) - 56988; P = np.array([(float(r['gamma_cm2_s']), float(r['gamma_err'])) for r in R]) * 1e11; u = np.unique(day, return_index=True)[1]; y, s = squash(P[u, 0], P[u, 1]); M = day.max() + 1; A = dict(nm='HAWC', w=day[u], n=np.ones(len(u), int), y=y, s=s, sd=np.sqrt(max(y.var() - np.mean(s ** 2), .1 * y.var())), fit0=S['gamma']['fit0'], th=S['gamma']['th'])
    X = np.array([[float(v) for v in l.split()[:3]] for l in open(RAW + 'bat%sw.txt' % jet) if l.strip() and l[0] != '#']);
    y, s = squash(X[:, 1], X[:, 2]); B = dict(nm='BAT daily', w=X[:, 0].astype(int) - d0, n=np.ones(len(X), int), y=y, s=s, sd=np.sqrt(max(y.var() - np.mean(s ** 2), .1 * y.var())), fit0=S['X-ray']['fit0'], th=S['X-ray']['th']); a, (b, wb) = grid(A, A['y'][:, None], M), grid(B, B['y'][:, None], N); off = 56988 - d0; K = [off + k for k in range(-15, 16)]; r = match(a, (b, wb), K, x=np.arange(M) / M)[:, 0]; sl = [off + k for k in range(-off, N - M - off) if abs(k) >= 60]; z = match(a, (b, wb), sl, least=0)[:, 0]; z = z[np.isfinite(z)]
    lo, hi = np.percentile(z, [.5, 99.5]); k = int(np.nanargmax(np.abs(r))) - 15; print('\n5. DAYS: HAWC gamma above %s TeV against X-ray 15-50 keV, %d transits, %d days of record. Same day %+.3f; X-ray record slid 60 days or more %+.2f to %+.2f, as strong %.3f, about %.0f separate slides | strongest within 15 days %+.3f at %+d days (plus = gamma first) | %s' % ({'421': '2', '501': '3'}[jet], len(R), M, r[15], lo, hi, (np.abs(z) >= abs(r[15])).mean(), apart(z), r[k + 15], k, 'IN STEP' if r[15] > hi else 'MINUS' if r[15] < lo else "CAN'T TELL")); print('   match by gap, days -7 to +7: ' + ' '.join('%+.2f' % v for v in r[8:23]))
    q = (B['w'] >= off) & (B['w'] < off + M); Bs = dict(B, w=B['w'][q] - off, n=B['n'][q], y=B['y'][q], s=B['s'][q])
    RD = rd(M); sc = (M - 1) / T; th = lambda o: dict(o, th=(o['th'][0], o['th'][1] * sc, o['th'][2])); LA, LB = one(th(A), RD), one(th(Bs), RD); F, F2 = LA @ g.normal(size=(M, 400)), LB @ g.normal(size=(M, 400)); V = np.arange(0, 1.01, .1); rho = V[np.abs([np.median(match(lit(A, F, g, M), lit(Bs, v * F + np.sqrt(1 - v * v) * F2, g, M), x=RD.x)) - r[15] for v in V]).argmin()]
    print('   shared part planted %.1f. Days: %s' % (rho, say(*fits(gaps(th(A), th(Bs), rho, (0, 1, -1, 2, -2, 3, -3, 5, -5, 7, -7, 10, -10, 15, -15), RD, LA, LB, 1, range(-7, 8), g), r[8:23]))))
    for v in ('r', 'g'):
        o = strand(jet, v, True)
        if 'few' in o: print('   ZTF %s without its flagged rows: %s; every row carries a flag, so there is no second copy' % (v, o['note']))
        elif v in S: print('   ZTF %s without its flagged rows (%s): against gamma 0.1-100 GeV %+.3f, against X-ray 15-50 keV %+.3f' % (v, o['note'], match(grid(o, o['y'][:, None]), grid(S['gamma'], S['gamma']['y'][:, None]))[0, 0], match(grid(o, o['y'][:, None]), grid(S['X-ray'], S['X-ray']['y'][:, None]))[0, 0]))
