# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

None
import functools, json, os, sys, warnings; warnings.filterwarnings('ignore')
os.environ.setdefault('OMP_NUM_THREADS', '1')
from concurrent.futures import ProcessPoolExecutor
import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); W = H + '/raw/grs1915/xte/'; mode = sys.argv[1] if __name__ == '__main__' else ''
def lib(f, *swap):
    a = sys.argv; sys.argv = ['x', 'none', '']; s = open(H + '/' + f).read()
    for x, y in swap: assert s.count(x) == 1, (f, x); s = s.replace(x, y)
    N = {'__file__': H + '/' + f, '__name__': 'x'}; exec(s, N); sys.argv = a; return N
@functools.lru_cache(None)
def FL(): return lib('grs1915_flat.py')
@functools.lru_cache(None)
def whole():
    None
    import hashlib
    D = json.load(open(W + 'whole.json')); bad = [f for f, s in D['sha'].items() if hashlib.sha256(open(H + '/' + f, 'rb').read()).hexdigest()[:16] != s]; assert not bad, 'whole.json was made by another version of %s' % bad
    Z = np.load(W + 'whole.npz'); return [r for r in D['pointings'] if r['runs']], {k: Z[k] for k in Z.files}, [r for r in D['pointings'] if not r['runs']]
def kind(end, beat, deep, long): return 'end not seen' if not end else 'beat not standing' if not beat else ('fired, deep dip' if deep else 'fired, quiet stretch') if long else 'under 100 s, deep' if deep else 'under 100 s, quiet'
@functools.lru_cache(None)
def runs():
    None
    P, A, _ = whole(); R = []; sw = FL()['swings']
    for r in P:
        Q = []; at = r['at']
        for a, b in r['runs']: Q.append(dict(fold=r['fold'], obs=r['obs'], a=a, b=b, at=at, tt=r['t0'] + a / 86400, day=int(r['t0'] + 1e-6), on=r['on'], stretch=[])); at += b - a
        for s in r['rows']:
            end = s['cut'] not in ('end', 'both') and not s['open']; beat = s['sure'] >= .6; deep = beat and s['low_pitch'] < 5.5; n = s['spike_s'] - s['a']; t1 = s['spike_s'] if end else s['b']; q = min(Q, key=lambda q: max(q['a'] - t1, t1 - q['b'], 0)); off = max(q['a'] - t1, t1 - q['b'], 0); assert off <= (10 if end else 60), (r['obs'], s['a'], t1, off, end)
            q['stretch'].append(dict(t0=s['a'], t1=int(np.clip(t1, q['a'], q['b'])), end=end, fired=end and beat and n >= 100, deep=deep, beat=beat, pitch=s['low_pitch'], length=n, start=s['cut'] not in ('start', 'both'), kind=kind(end, beat, deep, n >= 100), row=s))
        for q in Q: q['stretch'].sort(key=lambda s: s['t1']); F = A['F'][q['at']:q['at'] + q['b'] - q['a']]; k = len(F) > 20; q['swing'] = [(q['a'] + x, q['a'] + y) for x, y in sw(F, 1.5)] if k else []; q['big swing'] = [(q['a'] + x, q['a'] + y) for x, y in sw(F, 2.)] if k else []
        R += Q
    R.sort(key=lambda q: q['tt']); flat = 0
    for i, q in enumerate(R): q['id'] = i; q['flat'] = flat; flat += q['b'] - q['a']
    return R
def center(t): return FL()['P']['center'](t)
YEAR = lambda mjd: int(1996 + (mjd - 50083) // 365.25)

ORBIT, ERR = 33.85, .16
GRID = 1 / np.arange(1 / 3000, 1 / 2, 1 / 24000)
def days(pick):
    None
    D = {}
    for q in runs():
        if q['b'] - q['a'] >= 200: v = D.setdefault(q['day'], [[], 0., False]); v[0].append((q['tt'], q['b'] - q['a'])); v[1] += q['b'] - q['a']; v[2] |= any(pick(s) for s in q['stretch'])
    k = sorted(D); return np.array([np.average([x for x, _ in D[d][0]], weights=[w for _, w in D[d][0]]) for d in k]), np.array([D[d][1] for d in k]) / 1000, np.array([D[d][2] for d in k], float)
def rate(y, E):
    None
    lo, hi = 1e-6, 50.
    for _ in range(60): m = np.sqrt(lo * hi); lo, hi = (m, hi) if (1 - np.exp(-m * E)).sum() < y.sum() else (lo, m)
    return np.sqrt(lo * hi)
def mood(t, y, E, width):
    None
    K = np.exp(-.5 * ((t[:, None] - t[None]) / width) ** 2); r = (K @ y + .5 * y.mean()) / (K @ E + .5 * E.mean()); m = r.copy()
    for _ in range(4): p = K @ (1 - np.exp(-m * E)) + .5 * y.mean(); m = m * (K @ y + .5 * y.mean()) / p
    return m
def score(t, Y, E, P, width=None):
    None
    Y = np.atleast_2d(Y.T).T; C, S = np.cos(2 * np.pi * t[None] / P[:, None]), np.sin(2 * np.pi * t[None] / P[:, None]); out = np.empty((len(P), Y.shape[1]))
    for j in range(Y.shape[1]):
        y = Y[:, j]; mu = (rate(y, E) if width is None else mood(t, y, E, width)) * E; p = np.clip(1 - np.exp(-mu), 1e-9, 1); g = mu * (y / p - 1); w = mu ** 2 * np.exp(-mu) / p; g = g - w * g.sum() / w.sum(); a, b, cc, ss, cs, c, s = C @ g, S @ g, C ** 2 @ w, S ** 2 @ w, (C * S) @ w, C @ w, S @ w; W0 = w.sum(); cc, ss, cs = cc - c * c / W0, ss - s * s / W0, cs - c * s / W0; det = np.maximum(cc * ss - cs ** 2, 1e-9); out[:, j] = (a * a * ss - 2 * a * b * cs + b * b * cc) / det
    return out
def slid(y, g, n):
    None
    return np.stack([np.roll(y, int(k)) for k in g.integers(20, len(y) - 20, n)], 1)
band = lambda P: np.abs(P - ORBIT) <= 2 * ERR
FINE = np.unique(np.r_[GRID[(GRID > 30) & (GRID < 38)], np.linspace(ORBIT - 2 * ERR, ORBIT + 2 * ERR, 17)])
def made(a):
    None
    t, y, E, P0, A, seed, width, cut = a; g = np.random.default_rng(seed); m = np.roll(mood(t, y, E, 15.), int(g.integers(20, len(y) - 20))); lam = m * (1 + A * np.cos(2 * np.pi * (t / P0 + g.random()))) if P0 else m; lam = lam * rate(y, E) / max(np.average(lam, weights=E), 1e-9); z = (g.random(len(t)) < 1 - np.exp(-lam * E)).astype(float)
    if z.sum() < 5: return np.nan, np.nan, np.nan
    s = score(t, z, E, FINE, width)[:, 0]; w = score(t, z, E, GRID, width)[:, 0]; return s[band(FINE)].max(), w.max(), GRID[w.argmax()]
def nul(a): t, y, E, seed, n, width, P = a; return score(t, slid(y, np.random.default_rng(seed), n), E, P, width)
KINDS = {'deep dips': lambda s: s['fired'] and s['deep'], 'quiet stretches': lambda s: s['fired'] and not s['deep']}
WIDTH = {'the whole record at one rate': None, 'against its own mood of the 40 days around': 40.}
if mode == 'twin':
    P, A, _ = whole(); N = {(r['fold'], r['obs'], q['a']): q for r in P if r['fold'] != 'all/' for q in r['rows']}; T = FL()['W']['dips'](); K = ('b', 'cut', 'sec', 'beats', 'low_pitch', 'low_at', 'end_pitch', 'low_light', 'spike', 'hard', 'sure', 'jump', 'open', 'spike_s'); off = {}
    for r in T:
        q = N[(r['fold'], r['obs'], r['a'])]
        for k in K:
            if (r[k] != q[k] if isinstance(r[k], (str, bool, int)) else not np.isclose(r[k], q[k], rtol=1e-6, atol=1e-9)): off.setdefault(k, []).append(q[k] - r[k] if not isinstance(r[k], (str, bool)) else (r[k], q[k]))
    print('%d quiet stretches on the first machine, %d on the second; %d numbers compared: ' % (len(T), len(N), len(T) * len(K)) + ('; '.join('%s differs on %d, by %s' % (k, len(v), sorted(set(v))) for k, v in off.items()) or 'all the same'))
if mode == 'table':
    P, A, none = whole(); R = runs(); T0 = {(r['fold'], r['obs']): r['t0'] for r in P}; B = center([q['tt'] + z / 86400 for q in R for z in (0, q['b'] - q['a'])]).reshape(-1, 2); K = {}; out = {}
    def outside(d):
        None
        v = []
        for q in R:
            if q['day'] == d: m = A['F'][q['at']:q['at'] + q['b'] - q['a']].copy(); [m.__setitem__(slice(max(s['t0'] - q['a'], 0), max(s['row']['b'] - q['a'], 0)), np.nan) for z in R if z['obs'] == q['obs'] and z['fold'] == q['fold'] for s in z['stretch']]; v.append(m[np.isfinite(m)])
        v = np.concatenate(v); return (float(np.median(v)) if len(v) > 10 else np.nan), len(v)
    seen = ['\t'.join(map(str, (q['obs'], '%.6f' % B[i][0], '%.6f' % B[i][1], q['b'] - q['a'], '%.0f' % q['on'], sum(s['fired'] and s['deep'] for s in q['stretch']), sum(s['fired'] and not s['deep'] for s in q['stretch'])))) for i, q in enumerate(R)]
    open(H + '/grs1915_whole_seen.tsv', 'w').write('# GRS 1915+105, every unbroken run of seconds on the hole (holes of 2 s or less bridged) in RXTE\'s whole record, by grs1915_line.py; MJD, TDB, Solar System center\npointing\tstart\tstop\tseconds\tdetectors_on\tfired_deep_dips\tfired_quiet_stretches\n' + '\n'.join(seen) + '\n'); rows = []; flat = []
    for i, q in enumerate(R):
        bj = lambda s: '%.6f' % (B[i][0] + (s - q['a']) / 86400)
        if i: flat.append((q['id'], q['day'], '', 'gap', q['flat'], q['flat'], '%.6f' % B[i - 1][1], '%.6f' % B[i][0], '%.0f' % ((B[i][0] - B[i - 1][1]) * 86400), '', ''))
        for s in q['stretch']:
            r = s['row']; K[s['kind']] = K.get(s['kind'], 0) + 1; flat.append((q['id'], q['day'], q['obs'], s['kind'], q['flat'] + max(s['t0'] - q['a'], 0), q['flat'] + s['t1'] - q['a'], bj(s['t0']), bj(s['t1']), s['t1'] - s['t0'], '%.2f' % s['pitch'] if s['beat'] else '', int(s['start'])))
            if s['length'] < 100: continue
            if q['day'] not in out: out[q['day']] = outside(q['day'])
            nu = A['s_nu'][r['nu_at']:r['nu_at'] + r['sec']]; m = s['length']; L = A['F'][q['at']:q['at'] + q['b'] - q['a']][max(s['t0'] - q['a'], 0):max(s['t1'] - q['a'], 1)]; mid = float(np.nanmedian(L)) if np.isfinite(L).any() else np.nan; lo, ns = out[q['day']]; why = '; '.join(w for w, k in (('beat not standing', not s['beat']), ('end not seen', not s['end'])) if k); f = lambda v, d=2: '' if not np.isfinite(v) else '%.*f' % (d, v)
            rows.append((float(bj(s['t1'])), (q['obs'], bj(s['t0']), bj(s['t1']), s['length'], int(s['start']), int(s['fired']), why, f(r['sure']), f(s['pitch']), f(float(np.median(nu[max(m - 25, 0):max(m - 5, 1)])) if len(nu) > 10 else np.nan), r['low_at'], f(r['jump']), f(r['low_light'], 0), f(mid, 0), f(lo, 0), ns, f(r['hard'], 3), '%.0f' % q['on'])))
        for lo, up in q['swing']: flat.append((q['id'], q['day'], q['obs'], 'big swing' if any(lo == x[0] for x in q['big swing']) else 'swing', q['flat'] + lo - q['a'], q['flat'] + up - q['a'], bj(lo), bj(up), up - lo, '', ''))
    rows.sort(); HEAD = 'pointing start end length_s start_seen fired why_not beat_share lowest_pitch release_pitch bottom_after_s closing_jump light_low light_middle light_outside outside_rests_on_s top_band_over_bottom detectors_on'.split(); open(H + '/grs1915_whole_fired.tsv', 'w').write('# GRS 1915+105, every quiet stretch of 100 s or more in RXTE\'s whole record, by grs1915_line.py, the columns of grs1915_fired.tsv; start and end MJD (TDB, Solar System center); light in counts/s per detector; pitch in turns a second; start_seen 0 = the length is at least\n' + '\t'.join(HEAD) + '\n' + '\n'.join('\t'.join(map(str, r)) for _, r in rows) + '\n')
    open(H + '/grs1915_whole_flat.tsv', 'w').write('# GRS 1915+105, all of RXTE\'s seen time laid end to end, by grs1915_line.py; flat = seconds of seen time since the first; start and end MJD (TDB, Solar System center). The columns of grs1915_flat.tsv\nrun\tday\tpointing\tkind\tflat_start\tflat_end\tstart\tend\tseconds\tlowest_pitch\tstart_seen\n' + '\n'.join('\t'.join(map(str, r)) for r in flat) + '\n')
    S = [(q, s) for q in R for s in q['stretch']]; F = {k: [(q, s) for q, s in S if f(s)] for k, f in KINDS.items()}; print('%d pointings with light on the hole, %d without; %d unbroken runs, %d s on %d days, %s to %s' % (len(P), len(none), len(R), sum(q['b'] - q['a'] for q in R), len({q['day'] for q in R}), YEAR(R[0]['tt']), YEAR(R[-1]['tt']))); print('quiet stretches of 50 s or more: %d = ' % sum(K.values()) + ', '.join('%s %d' % (k, v) for k, v in sorted(K.items(), key=lambda z: -z[1])))
    print('FIRED TICKS: %d = %s' % (sum(map(len, F.values())), ', '.join('%s %d on %d days' % (k, len(v), len({q['day'] for q, _ in v})) for k, v in F.items()))); old = {(l.split('\t')[0], int(float(l.split('\t')[3]))) for l in open(H + '/grs1915_fired.tsv') if l[0].isdigit() and l.split('\t')[5] == '1'}; new = {(q['obs'], s['length']) for q, s in S if s['fired']}; print('the 171 fired ticks of the first table: %d of %d are in this one' % (len(old & new), len(old)))
    print('\nyear   days  1,000 s seen  detectors on | deep dips: fired, days, lowest pitch (middle), a 10,000 s | quiet stretches: fired, days, a 10,000 s')
    for y in sorted({YEAR(q['tt']) for q in R}):
        Q = [q for q in R if YEAR(q['tt']) == y]; T = sum(q['b'] - q['a'] for q in Q); a, b = ([(q, s) for q, s in F[k] if YEAR(q['tt']) == y] for k in F); print('%d %5d %10.0f %12.1f    | %4d %4d %6s %6.2f | %4d %4d %6.2f' % (y, len({q['day'] for q in Q}), T / 1000, np.average([q['on'] for q in Q], weights=[q['b'] - q['a'] for q in Q]), len(a), len({q['day'] for q, _ in a}), '%.2f' % np.median([s['pitch'] for _, s in a]) if a else '', 1e4 * len(a) / T, len(b), len({q['day'] for q, _ in b}), 1e4 * len(b) / T))
if mode == 'clocks':
    s = open(H + '/grs1915_flat.py').read(); s = s[s.index("if mode == 'clocks':"):]; assert s.count('np.load(TR)') == 1; N = FL(); P, A, _ = whole(); T0 = {(r['fold'], r['obs']): r['t0'] for r in P}; R = runs()
    class Tracks:
        def __getitem__(z, k): i, n = k.split('_'); q = R[int(i)]; return A[n][q['at']:q['at'] + q['b'] - q['a']]
    N['mode'], N['runs'], N['TRACKS'] = 'clocks', runs, Tracks(); N['readers'] = lambda: {f: {'day': lambda o, x, f=f: T0[(f, o)] + x / 86400} for f in ('', 'more/', 'unseen/', 'all/')}; exec(s.replace('np.load(TR)', 'TRACKS'), N)
if mode == 'rhythmplant':
    with ProcessPoolExecutor(4) as p:
        for k, f in KINDS.items():
            t, E, y = days(f); t = center(t); print('\n%s: %d days from %d to %d, %d of them fired, %.0f,000 s seen; made-up firings on these dates, 120 sets of each' % (k.upper(), len(t), YEAR(t[0]), YEAR(t[-1]), y.sum(), E.sum()))
            for tag, w in WIDTH.items():
                X = np.concatenate(list(p.map(nul, [(t, y, E, i, 100, w, FINE[band(FINE)]) for i in range(4)])), 1).max(0); Y = np.concatenate(list(p.map(nul, [(t, y, E, 10 + i, 100, w, GRID) for i in range(4)])), 1).max(0); c1, c2 = np.quantile(X, .95), np.quantile(Y, .95); print('  %s | a wave counts when the slid firings reach it 5 times in 100: %.1f at the orbit, %.1f anywhere' % (tag, c1, c2))
                for name, P0, a in (('none', None, 0), ('at the orbit, half', ORBIT, .5), ('at the orbit, full', ORBIT, 1.), ('at 590 days, half', 590., .5), ('at 590 days, full', 590., 1.), ('at 17 days, full', 17., 1.)): v = np.array(list(p.map(made, [(t, y, E, P0, a, 1000 + i, w, None) for i in range(120)], chunksize=4))); v = v[np.isfinite(v[:, 0])]; hit = v[:, 1] > c2; print('     planted %-20s called at the orbit %3.0f in 100 | called anywhere %3.0f in 100%s' % (name, 100 * (v[:, 0] > c1).mean(), 100 * hit.mean(), ', at the right period (3 in 100) %3.0f' % (100 * (hit & (abs(v[:, 2] / P0 - 1) < .03)).mean()) if P0 else ''))
if mode == 'rhythm':
    looked = 0
    with ProcessPoolExecutor(4) as p:
        for k, f in KINDS.items():
            t, E, y = days(f); t = center(t); print('\n%s: %d days, %d fired' % (k.upper(), len(t), y.sum()))
            for tag, w in WIDTH.items():
                s = score(t, y, E, FINE, w)[:, 0]; b = band(FINE); X = np.concatenate(list(p.map(nul, [(t, y, E, i, 250, w, FINE[b]) for i in range(4)])), 1).max(0); a = score(t, y, E, GRID, w)[:, 0]; Y = np.concatenate(list(p.map(nul, [(t, y, E, 20 + i, 250, w, GRID) for i in range(4)])), 1); top = []; m = a.copy()
                for _ in range(5): i = int(m.argmax()); top.append((GRID[i], a[i], (Y[i] >= a[i]).mean(), (Y.max(0) >= a[i]).mean())); m[abs(1 / GRID - 1 / GRID[i]) < 2 / 5700] = -1
                pb = FINE[b][s[b].argmax()]; mu = (rate(y, E) if w is None else mood(t, y, E, w)) * E; ph = (t / pb) % 1; q = [(y[(ph >= i / 5) & (ph < (i + 1) / 5)].sum(), (1 - np.exp(-mu))[(ph >= i / 5) & (ph < (i + 1) / 5)].sum()) for i in range(5)]; looked += 2
                print('  %s\n     THE ORBIT, 33.53 to 34.17 days: best %.2f days, %.1f; slid firings as strong there %.3f | days fired against days expected, by fifths of that period: %s' % (tag, pb, s[b].max(), (X >= s[b].max()).mean(), ', '.join('%d of %.0f' % z for z in q))); print('     ANY PERIOD, 2 to 3,000 days, the five strongest: ' + ' | '.join('%.*f days, %.1f (as strong there %.3f, anywhere %.3f)' % (2 if v[0] < 100 else 0, *v) for v in top))
    print('\nthings looked at: %d (2 kinds of tick, 2 rulers, the orbit and all periods)' % looked)
