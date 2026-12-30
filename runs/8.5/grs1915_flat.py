# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

None
import json, os, sys, warnings; warnings.filterwarnings('ignore')
os.environ.setdefault('OMP_NUM_THREADS', '1')
from concurrent.futures import ProcessPoolExecutor
import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); D = H + '/raw/grs1915/'; TR = D + 'xte/flat_tracks.npz'; mode = sys.argv[1] if __name__ == '__main__' else ''
def lib(f): a = sys.argv; sys.argv = ['x', 'none', '']; N = {'__file__': H + '/' + f, '__name__': 'x'}; exec(open(H + '/' + f).read(), N); sys.argv = a; return N
P = lib('grs1915_fired.py'); W = P['watch'](); readers = W['readers']; spans = P['spans']
def swings(F, k):
    None
    from scipy.signal import find_peaks
    i = np.arange(len(F)); g = np.isfinite(F); y = np.interp(i, i[g], np.log(F[g])); y = np.convolve(np.pad(y, 2, mode='edge'), np.ones(5) / 5, 'valid'); lo, _ = find_peaks(-y, prominence=np.log(k)); hi, _ = find_peaks(y, prominence=np.log(k)); out = []
    for a in lo:
        n = hi[hi > a]; b = n[0] if len(n) else len(y) - 1; m = (y[a] + y[b]) / 2; c = np.flatnonzero(y[a:b + 1] >= m); out.append((int(a), int(a + c[0])))
    return out
def runs():
    None
    ev = {}; R = []
    for r in W['dips'](): ev.setdefault((r['fold'], r['obs']), []).append(r)
    for f, G in readers().items():
        for o in G['OBS']:
            F = G['G']['light'](o)[0]; Q = [dict(fold=f, obs=o, a=a, b=b, tt=G['day'](o, a), day=int(G['day'](o, 0) + 1e-6), stretch=[]) for a, b in spans(np.isfinite(F))]
            for r in ev.get((f, o), []):
                end = r['cut'] not in ('end', 'both') and not r['open']; beat = r['sure'] >= .6; deep = beat and r['low_pitch'] < 5.5; long = r['len'] >= 100; t1 = r['spike_s'] if end else r['b']; q = min(Q, key=lambda q: max(q['a'] - t1, t1 - q['b'], 0)); off = max(q['a'] - t1, t1 - q['b'], 0); assert off <= 10, (o, r['a'], t1, off)
                q['stretch'].append(dict(t0=r['a'], t1=int(np.clip(t1, q['a'], q['b'])), end=end, fired=end and beat and long, deep=deep, beat=beat, pitch=r['low_pitch'], length=r['len'], start=r['cut'] not in ('start', 'both'), kind='end not seen' if not end else 'beat not standing' if not beat else ('fired, deep dip' if deep else 'fired, quiet stretch') if long else 'under 100 s, deep' if deep else 'under 100 s, quiet'))
            for q in Q: q['stretch'].sort(key=lambda s: s['t1']); L = F[q['a']:q['b']]; k = len(L) > 20; q['swing'] = [(q['a'] + x, q['a'] + y) for x, y in swings(L, 1.5)] if k else []; q['big swing'] = [(q['a'] + x, q['a'] + y) for x, y in swings(L, 2.)] if k else []
            R += Q
    R.sort(key=lambda q: q['tt']); flat = 0
    for i, q in enumerate(R): q['id'] = i; q['flat'] = flat; flat += q['b'] - q['a']
    n = sum(l.split('\t')[5] == '1' for l in open(H + '/grs1915_fired.tsv') if l[0].isdigit()); m = sum(s['fired'] for q in R for s in q['stretch']); assert m == n, 'fired here %d, fired in grs1915_fired.tsv %d' % (m, n); assert sum(len(q['stretch']) for q in R) == len(W['dips']()); return R
def count(q, x, y): return dict(stretch=sum(x < s['t1'] <= y for s in q['stretch'] if s['end']), swing=sum(x < c[1] <= y for c in q['swing']), big=sum(x < c[1] <= y for c in q['big swing']))
def spacings(R, pick):
    None
    return [dict(day=q['day'], run=q['id'], x=x, y=y, s=float(max(y - x, 1)), **{k: max(v, 1) for k, v in count(q, x, y).items()}) for q in R for t in [[s['t1'] for s in q['stretch'] if pick(s)]] for x, y in zip(t, t[1:])]
CL = ('s', 'stretch', 'swing', 'big'); WORD = dict(s='our seconds', stretch='own stretches', swing='own swings', big='own big swings')
def inside(x, day):
    None
    x, day = np.log(np.asarray(x, float)), np.asarray(day); n = d = 0
    for u in set(day): k = day == u; n += ((x[k] - x[k].mean()) ** 2).sum(); d += k.sum() - 1
    return np.sqrt(n / d) if d > 0 else np.nan
def across(x, day): x, day = np.log(np.asarray(x, float)), np.asarray(day); m = [x[day == u].mean() for u in set(day)]; return np.std(m, ddof=1) if len(m) > 2 else np.nan
def blocks(R, pick):
    None
    B = []
    for q in R:
        C = [s for s in q['stretch'] if s['end']]
        if len(C) > 1: B.append((q['day'], [(float(max(y['t1'] - x['t1'], 1)), 1, *[max(v, 0) for k, v in count(q, x['t1'], y['t1']).items() if k != 'stretch'], bool(pick(y)), y) for x, y in zip(C, C[1:])], bool(pick(C[0])), C[0]))
    return B
def ordered(B, g=None):
    None
    O, N = [], []
    for day, b, f0, s0 in B:
        b = b if g is None else [b[i] for i in g.permutation(len(b))]; on, acc, last = f0, np.zeros(4), s0
        for x in b:
            if last is not None and pick_deep(last): N.append(x[5])
            acc = acc + x[:4]
            if x[4]:
                if on: O.append(dict(day=day, s=acc[0], stretch=acc[1], swing=max(acc[2], 1), big=max(acc[3], 1)))
                on, acc = True, np.zeros(4)
            last = x[5]
    return O, N
pick_deep = lambda s: s['fired'] and s['deep']
FIRED = {'deep dips': lambda s: s['fired'] and s['deep'], 'quiet stretches': lambda s: s['fired'] and not s['deep']}

def waits(R, kind):
    None
    V = []
    for q in R:
        S = [s for s in q['stretch'] if s['deep']] if kind == 'deep dips' else [s for s in q['stretch'] if FIRED[kind](s)]
        for s in S:
            if not s['fired']: continue
            n = min((z for z in S if (z['t0'] if kind == 'deep dips' else z['t1']) > s['t1'] - 2 and z is not s), key=lambda z: z['t1'], default=None); e = q['b'] if n is None else n['t0'] if kind == 'deep dips' else n['t1']; e = max(e, s['t1'] + 1); c = count(q, s['t1'], e)
            V.append(dict(day=q['day'], run=q['id'], x=s['t1'], y=e, s=float(e - s['t1']), swing=c['swing'], big=c['big'], stretch=c['stretch'], seen=n is not None, left=float(q['b'] - s['t1']), one=s, two=n, gaps=np.diff([s['t1']] + [z[1] for z in q['swing'] if s['t1'] < z[1] <= e])))
    return V
def fair(V): return [v for v in V if v['seen'] and v['s'] >= 60 and v['swing'] >= 1]
def measure(S, N, day):
    None
    S, N, day = np.asarray(S, float), np.maximum(np.asarray(N, float), 1), np.asarray(day); U = sorted(set(day)); m = lambda x: np.array([np.log(x[day == u]).mean() for u in U]); a, b = m(S), m(S / N); b0 = b - b.mean(); return np.array([across(S, day), across(N, day), inside(S, day), inside(N, day), float(b0 @ a / (b0 @ b0)) if len(U) > 3 else np.nan])
RULES = ('the same count of its swings', 'the same seconds', 'at random')
def rule(V, kind, g, own=0., miss=.1):
    None
    F = fair(V); P0, N0 = np.median([v['s'] for v in F]), np.median([v['swing'] for v in F]); pool = {}; f = {}; out = []
    for v in V: pool.setdefault(v['day'], []).append(v['gaps'])
    pool = {d: np.concatenate(x) for d, x in pool.items()}; every = np.concatenate(list(pool.values()))
    for v in V:
        x = pool[v['day']]; x = x if len(x) >= 5 else every; w = f.setdefault(v['day'], np.exp(g.normal(0, own))); x = np.roll(x, -int(g.integers(len(x)))); x = np.tile(x, int(np.ceil(12 * max(N0 * w, 5) / len(x))) + 1); t = np.cumsum(x)
        if kind == RULES[1]: S = P0 * w * np.exp(g.normal(0, .05)); N = int((t <= S).sum())
        elif kind == RULES[0]: real = np.flatnonzero(g.random(len(x)) > miss); n = max(int(round(N0 * (1 - miss) * w)), 1); N = int(real[min(n, len(real)) - 1]) + 1; S = t[N - 1]
        else: N = min(int(g.geometric(min(1 / (N0 * w * 1.44), 1.))), len(t)); S = t[N - 1]
        if 60 <= S <= v['left'] and N >= 1: out.append((S, N, v['day']))
    return out
def ruled(a):
    V, kind, own, seed, n = a; g = np.random.default_rng(seed); out = []
    for _ in range(n):
        o = rule(V, kind, g, own)
        if len({x[2] for x in o}) > 4: out.append(np.r_[measure(*zip(*o)), len(o)])
    return np.array(out)
def called(m, wild):
    None
    return 'at random' if min(m[0], m[1]) > wild else RULES[0] if m[1] < m[0] else RULES[1]
if mode == 'lay':
    R = runs(); json.dump([{k: q[k] for k in ('day', 'id', 'a', 'b', 'obs', 'fold', 'flat')} for q in R], open(D + 'xte/flat_runs.json', 'w')); c = P['center']; K = {}; rows = []; t0 = [readers()[q['fold']]['day'](q['obs'], s) for q in R for s in (q['a'], q['b'])]; B = c(t0).reshape(-1, 2)
    for i, q in enumerate(R):
        if i: rows.append((q['id'], q['day'], '', 'gap', '', '', '%.6f' % B[i - 1][1], '%.6f' % B[i][0], '%.0f' % ((B[i][0] - B[i - 1][1]) * 86400), '', ''))
        bj = lambda s: '%.6f' % (B[i][0] + (s - q['a']) / 86400); fl = lambda s: str(int(max((z['flat'] + min(s, z['b']) - z['a'] for z in R if z['obs'] == q['obs'] and z['fold'] == q['fold'] and z['a'] <= s), default=q['flat'])))
        for s in q['stretch']: K[s['kind']] = K.get(s['kind'], 0) + 1; rows.append((q['id'], q['day'], q['obs'], s['kind'], fl(s['t0']), fl(s['t1']), bj(s['t0']), bj(s['t1']), str(int(s['t1'] - s['t0'])), '%.2f' % s['pitch'] if s['beat'] else '', int(s['start'])))
        for lo, up in q['swing']: rows.append((q['id'], q['day'], q['obs'], 'big swing' if any(lo == x[0] for x in q['big swing']) else 'swing', fl(lo), fl(up), bj(lo), bj(up), str(up - lo), '', ''))
    open(H + '/grs1915_flat.tsv', 'w').write('# GRS 1915+105, all seen time laid end to end, by grs1915_flat.py; flat = seconds of seen time since the first; start and end MJD (TDB, Solar System center). A stretch runs from its first quiet second to its closing moment; a swing from its low to half way back up; a gap is time not seen (its seconds are real time, it takes no flat time)\nrun\tday\tpointing\tkind\tflat_start\tflat_end\tstart\tend\tseconds\tlowest_pitch\tstart_seen\n' + '\n'.join('\t'.join(map(str, r)) for r in rows) + '\n')
    F = sum(s['fired'] for q in R for s in q['stretch']); print('%d runs, %d s of seen time on %d days, %d gaps; swings of x1.5 or more: %d, of x2 or more: %d' % (len(R), sum(q['b'] - q['a'] for q in R), len({q['day'] for q in R}), len(R) - 1, sum(len(q['swing']) for q in R), sum(len(q['big swing']) for q in R))); print('quiet stretches of 50 s or more: %d = ' % sum(K.values()) + ', '.join('%s %d' % (k, v) for k, v in sorted(K.items(), key=lambda z: -z[1]))); print('fired: %d, the same as grs1915_fired.tsv (asserted)' % F); print('two firings in one run: %s' % ', '.join('%s %d spacings on %d days' % (k, len(o), len({x['day'] for x in o})) for k, f in FIRED.items() for o in [spacings(R, f)]))
def track(q):
    G = readers()[q['fold']]['G']; F, s, x, ok, on = G['light'](q['obs']); a, b = max(q['a'] - 4, 0), min(q['b'] + 4, len(F)); FS = G['FS']; S, f = G['spectra'](x[a * FS:b * FS], ok[a * FS:b * FS]); return q['id'], q['a'], *(np.array(z, np.float32) for z in G['ridge'](S, f, q['a'] - a, q['b'] - a))
if mode == 'tracks':
    R = [q for q in json.load(open(D + 'xte/flat_runs.json')) if q['b'] - q['a'] >= 60]
    with ProcessPoolExecutor(4) as p: T = list(p.map(track, sorted(R, key=lambda q: q['a'] - q['b'])))
    np.savez_compressed(TR, **{'%d_%s' % (i, k): v for i, a, nu, sc in T for k, v in (('nu', nu), ('sc', sc))}); u = np.concatenate([sc for *_, sc in T]); print('%d runs tracked, %d s; the beat stands (3 times its surroundings) on %.0f%% of them' % (len(T), len(u), 100 * (u > np.log(3)).mean()))
if mode == 'plant':
    R = runs()
    with ProcessPoolExecutor(4) as p:
        for kind in FIRED:
            V = waits(R, kind); F = fair(V); print('\n%s, %s: %d real firings on %d days, %d waits seen on %d days; the rule is made up, the windows, days and swings are the hole\'s own; 200 sets of each' % (kind.upper(), 'firing to the start of the next deep dip' if kind == 'deep dips' else 'firing to firing', len(V), len({v['day'] for v in V}), len(F), len({v['day'] for v in F})))
            for own in (0., .4):
                X = {k: np.concatenate([x for x in p.map(ruled, [(V, k, own, 100 * j + i, 50) for i in range(4)]) if len(x)]) for j, k in enumerate(RULES)}; wild = np.quantile(np.minimum(X[RULES[2]][:, 0], X[RULES[2]][:, 1]), .05); print(' ' + ('one number for all days' if not own else 'every day its own number (x1.5)'))
                for k in RULES: x = X[k]; w = [called(m, wild) for m in x]; q = lambda i: 'x%.2f (x%.2f to x%.2f)' % tuple(np.exp(np.r_[np.median(x[:, i]), np.quantile(x[:, i], [.05, .95])])); print('   wait ends after %-29s %2.0f waits | over days: seconds %s, own swings %s | inside a day: seconds %s, own swings %s | slope on the length of a swing %+.2f (%+.2f to %+.2f) | called: %s' % (k, np.median(x[:, 5]), q(0), q(1), q(2), q(3), np.median(x[:, 4]), *np.quantile(x[:, 4], [.05, .95]), ', '.join('%s %.0f%%' % (u, 100 * w.count(u) / len(w)) for u in RULES)))
    g = np.random.default_rng(3); print('\nWHICH OF THE STRETCHES FIRE: made-up rules on the hole\'s own stretches (60 sets each); steady = the count of stretches between firings scatters less inside a day than 95 of 100 shuffles')
    for n in (2, 3):
        for kind in ('every %s' % ('second' if n == 2 else 'third'), 'at random'):
            hit = 0
            for _ in range(60):
                Q = []
                for q in R: S = [dict(s) for s in q['stretch'] if s['end']]; k = int(g.integers(0, n)); [s.update(fired=bool((i + k) % n == 0) if kind != 'at random' and g.random() > .1 else bool(g.random() < 1 / n)) for i, s in enumerate(S)]; Q.append(dict(day=q['day'], id=q['id'], a=q['a'], b=q['b'], stretch=S, swing=[], **{'big swing': []}))
                B = blocks(Q, lambda s: s['fired']); O = ordered(B)[0]; t = inside([o['stretch'] for o in O], [o['day'] for o in O]); hit += (1 + sum(inside([o['stretch'] for o in o2], [o['day'] for o in o2]) <= t + 1e-12 for o2 in [ordered(B, g)[0] for _ in range(99)])) / 100 <= .05
            print('   1 in %d fires, %-13s: called steady %.0f%%' % (n, kind, 100 * hit / 60))
    PS = np.exp(np.linspace(np.log(40), np.log(1000), 640)); print('\nWHOLE STEPS OF 100 s planted in the real spacings; found = beats 95 of 100 washed-out sets, best step within 3 of 100')
    for k, f in FIRED.items():
        O = spacings(R, f); t, d = np.array([o['s'] for o in O]), np.array([o['day'] for o in O]); cut = np.quantile(W['chances']((t, d, PS, 90, 400))[:, 1], .95); print('   %-16s %d spacings: ' % (k, len(t)) + ', '.join('scatter %d s found %.0f%%' % (e, 100 * np.mean([(lambda b: b[2] > cut and abs(b[3] / 100 - 1) < .03)(W['best'](np.maximum(np.round(W['blur'](t, d, g) / 100), 1) * 100 + g.normal(0, e, len(t)), d, PS)) for _ in range(100)])) for e in (5, 10, 20)))
def longer(V, key, size):
    None
    P = {}
    for i, a in enumerate(V):
        for j, b in enumerate(V):
            if a['day'] >= b['day'] or size[i] == size[j]: continue
            w = 1 if a[key] > b[key] and b['seen'] else -1 if b[key] > a[key] and a['seen'] else 0
            if w: P.setdefault((a['day'], b['day']), []).append((w > 0) == (size[i] > size[j]))
    return (np.mean([np.mean(v) for v in P.values()]), len(P)) if P else (np.nan, 0)
if mode == 'clocks':
    R = runs(); Z = np.load(TR); g = np.random.default_rng(1); G = readers(); PS = np.exp(np.linspace(np.log(40), np.log(1000), 640)); looked = 0; fx = lambda m: 'over days: seconds x%.2f, own swings x%.2f | inside a day: seconds x%.2f, own swings x%.2f | slope on the length of a swing ' % tuple(np.exp(m[:4])) + '%+.2f' % m[4]
    for kind, f in FIRED.items():
        O = spacings(R, f); dd = np.array([o['day'] for o in O]); bj = P['center']([G[R[o['run']]['fold']]['day'](R[o['run']]['obs'], z) for o in O for z in (o['x'], o['y'])]).reshape(-1, 2); off = np.abs((bj[:, 1] - bj[:, 0]) * 86400 - [o['s'] for o in O]).max()
        for o in O: q = R[o['run']]; w = slice(o['x'] - q['a'], o['y'] - q['a']); nu, sc = Z['%d_nu' % o['run']][w], Z['%d_sc' % o['run']][w]; k = sc > np.log(3); o['stands'] = float(k.mean()); o['beats'] = float(nu[k].mean() * o['s']) if k.any() else np.nan
        print('\n%s, FROM ONE FIRING TO THE NEXT: %d spacings on %d days (%d days with two or more) | seconds at the center of the Solar System differ from the satellite\'s by %.2f s at most' % (kind.upper(), len(O), len(set(dd)), sum((dd == d).sum() > 1 for d in set(dd)), off))
        for d in sorted(set(dd)): print('   %d: %s' % (d, ' | '.join('%4.0f s, %d stretch%s, %d swings (%d big), %5.0f beats (stands %.0f%%)' % (o['s'], o['stretch'], 'es' if o['stretch'] > 1 else '', o['swing'], o['big'], o['beats'], 100 * o['stands']) for o in O if o['day'] == d)))
        m = measure([o['s'] for o in O], [o['swing'] for o in O], dd); looked += 5; print('   ' + fx(m)); k = [o for o in O if o['stands'] >= .6]; kd = [o['day'] for o in k]; h = lambda F, c: 'x%.2f' % np.exp(F([o[c] for o in k], kd)); looked += 2
        print('   beats, where the beat stands on 60%% of the seconds or more: %d spacings on %d days | over days %s (the same in seconds %s) | inside a day %s (%s)' % (len(k), len(set(kd)), h(across, 'beats'), h(across, 's'), h(inside, 'beats'), h(inside, 's')) if len(set(kd)) > 2 else '   beats: too few spacings with the beat standing on 60%% of their seconds (%d)' % len(k))
        B = blocks(R, f); O2, _ = ordered(B); N = [ordered(B, g)[0] for _ in range(2000)]; K = np.array([o['stretch'] for o in O2]); one = np.array([np.mean([o['stretch'] == 1 for o in n]) for n in N if n]); looked += 4; assert sorted(o['s'] for o in O2) == sorted(o['s'] for o in O)
        print('   AGAINST THE FAIR SHUFFLE (whole blocks trade places inside a run): ' + ' | '.join('%s x%.2f, shuffled x%.2f, as steady %.3f' % (WORD[c], np.exp(t), np.exp(np.nanmedian(z)), np.nanmean(z <= t + 1e-12)) for c in CL for t, z in [(inside([o[c] for o in O2], [o['day'] for o in O2]), np.array([inside([o[c] for o in n], [o['day'] for o in n]) for n in N if n]))]))
        print('   stretches from one firing to the next: ' + ', '.join('%d: %d (shuffled %.1f)' % (v, (K == v).sum(), np.mean([sum(o['stretch'] == v for o in n) for n in N])) for v in range(1, 7)) + ' | straight on %.2f, shuffled %.2f; as many by shuffle %.3f, as few %.3f' % ((K == 1).mean(), one.mean(), (one >= (K == 1).mean() - 1e-9).mean(), (one <= (K == 1).mean() + 1e-9).mean()))
        if kind == 'deep dips':
            B = blocks(R, pick_deep); A = ordered(B)[1]; Nn = [ordered(B, g)[1] for _ in range(2000)]; say = {'another deep dip that fires': pick_deep, 'a stretch with no beat standing': lambda s: not s['beat'], 'a quiet stretch with the beat standing': lambda s: s['beat'] and not s['deep']}; looked += len(say); print('   WHAT COMES STRAIGHT AFTER A DEEP DIP, %d with a next stretch seen whole: ' % len(A) + ' | '.join('%s %d (shuffled %.1f, as many %.4f, as few %.4f)' % (k, sum(map(h, A)), np.mean(z), np.mean(z >= sum(map(h, A))), np.mean(z <= sum(map(h, A)))) for k, h in say.items() for z in [np.array([sum(map(h, n)) for n in Nn])]))
            U = [(z['t0'] - s['t1'], z['length'], z['beat'], s['pitch']) for q in R for s in q['stretch'] if pick_deep(s) for z in [min((z for z in q['stretch'] if z['t0'] > s['t1'] - 2 and z is not s), key=lambda z: z['t0'], default=None)] if z and z['end']]; no = np.array([u[:2] for u in U if not u[2]], float); print('   the beatless one starts %.0f s after the release (half within %.0f to %.0f) and lasts %.0f s (half within %.0f to %.0f); %d of them' % (np.median(no[:, 0]), *np.quantile(no[:, 0], [.25, .75]), np.median(no[:, 1]), *np.quantile(no[:, 1], [.25, .75]), len(no)))
        S = np.array([o['s'] for o in O]); r, pr, c, pc = W['best'](S, dd, PS); X = W['chances']((S, dd, PS, 7, 1000)); looked += 1; print('   WHOLE STEPS in seconds, any step from 40 to 1,000: best %.0f s (%+.2f), washed-out spacings as good %.3f; at 100 s %+.2f' % (pc, c, (X[:, 1] >= c).mean(), W['comb'](S, dd, np.array([100.]))[1][0]))
        V = waits(R, kind); F = fair(V); print('  THE WAIT, %s: %d firings, %d waits seen on %d days' % ('from a firing to the start of the next deep dip' if kind == 'deep dips' else 'firing to firing', len(V), len(F), len({v['day'] for v in F})))
        for tag, sel in ((('all', F), ('no theta (sank under 4)', [v for v in F if v['one']['pitch'] < 4]), ('theta (4 or more)', [v for v in F if v['one']['pitch'] >= 4])) if kind == 'deep dips' else (('all', F),)):
            keep = {id(v) for v in sel}; X = ruled(([v for v in V if id(v) in keep or not (v['seen'] and v['s'] >= 60 and v['swing'] >= 1) and (tag == 'all' or (v['one']['pitch'] < 4) == ('no' in tag))], RULES[2], 0., 77, 400)); wild = np.quantile(np.minimum(X[:, 0], X[:, 1]), .05) if len(X) else np.nan; d = np.array([v['day'] for v in sel]); m = measure([v['s'] for v in sel], [v['swing'] for v in sel], d); looked += 5; r = np.array([v['s'] / v['swing'] for v in sel]); vd = W['votes'](r, d)
            print('   %s: %d waits on %d days, middle day %.0f s, %.0f swings | %s | the reader: %s (random ends are steadier than x%.2f in 5 of 100)' % (tag, len(sel), len(set(d)), np.median(W['votes']([v['s'] for v in sel], d)), np.median(W['votes']([v['swing'] for v in sel], d)), fx(m), called(m, wild), np.exp(wild))); print('      HOW FAR THE CLOCKS PART: one swing is %.0f s on the middle day, from %.0f to %.0f, x%.2f over days, x%.2f inside a day' % (np.median(vd), vd.min(), vd.max(), np.exp(across(r, d)), np.exp(inside(r, d))))
            if kind == 'deep dips':
                L = {'depth of the throw before': [1 / v['one']['pitch'] for v in sel], 'length of the dip before': [v['one']['length'] for v in sel], 'depth of the next dip': [1 / v['two']['pitch'] for v in sel]}
                for a, y in L.items():
                    Y = W['votes'](np.array(y, float), d); out = []
                    for key, x in (('seconds', [v['s'] for v in sel]), ('own swings', [v['swing'] for v in sel]), ('big swings', [max(v['big'], 1) for v in sel]), ('length of a swing', r)): M = W['votes'](np.array(x, float), d); c = W['rk'](M, Y); n = np.array([W['rk'](M, g.permutation(Y)) for _ in range(4000)]); looked += 1; out.append('%s %+.2f (%.3f)' % (key, c, (abs(n) >= abs(c) - 1e-9).mean()))
                    print('      against the %-26s ' % a + ' | '.join(out))
        if kind == 'deep dips':
            for tag, A in (('all', V), ('no theta', [v for v in V if v['one']['pitch'] < 4])):
                A = [v for v in A if not (v['seen'] and v['s'] < 60)]; size = [1 / v['one']['pitch'] for v in A]; u = sorted({v['day'] for v in A}); by = {d: np.mean([z for z, v in zip(size, A) if v['day'] == d]) for d in u}; out = []
                for key in ('s', 'swing', 'big'): c, n = longer(A, key, size); nul = np.array([longer(A, key, [by[q[v['day']]] for v in A])[0] for q in [dict(zip(u, g.permutation(u))) for _ in range(400)]]); looked += 1; out.append('%s %.0f%% of %d day pairs (%.3f)' % (WORD[key], 100 * c, n, (abs(nul - .5) >= abs(c - .5)).mean()))
                print('   with the cut-off waits kept as "at least", %s, %d firings: after the deeper dip the wait is longer in ' % (tag, len(A)) + ' | '.join(out))
    print('\nthings looked at in this read: %d' % looked)
