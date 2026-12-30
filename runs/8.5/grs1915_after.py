# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

None
import json, os, sys, warnings; warnings.filterwarnings('ignore')
os.environ.setdefault('OMP_NUM_THREADS', '1')
from concurrent.futures import ProcessPoolExecutor
import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); mode = sys.argv[1] if __name__ == '__main__' else ''
def lib(f): a = sys.argv; sys.argv = ['x', 'none', '']; N = {'__file__': H + '/' + f, '__name__': 'x'}; exec(open(H + '/' + f).read(), N); sys.argv = a; return N
FL = lib('grs1915_flat.py'); W = FL['W']; readers = FL['readers']; votes, rk = W['votes'], W['rk']; FS = 128
smooth = lambda x, w=31: np.convolve(np.pad(x, w // 2, mode='edge'), np.ones(w) / w, 'valid')
def releases():
    None
    Z = np.load(FL['TR']); out = []
    for q in FL['runs']():
        S = [s for s in q['stretch'] if s['deep']]
        for s in S:
            if s['fired']: n = min((z for z in S if z['t0'] > s['t1'] - 2 and z is not s), key=lambda z: z['t0'], default=None); out.append(dict(q=q, s=s, n=n, day=q['day'], obs=q['obs'], fold=q['fold'], t1=s['t1'], left=q['b'] - s['t1'], sc=Z['%d_sc' % q['id']], a=q['a'], b=q['b']))
    return out
LINE, HOLD = 1.30, 15
def silence(sc, t1, line=LINE):
    None
    m = smooth(sc[t1:]) if len(sc) - t1 > 60 else np.array([]); up = m > line; k = next((i for i in range(len(up) - HOLD - 15) if up[i:i + HOLD].all()), None); return (float(k), True) if k is not None else (float(max(len(sc) - t1, 1)), False)
def noise(a):
    None
    f, o, x0, x1, seed = a; G = readers()[f]['G']; F, s, x, ok, on = G['light'](o); g = np.random.default_rng(seed); m = np.convolve(np.pad(np.nan_to_num(F * on, nan=1e3)[x0:x1], 8, mode='edge'), np.ones(17) / 17, 'valid'); y = g.poisson(np.repeat(m, FS) / FS).astype(np.float32); S, fr = G['spectra'](y, np.ones(len(y), bool)); return G['ridge'](S, fr, 0, x1 - x0)[1]
def spliced(a):
    None
    pieces, T, seed = a; xs = []
    for f, o, i, j in pieces: G = readers()[f]['G']; xs.append(G['light'](o)[2][i * FS:j * FS].astype(np.float32))
    x = np.concatenate(xs); S, fr = G['spectra'](x, np.ones(len(x), bool)); sc = G['ridge'](S, fr, 0, len(x) // FS)[1]; return T, *silence(sc, 80)
if mode == 'line':
    A = [r for r in releases() if r['s']['length'] >= 200]; up = np.concatenate([smooth(r['sc'])[max(r['t1'] - r['a'] - 110, 15):r['t1'] - r['a'] - 18] for r in A]); g = np.random.default_rng(1); J = [(r['fold'], r['obs'], r['t1'] + 5, min(r['t1'] + 305, r['b']), i) for i, r in enumerate(A) if r['left'] > 60]
    with ProcessPoolExecutor(4) as p: no = np.concatenate([smooth(z)[15:-15] for z in p.map(noise, J, chunksize=4) if len(z) > 40])
    c = np.linspace(.6, 3, 241); e = np.array([[(up < x).mean(), (no > x).mean()] for x in c]); i = np.abs(e[:, 0] - e[:, 1]).argmin(); print('31 s mean of the tracked peak (log of the peak over its surroundings): the last minute before a release, %d dips, middle %.2f, 5 in 100 under %.2f | no beat at all, counting noise on the hole\'s own light after %d releases, middle %.2f, 5 in 100 over %.2f' % (len(A), np.median(up), np.quantile(up, .05), len(J), np.median(no), np.quantile(no, .95))); print('the line where both are wrong equally often: %.2f (wrong %.1f in 100) | the line used, %.2f: a standing beat falls under it %.1f in 100, noise climbs over it %.1f in 100' % (c[i], 100 * e[i].mean(), LINE, 100 * (up < LINE).mean(), 100 * (no > LINE).mean()))
if mode == 'plant':
    A = releases(); by = {(r['fold'], r['obs'], r['a']): r for r in W['dips']()}; dead = []; alive = []; g = np.random.default_rng(2)
    for r in A:
        for z in r['q']['stretch']:
            d = by[(r['fold'], r['obs'], z['t0'])]
            if d['sure'] < .5 and z['length'] >= 60: dead.append((r['fold'], r['obs'], z['t0'] + 5, z['t0'] + z['length'] - 8))
            if d['sure'] >= .85 and z['length'] >= 80: alive.append((r['fold'], r['obs'], z['t0'] + 5, z['t0'] + 75))
    ends = [(r['fold'], r['obs'], r['t1'] - 80, r['t1']) for r in A if r['s']['length'] >= 200]; J = []
    for T in (30, 60, 120, 240, 400):
        for k in range(24):
            m = []; left = T
            while left > 0: d = dead[g.integers(len(dead))]; n = min(left, d[3] - d[2]); m.append((d[0], d[1], d[2], d[2] + n)); left -= n
            J.append(([ends[g.integers(len(ends))]] + m + [alive[g.integers(len(alive))]], T, k))
    with ProcessPoolExecutor(4) as p: R = list(p.map(spliced, J, chunksize=2))
    print('KNOWN SILENCES spliced from %d dip ends, %d beatless stretches and %d standing ones, 24 of each' % (len(ends), len(set(dead)), len(set(alive))))
    for T in (30, 60, 120, 240, 400): v = np.array([x[1] for x in R if x[0] == T]); print('   silent %3d s: the reader gives %3.0f s (middle), half between %.0f and %.0f; within 15 s on %d of 24, cut short by more than that on %d, too long on %d' % (T, np.median(v), *np.quantile(v, [.25, .75]), (abs(v - T) <= 15).sum(), (v < T - 15).sum(), (v > T + 15).sum()))
if mode == 'read':
    A = releases(); g = np.random.default_rng(3); Tb = {}; looked = 0
    for l in open(H + '/grs1915_fired.tsv'):
        q = l.rstrip('\n').split('\t')
        if l.startswith('pointing\t'): head = q
        elif l[0].isdigit() and q[5] == '1': r = dict(zip(head, q)); Tb[(r['pointing'], round(float(r['length_s'])), r['lowest_pitch'])] = r
    P = []
    for r in A:
        s, seen = silence(r['sc'], r['t1'] - r['a']); t = Tb.get((r['obs'], round(r['s']['length']), '%.2f' % r['s']['pitch'])); e = r['n']['t0'] if r['n'] else r['b']; sw = [z[1] for z in r['q']['swing']]; k = r['t1'] + s
        P.append(dict(day=r['day'], obs=r['obs'], silent=max(s, 1.), seen=seen and k <= e + 20, pitch=r['s']['pitch'], length=float(r['s']['length']), left=r['left'], wait=float(e - r['t1']), waited=r['n'] is not None, rest=float(max(e - k, 1)), swings=float(sum(k < z <= e for z in sw)), next=r['n']['pitch'] if r['n'] else np.nan, radio=float(t['smax15_mJy']) if t and t['smax15_mJy'] else np.nan, infrared=float(t['flareK_mJy']) if t and t['flareK_mJy'] else np.nan, matched=t is not None))
    print('%d deep releases on %d days; each found in grs1915_fired.tsv: %d' % (len(P), len({p['day'] for p in P}), sum(p['matched'] for p in P)))
    q = [p for p in P if p['seen']]; print('silences seen whole %d, still silent when the data stop %d; under 30 s, so no silence at all: %d of %d' % (len(q), len(P) - len(q), sum(p['silent'] < 30 for p in q), len(q)))
    for d in sorted({p['day'] for p in P}): print('   %d: %s' % (d, ' | '.join('%.1f, %d s -> silent %s%.0f s%s' % (p['pitch'], p['length'], '' if p['seen'] else 'at least ', p['silent'], ', next dip after %.0f s' % p['wait'] if p['waited'] else '') for p in P if p['day'] == d)))
    def table(tag, S):
        global looked
        S = [p for p in S if p['seen']]; d = np.array([p['day'] for p in S]); m = votes([p['silent'] for p in S], d); print('\n%s: %d silences seen whole on %d days, middle day %.0f s, x%.2f over days, x%.2f inside a day' % (tag, len(S), len(set(d)), np.median(m), np.exp(np.std(np.log(m), ddof=1)), np.exp(FL['inside']([p['silent'] for p in S], d))))
        for n, f in (('lowest pitch of the dip before', lambda p: p['pitch']), ('length of the dip before', lambda p: p['length']), ('throw at 15 GHz, S_max', lambda p: p['radio']), ('throw in the infrared', lambda p: p['infrared']), ('wait to the next deep dip', lambda p: p['wait'] if p['waited'] else np.nan), ('the wait after the silence', lambda p: p['rest'] if p['waited'] else np.nan), ('lowest pitch of the next dip', lambda p: p['next'])):
            x = np.array([f(p) for p in S], float); k = np.isfinite(x)
            if len(set(d[k])) < 5: print('   against %-32s %d days: too few' % (n, len(set(d[k])))); continue
            X, Y = votes(x[k], d[k]), votes(np.array([p['silent'] for p in S])[k], d[k]); c = rk(X, Y); z = np.array([rk(X, g.permutation(Y)) for _ in range(4000)]); J = [rk(np.delete(X, i), np.delete(Y, i)) for i in range(len(X))]; looked += 1; print('   against %-32s %+.2f on %2d days, shuffled days as strong %.3f, any day left out %+.2f to %+.2f' % (n, c, len(X), (abs(z) >= abs(c) - 1e-9).mean(), min(J), max(J)))
    table('ALL DEEP RELEASES', P); table('DIPS OF 200 s OR MORE', [p for p in P if p['length'] >= 200]); table('200 s OR MORE, NO THETA (sank under 4)', [p for p in P if p['length'] >= 200 and p['pitch'] < 4])
    print('\nTHE SILENCE AGAINST THE LENGTH OF THE DIP BEFORE, dips of 200 s or more, tried every way (rank over days, shuffled days as strong)'); eps = readers()['']['G']['epoch']
    def one(tag, S, f, y=lambda p: p['length']):
        global looked
        d = np.array([p['day'] for p in S]); X, Y = votes([f(p) for p in S], d), votes([y(p) for p in S], d); c = rk(X, Y); z = np.array([rk(g.permutation(X), Y) for _ in range(4000)]); looked += 1; print('   %-64s %+.2f on %d days (%.4f)' % (tag, c, len(X), (abs(z) >= abs(c) - 1e-9).mean()))
    L = [dict(p, r=r) for p, r in zip(P, A) if p['length'] >= 200]
    for tag, S in (('all', L), ('no theta', [p for p in L if p['pitch'] < 4])):
        for line in (1.2, 1.3, 1.4): one('%s, line %.1f' % (tag, line), [dict(p, z=z[0]) for p in S for z in [silence(p['r']['sc'], p['r']['t1'] - p['r']['a'], line)] if z[1]], lambda p: max(p['z'], 1))
        one(tag + ', still-silent ones kept at the seconds seen', S, lambda p: p['silent']); one(tag + ', only where there is a silence (30 s or more)', [p for p in S if p['seen'] and p['silent'] >= 30], lambda p: p['silent']); one(tag + ', against the lowest pitch instead, same dips', [p for p in S if p['seen'] and p['silent'] >= 30], lambda p: p['silent'], lambda p: p['pitch'])
        S = [p for p in S if p['seen']]; d = np.array([p['day'] for p in S]); U = sorted(set(d)); e = np.array([eps(next(p['obs'] for p in S if p['day'] == u)) for u in U]); X, Y = np.log(votes([p['silent'] for p in S], d)), np.log(votes([p['length'] for p in S], d)); fl = lambda v: v - np.array([v[e == k].mean() for k in e]); X, Y = fl(X), fl(Y); c = rk(X, Y); idx = [np.flatnonzero(e == k) for k in set(e)]; z = []
        for _ in range(4000): o = X.copy(); [o.__setitem__(i, X[g.permutation(i)]) for i in idx]; z.append(rk(o, Y))
        looked += 1; print('   %-64s %+.2f on %d days (%.4f)' % (tag + ', each detector setting evened out (%d settings)' % len(idx), c, len(X), np.mean(abs(np.array(z)) >= abs(c) - 1e-9)))
        def pairs(z, S=S):
            None
            v = {}
            for i, a in enumerate(S):
                for k, b in enumerate(S[i + 1:], i + 1):
                    if a['day'] == b['day'] and abs(np.log(a['length'] / b['length'])) > .1 and z[i] != z[k] and max(z[i], z[k]) >= 30: v.setdefault(a['day'], []).append((a['length'] > b['length']) == (z[i] > z[k]))
            return v
        z0 = np.array([p['silent'] for p in S]); v = pairs(z0); m = np.mean([np.mean(x) for x in v.values()]); nul = []
        for _ in range(2000): o = z0.copy(); [o.__setitem__(np.flatnonzero(d == u), z0[g.permutation(np.flatnonzero(d == u))]) for u in U]; w = pairs(o); nul.append(np.mean([np.mean(x) for x in w.values()]) if w else .5)
        looked += 1; print('   %-64s the longer dip has the LONGER silence in %d of %d pairs; one vote a day %.2f over %d days; silences shuffled inside the day as far from half %.4f' % (tag + ', inside one day (lengths 10% apart or more)', sum(map(sum, v.values())), sum(map(len, v.values())), m, len(v), np.mean(abs(np.array(nul) - .5) >= abs(m - .5) - 1e-9)))
    print('\nWHAT THE WAIT TO THE NEXT DIP IS MADE OF, dips of 200 s or more, waits seen: which part follows the depth of the dip before?')
    for tag, S in (('all', [p for p in P if p['length'] >= 200]), ('no theta', [p for p in P if p['length'] >= 200 and p['pitch'] < 4])):
        S = [p for p in S if p['waited'] and p['seen'] and p['wait'] >= 60]; d = np.array([p['day'] for p in S]); Y = votes([1 / p['pitch'] for p in S], d); out = []
        for n, k in (('the whole wait, seconds', 'wait'), ('the silence, seconds', 'silent'), ('the rest, seconds', 'rest'), ('the rest, own swings', 'swings')): X = votes([max(p[k], 1) for p in S], d); c = rk(X, Y); z = np.array([rk(g.permutation(X), Y) for _ in range(4000)]); looked += 1; out.append('%s %+.2f (%.3f), middle %.0f' % (n, c, (abs(z) >= abs(c) - 1e-9).mean(), np.median(X)))
        print('   %s, %d waits on %d days: ' % (tag, len(S), len(set(d))) + ' | '.join(out))
    print('\nthings looked at: %d' % looked)
if mode == 'bottom':
    A, _, day = W['climbers'](); D = np.array(day); L = np.array([r['len'] for r in A], float); at = np.array([r['low_at'] for r in A], float); g = np.random.default_rng(5); th = np.array([r['low_pitch'] >= 4 for r in A]); print('SINKING SECONDS AGAINST CLIMBING SECONDS, long deep dips seen whole, one vote a day; the control puts the bottom at a random moment (30 s or more after the start, 100 s or more before the end)')
    for tag, k in (('all', np.ones(len(A), bool)), ('no theta', ~th)):
        c = rk(votes(at[k], D[k]), votes((L - at)[k], D[k])); z = []; sh = votes((at / L)[k], D[k])
        for _ in range(4000): u = 30 + g.random(k.sum()) * (L[k] - 130); z.append(rk(votes(u, D[k]), votes(L[k] - u, D[k])))
        print('   %-9s %d dips, %d days: %+.2f; with the bottom at random %+.2f (90 of 100 %+.2f to %+.2f), as strong %.3f | the bottom sits at %.2f of the dip on the middle day, half the days between %.2f and %.2f' % (tag, k.sum(), len(set(D[k])), c, np.median(z), *np.quantile(z, [.05, .95]), np.mean(np.array(z) >= c - 1e-9), np.median(sh), *np.quantile(sh, [.25, .75])))
