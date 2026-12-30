# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

None
import collections, functools, os, sys, warnings; warnings.filterwarnings('ignore')
os.environ.setdefault('OMP_NUM_THREADS', '1')
from concurrent.futures import ProcessPoolExecutor
import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); mode = sys.argv[1] if __name__ == '__main__' and len(sys.argv) > 1 else ''; CORES = int(sys.argv[2]) if __name__ == '__main__' and len(sys.argv) > 2 else 4
def lib(f): a = sys.argv; sys.argv = ['x', 'none', '']; N = {'__file__': H + '/' + f, '__name__': 'x'}; exec(compile(open(H + '/' + f).read(), f, 'exec'), N); sys.argv = a; return N
@functools.lru_cache(None)
def RE(): return lib('grs1915_refill.py')
@functools.lru_cache(None)
def LI(): return RE()['BA']()['LU']()['LINE']()
@functools.lru_cache(None)
def EV(): return lib('grs1915_every.py')
BRIGHT = True
STANDS = .6; KIND = ('deep', 'quiet', 'silent')
def kind(w, s):
    if w['sure'] < STANDS: return 'silent'
    return 'deep' if s['pitch'] < 5.5 else 'quiet'
@functools.lru_cache(None)
def table(bright=True):
    None
    P, A, _ = LI()['whole'](); hb, lb, _ = RE()['quietbase'](); gain = RE()['BA']()['GAIN']; O = []
    for r, q in enumerate(EV()['every']()):
        W = [s for s in q['stretch'] if bright or not s['bright']]
        for i, s in enumerate(W):
            x, y = q['at'] + s['t0'] - q['a'], q['at'] + s['t1'] - q['a']; k = slice(min(x + 5, y - 1), max(y - 5, x + 1)); F, soft, hard = (np.nanmedian(A[c][k]) if y > x else np.nan for c in ('F', 'b0', 'b2')); e = int(np.searchsorted(gain, q['tt'])); w = s['row']; ok = min(F, soft, hard) > 0 if y > x else False
            O.append(dict(run=r, i=i, last=i == len(W) - 1, bright=s['bright'], s=s, day=q['day'], obs=q['obs'], new=q['fold'] == 'all/', ep=e, a=s['t0'], b=s['t1'], left=q['b'] - s['t1'], n=float(s['length']), end=s['end'], start=s['start'], share=float(w['sure']), low=float(s['pitch']), fired=s['fired'], light=float(F), hard=float(np.log(hard / soft) - hb[e]) if ok and e in hb else np.nan, dim=float(np.log(F) - lb[e]) if ok and e in lb else np.nan,
                          jump=float(w['jump']) if w.get('jump') else np.nan, kind=kind(w, s)))
    return O
V = lambda x, d: RE()['votes'](x, d)
def rank(x, y, d, g, n=4000):
    None
    x, y, d = (np.asarray(v, float) for v in (x, y, d)); o = np.isfinite(x) & np.isfinite(y); x, y, d = x[o], y[o], d[o]; U = np.array(sorted(set(d))); r = RE()['bymood'](V(x, d), V(y, d), U, g, n); return r[0], r[1], len(U)
def even(y, X): Z = np.column_stack([np.ones(len(y)), X]); return y - Z @ np.linalg.lstsq(Z, y, rcond=None)[0]
def redrawn(f, d, g, n=1000):
    None
    U = np.array(sorted(set(d))); se = RE()['seasons'](U); at = se[np.searchsorted(U, d)]; I = [np.flatnonzero(at == k) for k in range(se[-1] + 1)]; return np.nanquantile([f(np.concatenate([I[k] for k in g.integers(0, len(I), len(I))])) for _ in range(n)], [.025, .975])
if mode == 'list':
    T = table(); B = {}; [B.setdefault(t['run'], []).append(t) for t in T]; h = ('pointing', 'day', 'from_s', 'seconds', 'end_seen', 'start_seen', 'bright', 'beat_share', 'tracked_beat', 'light', 'hardness_over_quiet', 'closing_jump', 'before', 'seconds_after_it', 'its_seconds', 'its_lowest_beat'); S = [t for t in T if t['kind'] == 'silent']
    with open(H + '/grs1915_silent.tsv', 'w') as f:
        f.write('# GRS 1915+105: every quiet stretch whose beat does not stand, 1996 to 2012, by grs1915_silent.py list. "before" is the stretch before it in the same unbroken run\n' + '\t'.join(h) + '\n')
        for t in S: p = B[t['run']][t['i'] - 1] if t['i'] else None; f.write('\t'.join(map(str, (t['obs'], t['day'], t['a'], '%d' % t['n'], int(t['end']), int(t['start']), int(t['bright']), '%.2f' % t['share'], '%.2f' % t['low'], '%.0f' % t['light'], '%.2f' % np.exp(t['hard']) if np.isfinite(t['hard']) else '', '%.2f' % t['jump'] if np.isfinite(t['jump']) else '', p['kind'] if p else '', t['a'] - p['b'] if p else '', '%d' % p['n'] if p else '', '%.2f' % p['low'] if p else ''))) + '\n')
    print('written: grs1915_silent.tsv, %d silent stretches of %d, %d of them bright; both ends seen on %d' % (len(S), len(T), sum(t['bright'] for t in S), sum(t['end'] and t['start'] for t in S)))
if mode == 'kinds':
  for bright, head in ((True, 'EVERY STRETCH IN'), (False, 'WITHOUT THE BRIGHT ONES, as the marking rule had it')):
    print(('' if bright else '\n') + '======== ' + head); g = np.random.default_rng(1); T = [t for t in table(bright) if t['end'] and t['start']]; looked = 0; sh = np.array([t['share'] for t in T]); h, e = np.histogram(sh, np.arange(.35, 1.001, .05)); print('WHOLE STRETCHES %d. Share of seconds the beat stands: ' % len(T) + ', '.join('%.2f: %d' % (a, b) for a, b in zip(e, h)))
    print('\nBY BEAT SHARE, one vote a day: seconds | light over the setting\'s quiet | hardness over the setting\'s quiet | closing jump')
    for a, b in ((0, .45), (.45, .5), (.5, .55), (.55, .6), (.6, .65), (.65, .7), (.7, .8), (.8, .9), (.9, 1.01)):
        S = [t for t in T if a <= t['share'] < b]; d = [t['day'] for t in S]; looked += 4; print('   %.2f to %.2f: %4d on %3d days | %4.0f | x%.2f | x%.2f | x%.2f' % (a, b, len(S), len(set(d)), np.nanmedian(V([t['n'] for t in S], d)), *[np.exp(np.nanmedian(V([t[k] for t in S], d))) for k in ('dim', 'hard')], np.nanmedian(V([t['jump'] for t in S], d))))
    print('\nTWO KINDS? hardness of the silent ones over the quiet ones, by detector setting (one vote a day), and on days that hold both')
    for e in sorted({t['ep'] for t in T}):
        o = [];
        for k in KIND: S = [t for t in T if t['ep'] == e and t['kind'] == k and np.isfinite(t['hard'])]; o.append('%s x%.2f (%d on %d days)' % (k, np.exp(np.median(V([t['hard'] for t in S], [t['day'] for t in S]))), len(S), len({t['day'] for t in S})) if S else '%s none' % k)
        print('   setting %d: %s' % (e, ', '.join(o)))
    for k in ('hard', 'dim', 'n', 'jump'):
        D = {}; [D.setdefault(t['day'], {}).setdefault('silent' if t['kind'] == 'silent' else 'stands', []).append(np.log(max(t[k], 1e-3)) if k in ('n', 'jump') else t[k]) for t in T if np.isfinite(t[k])]; z = np.array([np.median(v['silent']) - np.median(v['stands']) for v in D.values() if len(v) == 2]); looked += 1; print('   same day, silent over standing, %-14s x%.2f, silent lower on %d of %d days' % ({'hard': 'hardness', 'dim': 'light', 'n': 'seconds', 'jump': 'closing jump'}[k], np.exp(np.median(z)), (z < 0).sum(), len(z)))
    r = rank([t['share'] for t in T], [t['hard'] for t in T], [t['day'] for t in T], g); looked += 1; print('   day by day, beat share against hardness: rank %+.2f (%.4f) on %d days' % r); print('\nthings looked at: %d' % looked)
if mode == 'order':
  for bright, head in ((True, 'EVERY STRETCH IN'), (False, 'WITHOUT THE BRIGHT ONES, as the marking rule had it')):
    print(('' if bright else '\n') + '======== ' + head); g = np.random.default_rng(2); T = table(bright); B = {}; [B.setdefault(t['run'], []).append(t) for t in T]; R = [[KIND.index(t['kind']) for t in v] for v in B.values() if len(v) > 1]; F = np.array([(v[i]['fired'] and v[i]['kind'] == 'deep', v[i + 1]['kind'] == 'silent', v[i + 1]['a'] - v[i]['b']) for v in B.values() for i in range(len(v) - 1)], float)
    def pairs(R): M = np.zeros((3, 3)); [np.add.at(M, (r[:-1], r[1:]), 1) for r in map(np.array, R)]; return M
    M = pairs(R); N = np.array([pairs([g.permutation(r) for r in R]) for _ in range(1000)]); print('WHAT FOLLOWS WHAT in one unbroken run: %d neighbors in %d runs. Seen, and (what the same run\'s stretches give in a random order, 95 of 100 between)' % (M.sum(), len(R)))
    for i in range(3): print('   after %-7s ' % KIND[i] + ' | '.join('%s %4d (%4.0f to %4.0f)' % (KIND[j], M[i, j], *np.quantile(N[:, i, j], [.025, .975])) for j in range(3)))
    for nm, k in (('after a deep dip that fired', F[:, 0] == 1), ('after anything else', F[:, 0] == 0)): print('   %-28s next is silent %d of %d; begins %.0f s after the jump (half between %.0f and %.0f); when it is not silent, %.0f s after' % (nm, F[k, 1].sum(), k.sum(), *np.quantile(F[k & (F[:, 1] == 1), 2], [.5, .25, .75]), np.median(F[k & (F[:, 1] == 0), 2])))
    print('   the quiet rule looks at 10 s at a time, so a stretch cannot begin sooner than about that after a jump: the 9 s is the ruler\'s'); print('\nthings looked at: 9')
NODE, WEIGHT = (lambda a: (a[0] * np.sqrt(2), np.log(a[1] / np.sqrt(np.pi))))(np.polynomial.hermite.hermgauss(15)); FEWEST = 51
def atleast(x, n, cut, d, tests=True):
    None
    from scipy.optimize import minimize
    from scipy.special import log_ndtr
    i = np.argsort(d, kind='stable'); x, y, cut, d = np.asarray(x, float)[i], np.log(np.asarray(n, float)[i]), np.asarray(cut, bool)[i], np.asarray(d)[i]; U, at, k = np.unique(d, return_index=True, return_inverse=True); xb = np.array([x[k == j].mean() for j in range(len(U))])[k]; m0 = xb.mean(); X = np.vstack([xb - m0, x - xb]); lo = np.log(FEWEST)
    def cost(p):
        mu = p[0] + p[1] * X[0] + p[2] * X[1] + np.exp(p[3]) * NODE[:, None]; s = np.exp(p[4]); z = (y - mu) / s; l = np.where(cut, log_ndtr(-z), -.5 * z * z - p[4] - .9189385) - log_ndtr((mu - lo) / s); L = np.add.reduceat(l, at, 1) + WEIGHT[:, None]; t = L.max(0); return -float((t + np.log(np.exp(L - t).sum(0))).sum())
    def best(free, p0):
        f = lambda q: cost(np.array([q[free.index(j)] if j in free else 0. for j in range(5)])); q = [p0[j] for j in free]; F = f(q)
        for _ in range(8):
            r = minimize(f, q, method='L-BFGS-B', bounds=[((1, 12), (-9, 9), (-9, 9), (-4, 1.5), (-4, 1.5))[j] for j in free]); gained = F - r.fun; q, F = (list(r.x), r.fun) if gained > 0 else (q, F)
            if gained < 1e-5: break
        return F, [q[free.index(j)] if j in free else 0. for j in range(5)]
    whole, base = [0, 1, 2, 3, 4], [np.median(y), 0., 0., np.log(.5), np.log(.4)]; f, p = min((best(whole, b) for b in (base, [base[0], -.6, -.6, np.log(.5), np.log(.3)])), key=lambda t: t[0])
    if not tests: return p[1], np.nan, p[2], np.nan, p[0], np.exp(p[3]), np.exp(p[4])
    from scipy.stats import chi2
    C = [min((best(k, b) for b in (p, base)), key=lambda t: t[0]) for k in ([0, 2, 3, 4], [0, 1, 3, 4])]
    for v, q in C:
        if v < f: f, p = min(((f, p), best(whole, q)), key=lambda t: t[0])
    assert all(v >= f - 1e-3 for v, _ in C), 'the free fit is worse than one with a slope held at zero: the search stalled'
    return p[1], float(chi2.sf(2 * max(C[0][0] - f, 0), 1)), p[2], float(chi2.sf(2 * max(C[1][0] - f, 0), 1)), p[0], np.exp(p[3]), np.exp(p[4])
@functools.lru_cache(None)
def pairs_(bright=True):
    None
    P, A, _ = LI()['whole'](); T = table(bright); B = {}; [B.setdefault(t['run'], []).append(t) for t in T]; O = []; AF = lib('grs1915_after.py'); Q = EV()['every'](); OUT = {}; hb = RE()['quietbase']()[0]
    for q in Q:
        F = A['F'][q['at']:q['at'] + q['b'] - q['a']].copy()
        for s in q['stretch']: F[max(s['t0'] - q['a'], 0):max(s['t1'] - q['a'], 0)] = np.nan
        OUT.setdefault(q['obs'], []).append(F[np.isfinite(F)])
    OUT = {k: np.median(np.concatenate(v)) if sum(map(len, v)) >= 60 else np.nan for k, v in OUT.items()}
    for r, v in B.items():
        q = Q[r]
        for i, t in enumerate(v):
            if not (t['kind'] == 'deep' and t['fired']): continue
            w = t['s']['row']; nu = A['nu'][slice(*t['s']['track'])] if t['bright'] else A['s_nu'][w['nu_at']:w['nu_at'] + w['sec']]; x = q['at'] + t['b'] - q['a']; z = v[i + 1] if i + 1 < len(v) else None; tock = z if z and z['kind'] == 'silent' and z['a'] - t['b'] <= 30 else None; nx = next((u for u in v[i + 1:] if u['kind'] == 'deep'), None)
            F = A['F'][q['at'] + t['a'] - q['a']:x]; hard = np.log(np.median(A['b2'][max(x - 25, 0):x - 10]) / np.median(A['b0'][max(x - 25, 0):x - 10])) if t['n'] > 40 else np.nan
            O.append(dict(t=t, z=z, tock=tock, day=t['day'], new=t['new'], low=t['low'], n=t['n'] if t['start'] else np.nan, start=float(np.median(nu[8:30])) if t['start'] and len(nu) > 40 else np.nan, rel=float(w['end_pitch']), bottom=float(np.nanmin(np.convolve(F, np.ones(15) / 15, 'valid'))) if len(F) > 20 else np.nan, relight=float(np.median(F[-25:-10])) if len(F) > 40 else np.nan, out=OUT.get(t['obs'], np.nan), jump=t['jump'], hard=float(hard - hb[t['ep']]) if t['ep'] in hb else np.nan,
                          back=AF['silence'](A['sc'][q['at']:q['at'] + q['b'] - q['a']], t['b'] - q['a']), left=t['left'], wait=nx['a'] - t['b'] if nx else np.nan, nx=nx))
    return O
CALL = (('the lowest beat', lambda o: np.log(o['low'])), ('the dip\'s seconds', lambda o: np.log(o['n'])), ('the start beat', lambda o: np.log(o['start'])), ('the release beat', lambda o: np.log(o['rel'])), ('the stretch, start over lowest', lambda o: np.log(o['start'] / o['low'])), ('the climb, release over lowest', lambda o: np.log(o['rel'] / o['low'])), ('light at the bottom', lambda o: np.log(o['bottom'])), ('light at the release', lambda o: np.log(o['relight'])), ('light outside', lambda o: np.log(o['out'])), ('the dip\'s closing jump', lambda o: np.log(o['jump'])), ('hardness at the release', lambda o: o['hard']))
LIT = ('light at the bottom', 'light at the release', 'light outside')
def column(S, f, name):
    x = np.array([f(o) for o in S], float)
    if name in LIT:
        e = np.array([o['t']['ep'] for o in S]); d = np.array([o['day'] for o in S])
        for k in set(e): m = e == k; x[m] -= np.nanmedian(V(x[m], d[m]))
    return x
if mode == 'after':
  for bright, head in ((True, 'EVERY STRETCH IN'), (False, 'WITHOUT THE BRIGHT ONES, as the marking rule had it')):
    print(('' if bright else '\n') + '======== ' + head); g = np.random.default_rng(3); O = pairs_(bright); looked = 0; S = [o for o in O if o['tock']]; seen = [o for o in O if o['left'] > 45]; print('AFTER A DEEP DIP THAT FIRED: %d dips, %d of them with 45 s or more of the hole still in view. The beat is silent right after %d of those (%.0f of 100), on %d of %d days' % (len(O), len(seen), len(S), 100 * len(S) / len(seen), len({o['day'] for o in S}), len({o['day'] for o in seen})))
    for a, b in ((0, 2.5), (2.5, 3), (3, 4), (4, 5), (5, 5.5)): v = [o for o in seen if a <= o['low'] < b]; print('   sank to %.1f to %.1f: silent after %d of %d' % (a, b, sum(bool(o['tock']) for o in v), len(v)))
    r = rank([bool(o['tock']) for o in seen], [o['low'] for o in seen], [o['day'] for o in seen], g); looked += 1; print('   the day\'s share against its lowest beat: rank %+.2f (%.4f) on %d days' % r)
    t = [o['tock'] for o in S]; d = [o['day'] for o in S]; whole = np.array([z['end'] for z in t]); print('\nTHE SILENCE: %.0f s on the middle day (half between %.0f and %.0f) | hardness x%.2f of quiet, the dip let go at x%.2f | light x%.2f | %d of %d ends seen, the rest are at least that long' % (np.median(V([z['n'] for z in t], d)), *np.quantile(V([z['n'] for z in t], d), [.25, .75]), *[np.exp(np.nanmedian(V(x, d))) for x in ([z['hard'] for z in t], [o['hard'] for o in S], [z['dim'] for z in t])], whole.sum(), len(S)))
    print('\nWHAT ITS LENGTH FOLLOWS, one vote a day (chance with the moods handed round whole); cut-off ones in at the length seen | whole ones only')
    y = np.log([z['n'] for z in t]); X = {nm: column(S, f, nm) for nm, f in CALL}; d = np.array(d); new = np.array([o['new'] for o in S])
    for nm in X: a, b, c, e = rank(X[nm], y, d, g), rank(X[nm][whole], y[whole], d[whole], g), rank(X[nm][~new], y[~new], d[~new], g), rank(X[nm][new], y[new], d[new], g); looked += 4; print('   %-32s %+.2f (%.4f) on %d days | %+.2f (%.4f) on %d | first pointings %+.2f (%.3f) on %d, new %+.2f (%.3f) on %d' % (nm, *a, *b, *c, *e))
    print('\nHELD EVEN: the lowest beat with each other caller out of both, and that caller with the lowest beat out of both (days, moods handed round)'); L0 = X['the lowest beat']
    for nm in list(X)[1:]:
        k = np.isfinite(X[nm]) & np.isfinite(L0); U = np.array(sorted(set(d[k]))); a, b, c = V(L0[k], d[k]), V(X[nm][k], d[k]), V(y[k], d[k]); p, q_ = RE()['bymood'](even(a, b[:, None]), even(c, b[:, None]), U, g), RE()['bymood'](even(b, a[:, None]), even(c, a[:, None]), U, g); looked += 2; print('   %-32s lowest beat %+.2f (%.4f) | it %+.2f (%.4f) on %d days' % (nm, p[0], p[1], q_[0], q_[1], len(U)))
    f = lambda i: np.polyfit(V(L0[i], d[i]), V(y[i], d[i]), 1)[0]; b = f(np.arange(len(d))); lo, hi = redrawn(f, d, g); looked += 1; print('\nTHE POWER: silence = lowest beat to the %+.2f [%+.2f, %+.2f] (moods redrawn, not proven); the dip itself, on the same dips: %+.2f' % (b, lo, hi, (lambda k: np.polyfit(V(L0[k], d[k]), V(X['the dip\'s seconds'][k], d[k]), 1)[0])(np.isfinite(X['the dip\'s seconds']))))
    print('DAY TO DAY AND INSIDE A DAY, side by side. Cut-off silences taken as "at least that long", which mode plant shows is the unbent way: day to day power (chance) | inside a day power (chance)')
    for nm in ('the lowest beat', 'the dip\'s seconds', 'the release beat', 'light at the bottom', 'the dip\'s closing jump'): k = np.isfinite(X[nm]); r = atleast(X[nm][k], np.exp(y[k]), ~whole[k], d[k]); looked += 2; print('   %-32s %+.2f (%.4f) | %+.2f (%.4f), %d dips on %d days' % (nm, *r[:4], k.sum(), len(set(d[k]))))
    print('THE FIRST WAY, a cut-off silence counted as its length. The end of the view bends it: deeper dips run longer and leave less view behind them, so a world with no law at all reads about +0.18 here (mode plant). Inside single days, every day its own level, the caller handed round inside the days')
    for nm in ('the lowest beat', 'the dip\'s seconds', 'the release beat', 'the dip\'s closing jump'): k = np.isfinite(X[nm]); r = RE()['shuffledin'](y[k], X[nm][k][:, None], 0, d[k], g); looked += 1; print('   %-32s power %+.2f (%.4f), %d dips on %d days' % (nm, r[0][0], r[1], r[3], r[2]))
    print('\nTHE COIN: a silence counted in the dip\'s own beats, middle day and spread from day to day (the steadier the coin, the smaller the spread)')
    for nm, v in (('seconds', 0 * L0), ('its slowest beats', L0), ('its release beats', X['the release beat']), ('its start beats', X['the start beat']), ('parts of the dip\'s seconds', -X['the dip\'s seconds'])): k = np.isfinite(v) & np.isfinite(X['the start beat']); z = V((y + v)[k], d[k]); looked += 1; print('   %-28s %7.2f | x%.2f from day to day, %d days' % (nm, np.exp(np.median(z)), np.exp(np.std(z, ddof=1)), len(z)))
    print('\nthings looked at: %d' % looked)
def scattered(seed):
    None
    g = np.random.default_rng(seed); B = {}; [B.setdefault(t['run'], []).append(t) for t in table()]; Q = EV()['every'](); hit = kept = 0
    for r, v in B.items():
        F = [t for t in v if t['kind'] == 'deep' and t['fired'] and t['left'] > 45]; S = sorted((t['b'] - t['a'] for t in v if t['kind'] == 'silent'), reverse=True)
        if not F or not S: continue
        gaps = []; at = Q[r]['a']
        for t in [t for t in v if t['kind'] != 'silent'] + [dict(a=Q[r]['b'], b=Q[r]['b'])]: gaps.append((at, t['a'])); at = max(at, t['b'])
        for _ in range(30):
            G = [x for x in gaps if x[1] > x[0]]; starts = []
            for n in S:
                w = np.array([max(b - a - n, 0) for a, b in G], float)
                if w.sum() <= 0: break
                i = int(g.choice(len(G), p=w / w.sum())); a, b = G.pop(i); x = a + g.uniform(0, b - a - n); starts.append(x); G += [(a, x), (x + n, b)]
            if len(starts) == len(S): break
        if len(starts) < len(S): starts = [t['a'] for t in v if t['kind'] == 'silent']; kept += 1
        starts = np.array(starts); hit += sum(bool(((starts - t['b'] >= -1) & (starts - t['b'] <= 30)).any()) for t in F)
    return hit, kept
DAYSD, DIPSD = .50, .32
LAWS = (('ignores the depth', 0., 'dip'), ('depth to the -0.5, dip by dip', -.5, 'dip'), ('depth to the -0.8, dip by dip', -.8, 'dip'), ('depth to the -0.8, the day\'s middle only', -.8, 'day'), ('depth to the -1, dip by dip', -1., 'dip'), ('light at the bottom to the -0.4, not the beat', -.4, 'light'))
@functools.lru_cache(None)
def ground(): O = [o for o in pairs_() if o['left'] > 45]; d = np.array([o['day'] for o in O]); x = np.log([o['low'] for o in O]); return O, d, x, dict(zip(sorted(set(d)), V(x, d))), column(O, dict(CALL)['light at the bottom'], 'light at the bottom'), np.array([o['left'] for o in O], float), np.array([bool(o['tock']) for o in O])
def reading(x, y, d, l, cut, g, n):
    None
    U = np.array(sorted(set(d))); a, b, c = V(x, d), V(y, d), V(l, d); r = RE()['bymood'](a, b, U, g, n); i = RE()['shuffledin'](y, x[:, None], 0, d, g, n); k = np.isfinite(c); e = RE()['bymood'](even(a[k], c[k][:, None]), even(b[k], c[k][:, None]), U[k], g, n); h = RE()['bymood'](even(c[k], a[k][:, None]), even(b[k], a[k][:, None]), U[k], g, n); return r[0], r[1], np.polyfit(a, b, 1)[0], i[0][0], i[1], e[0], e[1], h[0], h[1], *atleast(x, np.exp(y), cut, d)[:4]
def world(a):
    None
    law, seed = a; nm, b, how = LAWS[law]; g = np.random.default_rng(7000 * law + seed); O, d, x, mid, l, left, tock = ground(); u = {k: g.normal(0, DAYSD) for k in mid}; z = {'dip': x, 'day': np.array([mid[k] for k in d]), 'light': np.where(np.isfinite(l), l, np.nanmedian(l))}[how]; go = np.array([g.random() for _ in x]) < .62
    y = np.log(173.) + b * (z - np.median(z)) + np.array([u[k] for k in d]) + g.normal(0, DIPSD, len(x)); n = np.minimum(np.exp(y), left - 9); k = go & (n >= FEWEST); c = np.exp(y) > left - 9; return (law, k.sum(), (go & (np.exp(y) < FEWEST)).sum(), (k & c).sum(), *reading(x[k], np.log(n[k]), d[k], l[k], c[k], g, 200))
if mode == 'plant':
    O, d, x, mid, l, left, tock = ground(); g = np.random.default_rng(8); n = 200
    with ProcessPoolExecutor(CORES) as p: A, R = p.map(scattered, range(n), chunksize=10), p.map(world, [(k, s) for k in range(len(LAWS)) for s in range(100)], chunksize=10); A, R = np.array(list(A)), np.array(list(R), float)
    print('WHERE THE SILENCES LAND. Deep dips that fired with 45 s or more still in view: %d. A silence begins within 30 s of the jump after %d of them. Every silence dropped at a random moment of its own run, %d worlds: after %.0f of them (95 of 100 worlds between %.0f and %.0f, the most %d); runs too tight to move anything, left as they are: %.0f a world' % (len(O), tock.sum(), n, np.median(A[:, 0]), *np.quantile(A[:, 0], [.025, .975]), A[:, 0].max(), A[:, 1].mean()))
    y = np.log([o['tock']['n'] for o in O if o['tock']]); cut = np.array([not o['tock']['end'] for o in O if o['tock']]); real = reading(x[tock], y, d[tock], l[tock], cut, g, 4000); c = lambda r, v, q: int(((r[:, q] < .05) & (r[:, v] < 0)).sum())
    print('\nWHAT THEIR LENGTH FOLLOWS, 100 worlds a law on the same dips, days, windows and door; scatter %.2f from day to day and %.2f inside a day, as the real ones have. The middle world (95 of 100 between), and how many of 100 the reader calls (chance under 5 in 100, falling)' % (DAYSD, DIPSD))
    print('   A. cut-off silences taken as "at least that long": silences marked, under 51 s and unmarked, cut by the end of the view | DAY TO DAY power, called | INSIDE A DAY power, called | worlds that read as steep as the hole: day to day, inside a day')
    for i, (nm, b, how) in enumerate(LAWS): r = R[R[:, 0] == i]; m = np.median(r, 0); q = np.quantile(r, [.025, .975], 0); print('      %-46s %3.0f, %2.0f, %2.0f | %+.2f (%+.2f to %+.2f), %3d | %+.2f (%+.2f to %+.2f), %3d | %3d, %3d' % (nm, *m[1:4], m[13], *q[:, 13], c(r, 13, 14), m[15], *q[:, 15], c(r, 15, 16), (r[:, 13] <= real[9]).sum(), (r[:, 15] <= real[11]).sum()))
    print('      THE HOLE, %d silences on %d days, %d cut: day to day power %+.2f (%.4f) | inside a day power %+.2f (%.4f)' % (tock.sum(), len(set(d[tock])), cut.sum(), *real[9:13]))
    print('   B. the first way, a cut-off silence counted as its length: DAY TO DAY rank, called, power | INSIDE A DAY power, called | DEPTH OR LIGHT, day to day: the depth with the light at the bottom held even, called | that light with the depth held even, called')
    for i, (nm, b, how) in enumerate(LAWS): r = R[R[:, 0] == i]; m = np.median(r, 0); q = np.quantile(r, [.025, .975], 0); print('      %-46s %+.2f, %3d, %+.2f (%+.2f to %+.2f) | %+.2f (%+.2f to %+.2f), %3d | %+.2f, %3d | %+.2f, %3d' % (nm, m[4], c(r, 4, 5), m[6], *q[:, 6], m[7], *q[:, 7], c(r, 7, 8), m[9], c(r, 9, 10), m[11], c(r, 11, 12)))
    print('      THE HOLE: day to day %+.2f (%.4f), power %+.2f | inside a day %+.2f (%.4f) | the depth, light even %+.2f (%.4f) | the light, depth even %+.2f (%.4f)' % real[:9]); print('\nworlds read: %d landings, %d lengths; things looked at in the hole: 8' % (n, len(R)))
def handed(a):
    x, n, cut, d, seed = a; g = np.random.default_rng(seed); z = x.copy()
    for q in np.unique(d): i = np.flatnonzero(d == q); z[i] = x[g.permutation(i)]
    return atleast(z, n, cut, d, False)[2]
def without(a): x, n, cut, d, u = a; k = d != u; return u, atleast(x[k], n[k], cut[k], d[k], False)[2]
if mode == 'inside':
    O = [o for o in pairs_() if o['tock']]; d, x, n, cut, new, run, br, dip, share = (np.array([f(o) for o in O]) for f in (lambda o: o['day'], lambda o: np.log(o['low']), lambda o: o['tock']['n'], lambda o: not o['tock']['end'], lambda o: o['new'], lambda o: o['t']['run'], lambda o: o['tock']['bright'], lambda o: np.log(o['n']), lambda o: o['tock']['share'])); every_ = np.ones(len(d), bool); looked = 0
    def line(nm, k, z=x, by=d):
        global looked; r = atleast(z[k], n[k], cut[k], by[k]); looked += 2; print('   %-46s day to day %+.2f (%.4f) | inside %+.2f (%.4f) | scatter %.2f, %.2f | %d silences, %d days' % (nm, *r[:4], r[5], r[6], k.sum(), len(set(d[k]))), flush=True); return r
    print('THE SILENCE AGAINST THE LOWEST BEAT, power (chance), day to day and inside a day; cut-off silences taken as "at least that long"'); real = line('every silence, by day', every_); line('the same, by unbroken run in place of day', every_, by=run)
    for nm, k in (('whole silences only', ~cut), ('first pointings', ~new), ('new pointings', new), ('silences the old marks had', ~br), ('the bright ones the old marks left out', br), ('dips that sank under 3', x <= np.log(3)), ('dips that stayed over 3', x > np.log(3)), ('beat share under .52', share < .52), ('beat share .52 to .60', share >= .52)): line(nm, k)
    k = np.isfinite(dip); print('   and on the dips whose start was seen, the depth beside the length'); line('the lowest beat', k); line('the dip\'s seconds', k, dip)
    U = [u for u in np.unique(d) if (d == u).sum() > 1]; sg = [np.polyfit(x[d == u], np.log(n[d == u]), 1)[0] for u in U if x[d == u].std() > 0]
    with ProcessPoolExecutor(CORES) as p: J, z = p.map(without, [(x, n, cut, d, u) for u in U], chunksize=4), p.map(handed, [(x, n, cut, d, s) for s in range(400)], chunksize=10); J, z = sorted(J, key=lambda t: t[1]), np.array(list(z))
    looked += 3; print('   one day left out at a time: inside power %+.2f to %+.2f; the days that pull hardest %s' % (J[0][1], J[-1][1], ', '.join('%s (%+.2f without it)' % t for t in J[-3:]))); print('   days with two silences or more: %d; the deeper dip goes with the longer silence on %d of them' % (len(sg), sum(v < 0 for v in sg))); print('   the depths handed round inside the days, 400 times: inside power %+.2f in the middle, 95 of 100 %+.2f to %+.2f; as steep as the hole %d of 400' % (np.median(z), *np.quantile(z, [.025, .975]), (z <= real[2]).sum())); print('\nthings looked at: %d' % looked)
if mode == 'twoways':
    g = np.random.default_rng(4); O = [o for o in pairs_() if o['left'] > 60]; looked = 0; S = [o for o in O if o['tock'] and o['tock']['end'] and o['back'][1]]; d = np.array([o['day'] for o in S]); a, b = np.log([o['tock']['b'] - o['t']['b'] for o in S]), np.log(np.maximum([o['back'][0] for o in S], 1)); r = rank(a, b, d, g); print('THE SAME SILENCE TIMED TWICE, %d dips on %d days: from the jump to the end of the quiet light (middle %.0f s) and from the jump until the beat stands again (middle %.0f s). Rank %+.2f (%.4f) | beat back over light quiet: x%.2f on the middle day, half between x%.2f and x%.2f' % (len(S), r[2], np.exp(np.median(V(a, d))), np.exp(np.median(V(b, d))), r[0], r[1], *np.exp(np.quantile(V(b - a, d), [.5, .25, .75])))); looked += 1
    for tag, W in (('dips the light calls silent', [o for o in O if o['tock']]), ('dips it does not', [o for o in O if not o['tock']]), ('every dip', O)):
        d = np.array([o['day'] for o in W]); y = np.log(np.maximum([o['back'][0] for o in W], 1)); seen = np.array([o['back'][1] for o in W]); looked += 2; r, q = rank([np.log(o['low']) for o in W], y, d, g), rank(np.log([o['low'] for o in W])[seen], y[seen], d[seen], g); print('   %-28s %3d dips: the beat is back after %.0f s on the middle day | against the lowest beat before: %+.2f (%.4f) on %d days; beat seen to return, %+.2f (%.4f) on %d' % (tag, len(W), np.exp(np.median(V(y, d))), *r, *q))
    print('\nthings looked at: %d' % looked)
if mode == 'next':
  for bright, head in ((True, 'EVERY STRETCH IN'), (False, 'WITHOUT THE BRIGHT ONES, as the marking rule had it')):
    print(('' if bright else '\n') + '======== ' + head); g = np.random.default_rng(5); O = pairs_(bright); S = [o for o in O if o['tock'] and o['tock']['end']]; d = np.array([o['day'] for o in S]); y = np.log([o['tock']['n'] for o in S]); looked = 0; print('WHAT THE SILENCE CALLS: %d whole silences on %d days. Rank over days (moods handed round), then with the dip\'s own lowest beat held even' % (len(S), len(set(d))))
    F = (('its own closing jump', lambda o: np.log(o['tock']['jump'])), ('its closing jump over the dip\'s', lambda o: np.log(o['tock']['jump'] / o['jump'])), ('seconds from its end to the next deep dip', lambda o: np.log(max(o['nx']['a'] - o['tock']['b'], 1)) if o['nx'] else np.nan), ('the next dip\'s lowest beat', lambda o: np.log(o['nx']['low']) if o['nx'] else np.nan), ('the next dip\'s seconds', lambda o: np.log(o['nx']['n']) if o['nx'] and o['nx']['end'] and o['nx']['start'] else np.nan))
    low = np.log([o['low'] for o in S])
    for nm, f in F:
        x = np.array([f(o) for o in S], float); k = np.isfinite(x); r = rank(y, x, d, g); U = np.array(sorted(set(d[k]))); a, b, c = V(y[k], d[k]), V(x[k], d[k]), V(low[k], d[k]); h = RE()['bymood'](even(a, c[:, None]), even(b, c[:, None]), U, g) if len(U) > 8 else (np.nan, np.nan); looked += 2; print('   %-42s %+.2f (%.4f) on %d days | lowest beat even %+.2f (%.4f) | middle %.2f' % (nm, *r, h[0], h[1], np.exp(np.median(b))))
    C = [o for o in S if o['nx'] and np.isfinite(o['n'])]; d = np.array([o['day'] for o in C]); parts = {'the dip': [o['n'] for o in C], 'the silence': [o['tock']['b'] - o['t']['b'] for o in C], 'the wild light after it': [o['nx']['a'] - o['tock']['b'] for o in C]}; parts['start to start'] = np.sum(list(parts.values()), 0); print('\nTHE WHOLE TURN, dip start to next dip start: %d on %d days' % (len(C), len(set(d))))
    for nm, v in parts.items(): v = np.maximum(np.asarray(v, float), 1); looked += 1; print('   %-26s %5.0f s on the middle day | x%.2f from day to day' % (nm, np.median(V(v, d)), np.exp(np.std(V(np.log(v), d)))))
    a, b = np.log(parts['the dip']), np.log(np.maximum(parts['the silence'], 1)); r = rank(a, b, d, g); looked += 1; print('   the dip against its silence: rank %+.2f (%.4f) on %d days' % r); print('\nthings looked at: %d' % looked)
def nothing(a):
    None
    f, o, x0, x1, seed = a; AF = lib('grs1915_after.py'); G = AF['readers']()[f]['G']; F, s, x, ok, on = G['light'](o); S, fr = G['spectra'](x, ok); real = G['ridge'](S, fr, x0, x1); g = np.random.default_rng(seed); FS = AF['FS']; m = np.repeat(np.convolve(np.pad(np.nan_to_num(F * on, nan=1e3)[x0:x1], 8, mode='edge'), np.ones(17) / 17, 'valid'), FS) / FS; sh = lambda y: float(np.mean(G['ridge'](*(lambda S, fr: (S, fr))(*G['spectra'](g.poisson(np.maximum(y, 0)).astype(np.float32), np.ones(len(y), bool))), 0, x1 - x0)[1] > np.log(3)))
    t = np.arange(len(m)) / FS; out = [sh(m) for _ in range(8)]; put = []
    for rms in (.02, .03, .04, .06, .08):
        k = np.exp(-np.pi * .8 / FS); c = 0j; z = np.zeros(len(m), complex); e = g.normal(size=(len(m), 2)) @ np.array([1, 1j]) * np.sqrt(1 - k * k)
        for i in range(len(m)): c = c * k + e[i]; z[i] = c
        put.append(sh(m * np.exp(rms * (z * np.exp(2j * np.pi * 6.5 * t)).real)))
    return o, x0, x1 - x0, float(np.mean(real[1] > np.log(3))), float(np.median(real[0])), out, put, float(np.median(m) * FS)
if mode == 'noise':
    T = [t for t in table() if t['kind'] == 'silent' and not t['new']]; Q = EV()['every'](); J = [(Q[t['run']]['fold'], t['obs'], t['a'] + 3, max(t['b'] - 6, t['a'] + 33), 100 + i) for i, t in enumerate(T) if t['b'] - t['a'] >= 45]
    with ProcessPoolExecutor(CORES) as p: R = list(p.map(nothing, J, chunksize=2))
    real = np.array([r[3] for r in R]); no = np.array([r[5] for r in R]); put = np.array([r[6] for r in R]); print('IS A FAINT BEAT HIDDEN IN THE SILENCE? %d silent stretches of 45 s or more in the first 104 pointings, each beside its own light with counting noise only (8 draws). Share of seconds the tracked peak stands 3 times over its surroundings' % len(R)); print('   seen: middle %.2f (%.2f to %.2f) | no beat at all: middle %.2f (%.2f to %.2f) | seen over its own noise: %+.3f on the middle stretch, above every one of its 8 draws on %d of %d (1 in 9 would be %d)' % (np.median(real), *np.quantile(real, [.05, .95]), np.median(no), *np.quantile(no, [.05, .95]), np.median(real - np.median(no, 1)), (real > no.max(1)).sum(), len(R), round(len(R) / 9)))
    print('   a beat put on the same light, 6.5 a second: ' + ', '.join('%.0f of 100 of the light, share %.2f' % (100 * a, np.median(put[:, i])) for i, a in enumerate((.02, .03, .04, .06, .08)))); lev = np.array([np.interp(r, np.r_[np.median(n), np.maximum.accumulate(p)], (0, .02, .03, .04, .06, .08)) for r, n, p in zip(real, no, put)]); print('   the beat each stretch would need to look as it does: middle %.1f of 100 of the light, 9 in 10 under %.1f' % (100 * np.median(lev), 100 * np.quantile(lev, .9)))
    k = np.argsort(-(real - no.max(1)))[:12]; print('   the ones that stand furthest over their own noise, kept in view:'); [print('      %s from %d s, %d s: share %.2f against %.2f at most in its noise, tracked at %.1f a second' % (R[i][0], R[i][1], R[i][2], real[i], no[i].max(), R[i][4])) for i in k]; print('\nthings looked at: %d' % len(R))
if mode == 'when':
    g = np.random.default_rng(6); T = table(); looked = 0; Q = EV()['every'](); tot = sum(q['b'] - q['a'] for q in Q); print('WHERE THE WATCHED TIME GOES, %d s: ' % tot + ', '.join('%s %.1f of 100' % (k, 100 * sum(t['b'] - t['a'] for t in T if t['kind'] == k) / tot) for k in KIND) + '; the rest is wild light'); D = {}; W = {}
    for q in Q: W[q['day']] = W.get(q['day'], 0) + q['b'] - q['a']
    for t in T: D.setdefault(t['day'], collections.Counter())[t['kind']] += t['b'] - t['a']
    only = [u for u, c in D.items() if set(c) == {'silent'}]; print('days with a stretch of any kind %d of %d watched; days that hold silence and nothing else: %d' % (len(D), len(W), len(only))); Y = LI()['YEAR']; yr = sorted({int(Y(u)) for u in W}); print('   by year, silent share of the watched time (days that hold nothing else): ' + ', '.join('%d: %.0f (%d)' % (y, 100 * sum(D[u]['silent'] for u in D if int(Y(u)) == y) / sum(W[u] for u in W if int(Y(u)) == y), sum(int(Y(u)) == y for u in only)) for y in yr))
    U = np.array(sorted(D)); x = np.array([D[u]['silent'] / W[u] for u in U]); y = np.array([np.nanmedian([t['dim'] for t in T if t['day'] == u]) for u in U]); h = np.array([np.nanmedian([t['hard'] for t in T if t['day'] == u]) for u in U])
    for nm, v in (('light in its stretches', y), ('hardness in its stretches', h)): k = np.isfinite(v); r = RE()['bymood'](x[k], v[k], U[k], g); looked += 1; print('   the day\'s silent share against its %s: rank %+.2f (%.4f) on %d days' % (nm, r[0], r[1], k.sum()))
    print('\nthings looked at: %d' % looked)
