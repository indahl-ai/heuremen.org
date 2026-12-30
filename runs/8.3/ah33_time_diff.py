# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

None
import os, sys
import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); T = {'__file__': H + '/ah33_time.py', '__name__': 'x'}; exec(compile(open(H + '/ah33_time.py').read(), 'ah33_time.py', 'exec'), T)
import json
COV, LAG, FAM, READERS = T['COV'], T['LAG'], T['FAM'], T['READERS']; A, A2, B, B2 = (READERS[i] for i in (0, 3, 4, 7)); assert [r[0] for r in (A, A2, B, B2)] == ['RISE', 'RISE late', 'RETURN', 'RETURN late']
PAIRS = {'sealed': (A, 0, B), 'RISE without its first epoch': (A, 1, B), 'RISE late': (A2, 0, B), 'both late': (A2, 0, B2)}
J = json.load(open(T['SELF'][1])); wide = lambda R: J[T['name'](R)]; NAME = lambda p: 'ah33time-diff-' + p.replace(' ', '-'); FILES = T['SELF'] + [H + '/ah33_time_diff.py']; OUT = 'ah33_time_diff_out.txt'
label = '%s plants in both stretches, true lags -12 to 12 d each, widenings x%g and x%g'
def draw(P, w, g, n):
    p = np.exp((P - P.max(-1, keepdims=True)) / w); c = np.concatenate([np.zeros((len(p), 1)), np.cumsum((p[:, 1:] + p[:, :-1]) / 2, 1)], 1); c /= c[:, -1:]
    return np.array([np.interp(g.random(n), ci, LAG) for ci in c])
def diff(PA, PB, wa, wb, g, n=20000): return np.percentile(draw(PB, wb, g, n) - draw(PA, wa, g, n), [50, 2.5, 97.5], axis=1).T
def build(R, skip):
    o, x, te = T['build'](R); return (o, x, te) if not skip else (T['Track'](te[skip:], *T['curve'](x[0], x[1])), x, te[skip:])
def cover(fams):
    N = 2000
    for p, (ra, skip, rb) in PAIRS.items():
        wa, wb = wide(ra), wide(rb); COV['plan'](NAME(p), FILES, [(label % (f, wa, wb), s) for f in fams for s in (3, 4)], OUT); (a, xa, ta), (b, xb, tb) = build(ra, skip), build(rb, 0)
        for f in fams:
            c = []
            for s in (3, 4):
                (PA, LA), (PB, LB) = T['measure'](a, ra, xa, ta, f, N, s), T['measure'](b, rb, xb, tb, f, N, s); q = diff(PA, PB, wa, wb, np.random.default_rng([s, 31])); D = LB - LA; ok = (q[:, 1] <= D) & (D <= q[:, 2])
                c.append('%.3f %s' % (ok.mean(), COV['record'](NAME(p), FILES, .95, label % (f, wa, wb), int(ok.sum()), N, s, OUT)))
            say = []
            for la, lb in ((0, 0), (8, 8), (0, 8)): q = diff(T['measure'](a, ra, xa, ta, f, 300, 5, la)[0], T['measure'](b, rb, xb, tb, f, 300, 5, lb)[0], wa, wb, np.random.default_rng([5, 31])); say.append('%d and %d d %.2f' % (la, lb, ((q[:, 1] > 0) | (q[:, 2] < 0)).mean()))
            print('%-28s %-8s holds the true difference, seeds 3 and 4: %s | called DIFFERENT at true lags %s' % (p, f, ', '.join(c), ', '.join(say)), flush=True)
def handling():
    t, v = T['points']('AMI'); R = dict(zip(np.round(t, 4), v)); Y = np.array([R[a] for a in np.round(T['EP'], 4)]); bt, br, be = T['bat'](); xt, xr = T['points']('XRT_WT', 'XRT_PC')
    O = np.array([[float(z) for z in l.split()[:3]] for l in open(T['RAW'] + 'bat/MAXIJ1820p070.orbit.lc.txt') if l.strip() and l[0] != '#']); O[:, 0] = 51910 + O[:, 0] / 86400; O = O[(O[:, 0] > 58189) & (O[:, 0] < 58540)]
    def lag(w, tt, rr, half=1.5, zero=58188., skip=0):
        k = np.where(T['window'](w))[0][skip:]; m = np.array([rr[np.abs(tt - a) <= half].mean() for a in tt]); c = (np.concatenate([[T['G0'] - 100, zero], tt]), np.concatenate([[0, 0], m]))
        return T['quant'](T['Track'](T['EP'][k], *c).post(np.log10(Y[k])), J[T['name']((w, 'BAT', 'track'))])[0, 0]
    print('AFTER THE FACT, middle values only, days (as sealed: RISE %+.1f, RETURN %+.1f)' % (lag('RISE', bt, br), lag('RETURN', bt, br)))
    print('  RISE, X-ray zero until MJD: ' + ', '.join('%g %+.1f' % (z, lag('RISE', bt, br, zero=z)) for z in (58184., 58186., 58187., 58188.5, 58189.)))
    for w in ('RISE', 'RETURN'): print('  %s, smoothing: none %+.1f, 5-day %+.1f | orbit by orbit, 1-day mean %+.1f | day stamp +0.6 instead of +0.5 %+.1f' % (w, lag(w, bt, br, .1), lag(w, bt, br, 2.6), lag(w, O[:, 0], O[:, 1], .5), lag(w, bt + .1, br)))
    k = xt < 58540; print('  RISE on XRT, no smoothing: %+.1f | without the first radio epoch %+.1f | X-ray zero until 58187 %+.1f, until 58189 %+.1f' % tuple(lag('RISE', xt[k], xr[k], .01, z, n) for z, n in ((58188., 0), (58188., 1), (58187., 0), (58189., 0))))
    for w, S in (('RISE', (1, 2, 3, 5, 8, 13)), ('RETURN', (1, 2, 3, 4))): print('  %s, first radio epochs left out: ' % w + ', '.join('%d %+.1f' % (n, lag(w, bt, br, skip=n)) for n in S))
if __name__ == '__main__':
    a = sys.argv[1:]
    if a[:1] == ['cover']: cover(a[1:] or FAM)
    elif a == ['handling']: handling()
    else:
        t, v = T['points']('AMI'); R = dict(zip(np.round(t, 4), v)); y = lambda te: np.log10(np.array([R[z] for z in np.round(te, 4)]))
        for p, (ra, skip, rb) in PAIRS.items():
            (a, _, ta), (b, _, tb) = build(ra, skip), build(rb, 0); q = diff(a.post(y(ta)), b.post(y(tb)), wide(ra), wide(rb), np.random.default_rng(1), 400000)[0]; ok, why = COV['standing'](NAME(p), FILES)
            print('RETURN minus RISE, %-28s %+.1f d %s -> %s (%s)' % (p + ':', q[0], '[%+.1f, %+.1f]' % (q[1], q[2]) if ok else 'interval not proven', ('DIFFERENT' if q[1] > 0 or q[2] < 0 else 'CANNOT_TELL') if ok else 'no call', why))
