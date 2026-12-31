# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

""
import os, sys, json, hashlib
H = os.path.abspath(sys.argv[1]); sys.argv = ['x', 'none']; import numpy as np
S = {'__file__': H + '/ah55_dark.py', '__name__': 'x'}; exec(compile(open(H + '/ah55_dark.py').read(), 'ah55_dark.py', 'exec'), S); J = S['J']; HOLD, lit = J['HOLD'], J['lit']; lg = np.log10
for f in ('ah55_dark.py', 'ah55_joules.py', 'ah46_ledger.py', 'ah46_data.py'): print('loaded', f, hashlib.sha256(open(H + '/' + f, 'rb').read()).hexdigest()[:12])
WD = json.load(open(H + '/ah55_dark_set.json')); WJ = json.load(open(H + '/ah55_joules_set.json')); q = lambda v: '%.2f [%.2f, %.2f]' % tuple(np.percentile(v, [50, 2.5, 97.5]))
RUN = {'MAXI J1820+070 2018 radio 1.93 cm': (0, 4.5, 7.4, 12.2), 'GX 339-4 2010/11 radio 3.33 cm': (0, 3.1, 8.7, 13.3)}
def run(key, lag, start, same, seed=5):
    M, n, band = HOLD[key][:3]; d = M['LEG'][n]; keep = (d['x'], d['down'], M['fall'], M['T0'].get(n)); a, z = d['down']; X0 = d['x'][band]; r = d['radio']; last = min(r[0][r[0] <= z].max(), X0[0][X0[0] <= z].max())
    def fall(m, *k):
        out = keep[2](m, *k); X = [np.array(v, float) for v in X0[:3]]; X[0] = X[0] + lag
        if same and lag: y = 10 ** np.interp(last, X[0][X[1] > 0], lg(X[1][X[1] > 0])); c = X[0] < last; X = [np.append(v[c], e) for v, e in zip(X, (last, y, 0.))]
        d['x'] = dict(keep[0], **{band: tuple(X)})
        if start: d['down'] = (a + lag, z); w = keep[3] or (a, a + .01); M['T0'][n] = (w[0] + lag, w[1] + lag)
        return out
    M['fall'] = fall
    try:
        R, (v, me, ab, rt, ry, re) = J['hold'](key, np.random.default_rng(seed)); xs = d['x'][band]; end = min(rt[rt <= z].max(), xs[0][xs[0] <= z].max()); med = (np.median(ab[0], 1)[:, None], ab[1]); L = lit(xs, rt, 15); due = M['on_line'](med, L)[0]; low = v[0].min()
        return dict(dark=np.minimum(J['wide'](R[4], WD[key]['share of what was due while held']), 9), back=J['wide'](R[5], WJ[key]['given back over held']), days=R[3], after=R[7], bdue=R[6], end=end - a, rt=rt - a, over=10 ** (ry - due), cover=(L >= low), use=(rt >= a) & (rt <= end))
    finally:
        d['x'], d['down'], M['fall'] = keep[:3]
        if keep[3] is None: M['T0'].pop(n, None)
        else: M['T0'][n] = keep[3]
def plant(key, lag):
    M, n, band = HOLD[key][:3]; d = M['LEG'][n]; a, z = d['down']; g = np.random.default_rng(5); v, me = M['rise'](n, band); l_, x0 = M['line'](v, me, g, 1200); med = (np.median(l_, 1)[:, None], x0); rt, ry, re = M['fall'](n); x = d['x'][band]; k = x[1] > 0
    f = lambda t: M['on_line'](med, np.interp(t - lag, x[0][k], lg(x[1][k])))[0]; fine = np.arange(rt[0], min(rt[-1], z) + .01, .05); y = np.where(fine < a + lag, M['on_line'](med, np.interp(fine, x[0][k], lg(x[1][k])))[0] + lg(.03), f(fine)); old = d['beat']; d['beat'] = None
    try: R = M['book'](n, band, fine, y, med); return R[4][0], R[2][0], R[5][0], R[7][0]
    finally: d['beat'] = old
if __name__ == '__main__':
    for key, lags in RUN.items():
        print('\n%s' % key)
        for lag in lags:
            for start, same in ([(0, 0)] if not lag else [(0, 0), (0, 1), (1, 0), (1, 1)]):
                r = run(key, lag, start, same); s = run(key, lag, start, same, 6); lab = 'FILED, no shift' if not lag else 'WAY %s, end %s' % ('B' if start else 'A', 'same' if same else 'open')
                print('  delay %4.1f d | %-18s | missing while dark %s | given back over held %s (another seed %s) | dark for %s d | after, x%.2f of the line | last day %.0f, %d radio days' % (lag, lab, q(r['dark']), q(r['back']), q(s['back']), q(r['days']), np.median(r['after']), r['end'], r['use'].sum()))
        print('  READING BY READING, times the line, day after the flicker\'s return (* = dimmer than any light on the way up)')
        P = [run(key, l, 0, 0) for l in lags]; print('    day   ' + ' '.join('%7s' % ('%.1f d' % l) for l in lags))
        for i, t in enumerate(P[0]['rt']):
            if t >= -3: print('    %5.1f ' % t + ' '.join('%7s' % (('%.2f' % p['over'][i] + ('' if p['cover'][i] else '*')) if np.isfinite(p['over'][i]) else '-') for p in P))
        M, n, band = HOLD[key][:3]; d = M['LEG'][n]; X = d['x'][band]; k = (X[0] > d['down'][0] - 30) & (X[0] < d['down'][0] + 25) & (X[1] > 0)
        print('  X-RAY READINGS around the return, day:light ' + ' '.join('%.1f:%.3g' % (t - d['down'][0], v) for t, v in zip(X[0][k], X[1][k])))
        print('  A PLAIN DELAY PLANTED (dark until the return plus the delay, then exactly on the line of the earlier X-rays), read with no shift:')
        for l in lags[1:]: print('    delay %.1f d: missing while dark %.2f, given back over held %.2f, back on the line after %.1f d, then x%.2f of the line' % (l, *plant(key, l)))
