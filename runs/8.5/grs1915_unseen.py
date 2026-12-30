# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

None
import json, os, sys
from concurrent.futures import ProcessPoolExecutor
import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); U = H + '/raw/grs1915/xte/unseen/'
G = {'__file__': H + '/grs1915_dips.py', '__name__': 'x'}; exec(open(H + '/grs1915_dips.py').read(), G); G['X'] = U; G['K'] = U + 'cache/'
def load(o): return G['load'](o)
def day(o, sec):
    None
    z = np.load(U + 'cache/' + o + '.npz'); return DAY0[o] + (float(z['a']) + float(z['z']) + sec) / 86400
def zero(o):
    import glob
    from astropy.io import fits
    h = fits.open(sorted(glob.glob(U + 'obs/' + o + '/FS46*'))[0])[1].header; return float(h['MJDREFI']) + float(h['MJDREFF'])
OBS = sorted(os.listdir(U + 'obs')) if os.path.isdir(U + 'obs') else []; DAY0 = {o: zero(o) for o in OBS}
def runs(o):
    None
    M = {'__file__': H + '/grs1915_marks.py', '__name__': 'x'}; src = open(H + '/grs1915_marks.py').read(); F = G['light'](o)[0]; L = np.log(F); m = np.full(len(F), np.nan); rng = lambda x, w: (lambda p: np.nanmax(p, 1)[:len(x)] - np.nanmin(p, 1)[:len(x)])(np.lib.stride_tricks.sliding_window_view(np.pad(x, w // 2, constant_values=np.nan), w))
    import warnings; warnings.simplefilter('ignore')
    for i in range(len(F)): w = L[max(0, i - 1):i + 2]; m[i] = np.nanmedian(w) if np.isfinite(w).any() else np.nan
    quiet = (rng(m, 10) < .45) & np.isfinite(m); out = []; i = 0
    while i < len(F):
        if not quiet[i]: i += 1; continue
        j = i
        while j + 1 < len(F) and (quiet[j + 1] or not np.isfinite(m[j + 1])) and not (np.isnan(m[j + 1:j + 60]).all() and j + 60 < len(F)): j += 1
        if j - i >= 50 and np.nanmin(m[i:j + 1]) <= np.log(2600):
            e = j + np.nanargmax(np.nan_to_num(F[j:j + 25], nan=0)) if j + 25 < len(F) else j; c0 = i < 8 or not np.isfinite(m[max(0, i - 8):i]).any(); c1 = not np.isfinite(m[j + 1:j + 20]).any(); out.append((i, int(e), 'both' if c0 and c1 else 'start' if c0 else 'end' if c1 else '', int(np.exp(np.nanmin(m[i:j + 1])))))
        i = j + 1
    return o, len(F), out
if __name__ == '__main__' and sys.argv[1] == 'load':
    with ProcessPoolExecutor(4) as p:
        for r in p.map(load, OBS): print('%-16s starts day %.4f | span %5d s | slow light curve %5d s | fast %5d s | middle %.0f counts/s each | fast over slow counts %.3f' % (r[0], day(r[0], 0), r[1], r[2], r[3], r[6], r[7]))
if __name__ == '__main__' and sys.argv[1] == 'marks':
    with ProcessPoolExecutor(4) as p:
        for o, n, R in p.map(runs, OBS): print('%-16s day %.4f, %d s: ' % (o, day(o, 0), n) + (' | '.join('%d to %d = %d s %s, least %d, ends day %.4f' % (a, b, b - a, c, k, day(o, b)) for a, b, c, k in R) or 'no quiet stretch'))
LINE = lambda x: max(174.7 - 31.88 * x, 0.)
def one(a):
    None
    o, i, j, cut, _ = a; F, s, x, ok, on = G['light'](o); S, f = G['spectra'](x, ok); nu, sc = G['ridge'](S, f, i, j); seen = np.isfinite(F[i:j]) & np.isfinite(S[i:j]).all(1); nu = G['fill'](np.where(seen, nu, np.nan)); L = G['fill'](np.where(seen, F[i:j], np.nan)); k = lambda v: np.convolve(np.pad(v, 7, mode='edge'), np.ones(15) / 15, 'valid'); m = k(nu); n = j - i
    P = np.nanmean(S[i + max(int(m.argmin()) - 7, 0):i + int(m.argmin()) + 8], 0); q = (f >= 1.5) & (f <= 12); top = float(f[q][P[q].argmax()])
    return dict(obs=o, a=i, b=j, cut=cut, day=round(day(o, j), 4), sec=n, unseen=int((~seen).sum()), beats=float(nu.sum()), low_pitch=float(m.min()), low_at=int(m.argmin()), climb_s=n - int(m.argmin()), end_pitch=float(np.median(nu[-25:-5])), low_light=float(k(L).min()), spike=float(np.nanmax(F[max(j - 3, 0):j + 3])), hard=float(np.nanmedian(s[2][i:j] / s[0][i:j])), sure=float(np.mean(sc > np.log(3))), summed_top=top, line=LINE(float(m.min())), _nu=nu.tolist(), _L=L.tolist())
if __name__ == '__main__' and sys.argv[1] == 'read':
    with ProcessPoolExecutor(4) as p: A = [(o, *r) for o, n, R in p.map(runs, OBS) for r in R]; R = list(p.map(one, A, chunksize=2))
    json.dump(R, open(U + 'dips.json', 'w')); print('throw = 174.7 - 31.88 x lowest pitch, fixed before these files were pulled; "summed" = the tallest single peak in the 15 s around the bottom, read without the tracker')
    for r in R: print('%-15s ends day %.4f | %4d s %-5s | %5.0f beats | lowest %.2f a second (summed %.2f), %4d s before the end | ends at %.1f | light least %4.0f, spike %5.0f, top band over bottom %.3f | beat stands on %3.0f%% of seconds | the line %5.1f mJy' % (r['obs'], r['day'], r['sec'], r['cut'], r['beats'], r['low_pitch'], r['summed_top'], r['climb_s'], r['end_pitch'], r['low_light'], r['spike'], r['hard'], 100 * r['sure'], r['line']))
