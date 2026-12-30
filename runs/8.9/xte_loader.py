# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

None
import glob, os, re, sys, warnings; warnings.filterwarnings('ignore')
os.environ.setdefault('OMP_NUM_THREADS', '1')
from concurrent.futures import ProcessPoolExecutor
import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); FS = 128; TICKS = 256
def band(c): return np.where(c <= 13, 0, np.where(c <= 35, 1, 2))
def xenon(words, row_time):
    None
    u = np.asarray(words).astype(np.int64).reshape(len(row_time), -1) & 0xFFFF; new = np.r_[True, np.diff(row_time) != 0]; blk = np.repeat(np.cumsum(new) - 1, u.shape[1]); u = u.ravel(); ev = u >> 15 == 1; mk = (u >> 15 == 0) & ((u >> 3 & 0xFFF) == 0xFFF); n = np.cumsum(mk); first = np.r_[0, np.flatnonzero(np.diff(blk)) + 1]; base = (n - mk)[first]; k = n - base[blk] - 1
    held = np.bincount(blk[mk], minlength=len(first)); g = ev & (k >= 0) & (k < TICKS); return blk[g], k[g], u[g] >> 1 & 255, u[g] >> 12 & 7, np.asarray(row_time)[new], np.minimum(held, TICKS)
def channel(bits, desc):
    None
    w = desc.split(')^(')[0].strip('('); at = 0
    for name, n in re.findall(r'([A-Z])\[(?:[^\[\]]|\[[^\[\]]*\])*\]\{(\d+)\}', w):
        if name == 'C': lo = np.array([int(re.split('[~:]', b)[0]) for b in re.search(r'C\[([^\]]*)\]\{', w)[1].split(',')]); i = (bits[:, at:at + int(n)] * (1 << np.arange(int(n))[::-1])).sum(1); return lo[np.minimum(i, len(lo) - 1)]
        at += int(n)
    raise ValueError(desc[:80])
def load(folder, o, cache, only=None):
    from astropy.io import fits
    slow = []; B = []; X = []; E = []; T = []; z0 = None
    for f in sorted(glob.glob(folder + o + '/FS*')):
        h = fits.open(f)[1]; m = h.header.get('DATAMODE', '')
        if not (m == 'Standard1b' or m == 'GoodXenon1_2s' or re.match(r'B_\w+_0_35_', m) or re.match(r'E_\w+_(0|36)_1s', m)): continue
        z = h.header['TIMEZERO']; z0 = z if z0 is None else z0; assert abs(z - z0) < 1e-3, (o, f, z, z0)
        if m == 'Standard1b': slow += [(float(r['Time']), np.array([np.array(r['XeCntPcu%d' % k], float) for k in range(5)])) for r in h.data]
        elif m[0] == 'B': B.append(h)
        elif m[0] == 'G': X.append(h)
        elif '_36_1s' in m: T.append(h)
        else: E.append((h, fits.open(f)))
    if not slow: return o, 0, 0, 0, 'no slow light curve'
    a = min(s[0] for s in slow); n = int(round(max(s[0] for s in slow) + 128 - a)); P8 = np.full((5, n * 8), np.nan)
    for t, c in slow: i = int(round(t - a)) * 8; P8[:, i:i + 1024] = c
    P = P8.reshape(5, n, 8).sum(2); N = n * FS; G = np.zeros((3, N), np.float32); ok = np.zeros(N, bool); top = np.zeros(N, bool); used = []
    def put(kind, i, b, good):
        None
        g = np.zeros(N, bool); [g.__setitem__(slice(max(x, 0), max(y, 0)), True) for x, y in good]; g &= ~ok; k = (i >= 0) & (i < N); k[k] = g[i[k]]
        for q in range(3): G[q] += np.bincount(i[k & (b == q)], minlength=N).astype(np.float32)
        ok[g] = True; used.append('%s %.0f s' % (kind, g.sum() / FS)) if g.any() else None; return g
    if B and only in (None, 'B'):
        for h in B:
            t = np.array(h.data['Time'], float); C = [tuple(map(int, (b + '~' + b).split('~')[:2])) for b in re.search(r'C\[([^\]]*)\]', h.header['TDDES2'])[1].split(',')]; x = np.array(h.data['XeCnt'], np.float32).reshape(len(t), len(C), -1, int(round(1 / FS / h.header['1CDLT2']))).sum(3); L = x.shape[2]; q = np.array([0 if c[1] <= 13 else 1 for c in C]); assert all(c[1] <= 13 or c[0] >= 14 for c in C), C
            for r, s in enumerate(t):
                i = int(round((s - a) * FS)); j = min(i + L, N)
                if i >= 0 and j > i: G[0, i:j] = x[r][q == 0].sum(0)[:j - i]; G[1, i:j] = x[r][q == 1].sum(0)[:j - i]; ok[i:j] = True
        used.append('B %.0f s' % (ok.sum() / FS))
        for h in T:
            e = np.array(h.data['Event']); t = np.array(h.data['Time'], float); i = np.floor((t[e[:, 0].astype(bool)] - a) * FS + 1e-6).astype(int); G[2] += np.bincount(i[(i >= 0) & (i < N)], minlength=N); top[max(int((t.min() - a) * FS), 0):int((t.max() - a) * FS)] = True
    if only in (None, 'X'):
        for h in X: b, k, c, det, t, held = xenon(h.data['EventWords'], np.array(h.data['Time'], float)); s = np.round((t - a) * FS).astype(int); g = put('Xenon', s[b] + k, band(c), zip(s, s + held)); top |= g
    if only in (None, 'E'):
        for h, whole in E:
            e = np.array(h.data['Event']).astype(int); t = np.array(h.data['Time'], float); v = e[:, 0] == 1; c = channel(e[v], h.header['TEVTB2']); J = [x.data for x in whole if x.name == 'GTI'][0]; g = put('events', np.floor((t[v] - a) * FS + 1e-6).astype(int), band(c), [(int(np.ceil((x['Start'] - a) * FS)), int(np.floor((x['Stop'] - a) * FS))) for x in J]); top |= g
    os.makedirs(cache, exist_ok=True); np.savez_compressed(cache + o + '.npz', a=a, z=z0, pcu=P, pcu8=P8.astype(np.float32), fast=G, ok=ok, top=top); return o, n, int(np.isfinite(P[0]).sum()), int(ok.reshape(-1, FS).all(1).sum()), ', '.join(used) or 'no fast file'
def light(f, dark):
    None
    z = np.load(f); P, G, ok = z['pcu'], z['fast'], z['ok']; n = P.shape[1]; g = ok.reshape(-1, FS).all(1); s = G.reshape(3, -1, FS).sum(2); on = np.nansum(P > 5, 0).astype(float); on[on == 0] = np.nan; i = np.arange(n); k = np.isfinite(on); on = on[k][np.clip(np.searchsorted(i[k], i), 0, k.sum() - 1)]; F = np.where(g, s.sum(0) / on, np.nan); F[F < dark] = np.nan; return F, s / on, G.sum(0), ok, on
def spelled(seed, blocks=20, rate=9.):
    None
    g = np.random.default_rng(seed); rows, times, true = [], [], []
    for b in range(blocks):
        w = []; ticks = TICKS if b % 7 else int(g.integers(40, TICKS))
        for k in range(ticks):
            w.append(0x7FF8 | (4 if k == 0 else 0)); m = g.poisson(rate); d, an, c, half = g.integers(0, 5, m), g.integers(0, 6, m), g.integers(0, 256, m), np.sort(g.integers(0, 2, m)); w += list(1 << 15 | d << 12 | an << 9 | c << 1 | half); true += [(b, k, x, y) for x, y in zip(c, d)]
        w += [0] * (-len(w) % 256); r = np.array(w, np.uint16).astype(np.int16).reshape(-1, 256); rows.append(r); times += [1000. + 2 * b] * len(r)
    return np.concatenate(rows), np.array(times), np.array(true)
def against(a):
    None
    folder, o, cache, only = a; r = load(folder, o, cache + (only or 'all') + '/', only)
    if not r[3]: return o, only, r[4], None
    z = np.load(cache + (only or 'all') + '/' + o + '.npz'); P = z['pcu8'].sum(0); x = z['fast'].sum(0).reshape(-1, 16).sum(1); k = z['ok'].reshape(-1, 16).all(1) & np.isfinite(P); hp = lambda y: y - np.convolve(np.where(k, y, 0), np.ones(9), 'same') / np.maximum(np.convolve(k, np.ones(9), 'same'), 1); p, q = np.where(k, hp(np.nan_to_num(P)), 0), np.where(k, hp(x), 0); c = [float((p[16:-16] * np.roll(q, s)[16:-16]).sum()) for s in range(-8, 9)]
    if not P[k].sum(): return o, only, r[4], None
    return o, only, r[4], (float(x[k].sum() / P[k].sum()), int(np.argmax(c)) - 8, float(max(c) / np.sqrt((p ** 2).sum() * (q ** 2).sum())), int(k.sum() / 8))
def same(o):
    None
    X = H + '/raw/grs1915/xte/'; load(X + 'obs/', o, X + 'cache_check/'); a, b = np.load(X + 'cache/' + o + '.npz'), np.load(X + 'cache_check/' + o + '.npz'); r = all(np.array_equal(a[k], b[k], equal_nan=k == 'pcu') for k in ('a', 'z', 'pcu', 'fast', 'ok', 'top')); os.remove(X + 'cache_check/' + o + '.npz'); return o, r, float(a['fast'].sum())
if __name__ == '__main__' and sys.argv[1] == 'plant':
    hit = 0
    for s in range(20): w, t, true = spelled(s); b, k, c, d, start, held = xenon(w, t); hit += len(b) == len(true) and (np.c_[b, k, c, d] == true).all() and len(start) == 20
    print('made-up Good Xenon files, about 45,000 known events each, some blocks cut short: every event back in its own bin, detector and channel in %d of 20' % hit)
    with ProcessPoolExecutor(4) as p: S = list(p.map(same, sorted(f[:-4] for f in os.listdir(H + '/raw/grs1915/xte/cache') if f.endswith('.npz'))))
    print('GRS 1915+105, binned pointings: every array the same as F522\'s own loader wrote in %d of %d, %.0f million counts%s' % (sum(x[1] for x in S), len(S), sum(x[2] for x in S) / 1e6, '' if all(x[1] for x in S) else ' | not the same: ' + ', '.join(x[0] for x in S if not x[1])))
    folder = H + '/raw/j17091/xte/obs/'; cache = H + '/raw/j17091/xte/plant/'; rows = [l.rstrip('\n').split('\t') for l in open(H + '/j17091_modes.tsv')]; i = rows[0].index('beat_modes'); M = {r[0]: r[i] for r in rows[1:] if len(r) > i}; two = [o for o, m in M.items() if 'GoodXenon' in m and ('_0_1s' in m or 'B_' in m)][:16]; one = [o for o, m in M.items() if o not in two and 'GoodXenon' in m][::25][:8]
    jobs = [(folder, o, cache, k) for o in two + one for k in ('X', 'E', 'B') if {'X': 'GoodXenon', 'E': '_0_1s', 'B': '0_35'}[k] in M[o]]
    with ProcessPoolExecutor(4) as p: R = list(p.map(against, jobs))
    print('real files of IGR J17091-3624 against the slow light curve (all detectors, all channels): counts over its counts | shift in 1/8 s that lines them up best | how alike at 1/8 s | seconds')
    for o, only, used, r in R: print('   %-16s %-34s %s' % (o, used, '%.3f | %+d | %.3f | %d' % r if r else 'no slow light curve at those seconds'))
    by = {}
    for o, only, used, r in R:
        if r: by.setdefault(o, {})[only] = np.load(cache + only + '/' + o + '.npz')
    both = sum(float((a['ok'] & b['ok']).sum()) / FS for z in by.values() if len(z) > 1 for a, b in [list(z.values())[:2]]); print('   two wrappers in one pointing: %d pointings, %.0f s in common (they take turns)' % (sum(len(z) > 1 for z in by.values()), both))
    v = [r[3] for r in R if r[3]]; import shutil; shutil.rmtree(cache); print('%d reads of %d pointings: counts over the slow counts %.3f to %.3f, shift 0 in %d of %d' % (len(v), len({r[0] for r in R}), min(x[0] for x in v), max(x[0] for x in v), sum(x[1] == 0 for x in v), len(v)))
