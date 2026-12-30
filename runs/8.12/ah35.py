# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

None
import os, sys
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS', 'MKL_NUM_THREADS'): os.environ[_k] = '1'
import gzip, hashlib, json
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from astropy.io import fits
from scipy.special import ndtr
H = os.path.dirname(os.path.abspath(__file__)); X_ = H + '/raw/ah35/'; CPU = int(os.environ.get('AH35_CPU', 4)); N = int(os.environ.get('AH35_N', 1000)); mode = (sys.argv[1:] or ['read'])[0]
for _n in ('', '_2', '_3', '_4', '_5'):
    if _n != '_5' or mode != 'practice': assert hashlib.sha256(open(H + '/AH35_RULE%s.md' % _n, 'rb').read()).hexdigest() in open(H + '/AH35_RULE%s.sha256' % _n).read(), 'rule does not match its seal'
COV = {'__file__': H + '/h2/coverage.py', '__name__': 'x'}; exec(open(H + '/h2/coverage.py').read(), COV)
SELF = [H + '/ah35.py', H + '/ah35_set.json', X_ + 'pitch.tsv', X_ + 'past_band.npz', X_ + 'xte/mllc_GX339-4.fits.gz', H + '/raw/ah33/1211.1600.src']

_s = open(H + '/ah33.py').read(); T33 = {'__file__': H + '/ah33.py', '__name__': 'x'}; exec(_s[:_s.index("if 'cover' in sys.argv:")], T33); use = T33['use']; best = {}
for r in sorted((l.split('\t') for l in open(X_ + 'pitch.tsv').read().split('\n')[1:] if l), key=lambda r: abs(float(r[5]) - float(r[1]))):
    if r[6] == 'readable': best.setdefault(int(r[0]), r)
ID = np.array(sorted(best)); lg = lambda v: (np.log10(v[0]), v[1] / v[0] / np.log(10)); DAY = np.array([use[i]['day'] for i in ID]); OB = np.array([use[i]['ob'] for i in ID]); PH = np.array([use[i]['ph'] for i in ID]); OBI = np.unique(OB, return_inverse=True)[1]; NAME = [use[i]['date'] for i in ID]
LIGHT, ELIGHT = np.array([lg(use[i]['x']) for i in ID]).T; EY = np.array([lg(use[i]['hi'])[1] for i in ID]); _q = np.array([[float(v) for v in best[i][7:16]] for i in ID]); PITCH, EPITCH = _q[:, ::3], (_q[:, 2::3] - _q[:, 1::3]) / 3.92; NEAR = np.abs(np.array([float(best[i][5]) for i in ID]) - DAY) <= .5
def radio(): return np.array([lg(use[i]['hi'])[0] for i in ID])
def week():
    h = fits.open(gzip.open(X_ + 'xte/mllc_GX339-4.fits.gz'))['RXTEDATA']; t = h.data['TIME'] + h.header['MJDREFI'] + h.header['MJDREFF']; v, e = np.array(h.data['P49RATE'], float), np.array(h.data['P49ERR'], float); k = np.isfinite(v) & (v > 0); k = np.where(k)[0][np.argsort(t[k])]; t, v, e = t[k], np.log10(v[k]), e[k] / v[k] / np.log(10); out = np.full((len(DAY), 2), np.nan)
    for i, d in enumerate(DAY - 7):
        j = np.searchsorted(t, d)
        if 0 < j < len(t) and t[j] - t[j - 1] <= 10: f = (d - t[j - 1]) / max(t[j] - t[j - 1], 1e-9); out[i] = v[j - 1] * (1 - f) + v[j] * f, np.hypot(e[j - 1] * (1 - f), e[j] * f)
    return out.T
WEEK, EWEEK = week(); HAS = np.isfinite(WEEK); ARM = np.where(PH == 'decay', .5, np.where(PH == 'rise', -.5, 0.)); LEG = ARM != 0
def z_(v, e): k = np.isfinite(v); return (v - v[k].mean()) / v[k].std(), e / v[k].std()
ZL, EL = z_(LIGHT, ELIGHT); ZW, EW = z_(WEEK, EWEEK); ZP, EP = [np.array(a) for a in zip(*[z_(PITCH[:, i], EPITCH[:, i]) for i in range(3)])]
def shared(v): a, b = v[(ARM < 0) & np.isfinite(v)], v[(ARM > 0) & np.isfinite(v)]; return (v >= max(a.min(), b.min())) & (v <= min(a.max(), b.max())) & LEG
CHOICE = {'main: half-power pitch': (0, False, None), 'quarter-power pitch': (1, False, None), 'three-quarter-power pitch': (2, False, None), 'both tracks may bend': (0, True, None), 'pointings within half a day': (0, False, NEAR)}

SO, SR, TAU = (0, .07, .14, .28, .5), (.05, .08, .12, .18, .27, .4, .6), (0, 5, 20); SET = np.array([(a, b, c) for a in SO for b in SR for c in TAU])
REF, SG = np.array([0, .1, .2, .3, .4, .5, .6, .75, .9, 1.1]), np.arange(-.6, 1.1001, .02)
_t = SG ** 2; _j = np.clip(np.searchsorted(REF ** 2, _t, 'right') - 1, 0, len(REF) - 2); _f = (_t - REF[_j] ** 2) / (REF[_j + 1] ** 2 - REF[_j] ** 2)
def mix(A): f = _f.reshape((-1,) + (1,) * (A.ndim - 2)); return A[:, _j] * (1 - f) + A[:, _j + 1] * f
def lse(a, ax=0): m = a.max(ax, keepdims=True); return m.squeeze(ax) + np.log(np.exp(a - m).sum(ax))
def logdet(A): return 2 * np.log(np.diagonal(np.linalg.cholesky(A), axis1=-2, axis2=-1)).sum(-1)
def settle(z, e, A):
    q = []
    for t in np.linspace(.02, 1.2, 60): v = t * t + e * e; b = np.linalg.lstsq(A / np.sqrt(v)[:, None], z / np.sqrt(v), rcond=None)[0]; q.append((-.5 * ((z - A @ b) ** 2 / v + np.log(v)).sum(), t, b))
    _, t, b = max(q, key=lambda x: x[0]); w = t * t / (t * t + e * e); return w * z + (1 - w) * (A @ b), np.sqrt(w) * e
class Track:
    def __init__(o, rows, z=None, ez=None, more=(), bend=False):
        r = o.r = np.where(rows)[0]; n = len(r); X, L, o.at = [np.ones(n)], [.01], {}; o.z = e = None
        if z is not None: o.z, e = settle(z[r], ez[r], np.array([np.ones(n)] + [v[r] for _, v in more]).T)
        if z is not None and bend: X.append(o.z ** 2); L.append(25.)
        for nm, v in more:
            o.at[nm] = len(X); X.append(v[r]); L.append(1.)
            if bend and nm == 'light': X.append(v[r] ** 2); L.append(25.)
        X, L = np.array(X).T, np.array(L); same = OBI[r][:, None] == OBI[r]; dt = np.abs(DAY[r][:, None] - DAY[r]); I = np.eye(n); ref = REF if z is not None else REF[:1]; e = np.zeros(n) if e is None else e
        C = np.array([a * a * same + b * b * (I if t == 0 else .8 * np.exp(-dt / t) * same + .2 * I) for a, b, t in SET])[:, None] + I * (EY[r] ** 2 + (ref[:, None] * e) ** 2)[None, :, None, :]
        W = np.linalg.inv(C); XW = X.T @ W; G = XW @ X + np.diag(L); Gi = np.linalg.inv(G); o.H = Gi @ XW; o.M = W - np.swapaxes(XW, -1, -2) @ o.H; o.ld = logdet(C) + logdet(G) - np.log(L).sum(); o.v = np.diagonal(Gi, axis1=-2, axis2=-1)
        if z is not None: o.Mz = o.M @ o.z; o.c = o.Mz @ o.z; o.Hz = o.H @ o.z
    def __call__(o, Y):
        if Y.shape[1] > 250: q = [o(Y[:, a:a + 250]) for a in range(0, Y.shape[1], 250)]; return dict(ev=np.concatenate([x['ev'] for x in q]), w=np.concatenate([x['w'] for x in q], 1), co={k: tuple(np.concatenate([x['co'][k][h] for x in q], 1) for h in (0, 1)) for k in q[0]['co']})
        y = Y[o.r]; K, R = o.M.shape[:2]; a = np.array([[np.einsum('ni,ni->i', y, o.M[k, j] @ y) for j in range(R)] for k in range(K)])
        if o.z is None: l = -.5 * (a[:, 0] + o.ld[:, :1]); co = {}
        else:
            S = SG[None, :, None]; ll = -.5 * (mix(a) - 2 * S * mix(o.Mz @ y) + S ** 2 * mix(o.c)[..., None] + mix(o.ld)[..., None] + S ** 2 + np.log(2 * np.pi)) + np.log(SG[1] - SG[0]); l = lse(ll, 1); w = np.exp(ll - l[:, None])
            def two(m, v): b = (w * m).sum(1); return b, np.sqrt(np.maximum((w * (v + m * m)).sum(1) - b * b, 1e-12))
            co = {'input': two(np.broadcast_to(S, w.shape), 1e-4 / 3)}
            for nm, c in o.at.items(): co[nm] = two(mix(o.H[:, :, c] @ y) - S * mix(o.Hz[:, :, c])[..., None], mix(o.v[:, :, c])[..., None])
        return dict(ev=(lse(l) - np.log(K)) / np.log(10), w=np.exp(l - lse(l)), co=co)
def cut(f, c):
    w, (m, s) = f['w'], f['co'][c]; out = []
    for q in (.5, .025, .975):
        lo, hi = (m - 6 * s).min(0), (m + 6 * s).max(0)
        for _ in range(36): x = (lo + hi) / 2; b = (w * ndtr((x - m) / s)).sum(0) < q; lo, hi = np.where(b, x, lo), np.where(b, hi, x)
        out.append((lo + hi) / 2)
    return np.array(out)
def scatter(f): v = f['w'].T @ np.column_stack([SET[:, 1] ** 2, SET[:, 0] ** 2]); return np.sqrt(v[:, 0]), np.sqrt(v[:, 1])
_T = {}
def tracks(c, drop=()):
    if (c, tuple(drop)) in _T: return _T[c, tuple(drop)]
    i, bend, near = CHOICE[c]; on = np.ones(len(DAY), bool) if near is None else near.copy(); on[list(drop)] = False; zp, ep, arm = ZP[i], EP[i], [('arm', ARM)]; sh = shared(PITCH[:, i])
    t = dict(L=Track(on, ZL, EL, bend=bend), P=Track(on, zp, ep, bend=bend), flat=Track(on), flatw=Track(on & HAS), Pw=Track(on & HAS, zp, ep, bend=bend), W=Track(on & HAS, ZW, EW, bend=bend), Lw=Track(on & HAS, ZL, EL, bend=bend),
             gapP=Track(on & LEG, zp, ep, arm, bend), gapPs=Track(on & sh, zp, ep, arm, bend), gapL=Track(on & LEG, ZL, EL, arm, bend), gapW=Track(on & LEG & HAS, ZW, EW, arm, bend), both=Track(on, zp, ep, [('light', ZL)], bend), both3=Track(on, zp, ep, [('light', ZL)] + arm, bend)); _T[c, tuple(drop)] = t; return t
def readings(c, Y, Y0=None, drop=()):
    t = tracks(c, drop); f = {k: t[k](Y) for k in t if k != 'both'}; f['both'] = t['both'](Y if Y0 is None else Y0); e = {k: f[k]['ev'] for k in ('L', 'P', 'flat', 'flatw', 'Pw', 'W', 'Lw')}
    return dict(B1=e['P'] - e['L'], B2=e['Pw'] - e['W'], B3=e['W'] - e['Lw'], L0=e['L'] - e['flat'], P0=e['P'] - e['flat'], W0=e['W'] - e['flatw'], **{k: cut(f[k], 'arm') for k in ('gapP', 'gapPs', 'gapL', 'gapW')}, light=cut(f['both'], 'light'), pitch=cut(f['both'], 'input'), light3=cut(f['both3'], 'light'), pitch3=cut(f['both3'], 'input'), sc={k: scatter(f[k]) for k in ('L', 'P', 'W')})

WORLD = ('light', 'pitch', 'light a week earlier', 'mix', 'pitch past the band', 'neither')
def pool():
    p = open(H + '/ah35_pitch.py').read(); Q = {'__file__': H + '/ah35_pitch.py', '__name__': 'x'}; exec(p, Q); g = np.random.default_rng(35); out = []; n, dt = 1 << 16, 1 / 32; f = np.fft.rfftfreq(n, dt)
    for i in range(2400):
        P, m = Q['shape'](Q['FAM'][i % 3], g), 10 ** g.uniform(0, np.log10(5)); p = P(np.maximum(f, 1e-9) / m) / m; p[0] = 0; q = np.fft.rfft(np.exp(np.fft.irfft(p, n) / dt / 2) - 1).real; row = []
        for top in (4, 16): k = (f >= 1 / 256) & (f <= top); u = np.concatenate([[0], np.cumsum((q[k][1:] + q[k][:-1]) / 2)]); row.append([np.interp(s * u[-1], u, np.log10(f[k])) for s in Q['SHARE']])
        out.append(row)
    np.savez(X_ + 'past_band.npz', seen=np.array(out)[:, 0], full=np.array(out)[:, 1])
def plant(world, c, seed, n):
    g = np.random.default_rng([seed, WORLD.index(world), list(CHOICE).index(c), 35]); i = CHOICE[c][0]; m = len(DAY); nz = lambda *s: g.normal(size=s); p, e = PITCH[:, i], EPITCH[:, i]
    b, a = np.polyfit(LIGHT, p, 1); own = max(np.var(p - a - b * LIGHT) - np.mean(e ** 2), .01); w = own / (own + e ** 2); pt = (w * p + (1 - w) * (a + b * LIGHT))[:, None] + (np.sqrt(w) * e)[:, None] * nz(m, n)
    if world == 'pitch past the band':
        D = np.load(X_ + 'past_band.npz'); s, f = D['seen'][:, i], D['full'][:, i]
        for j in range(m): k = np.argsort(np.abs(s - p[j]))[:60]; pt[j] += (f - s)[k][g.integers(60, size=n)]
    zp = (pt - p.mean()) / p.std(); zl = ZL[:, None] + EL[:, None] * nz(m, n); b, a = np.polyfit(ZL[HAS], ZW[HAS], 1); zw = np.where(HAS[:, None], np.nan_to_num(ZW)[:, None] + np.nan_to_num(EW)[:, None] * nz(m, n), a + b * ZL[:, None] + np.std(ZW[HAS] - a - b * ZL[HAS]) * nz(m, n))
    k = g.uniform(.2, .5, n) * (world != 'neither'); q = {'mix': g.uniform(.2, .8, n)}.get(world, np.full(n, float(world == 'light'))); own_ = 1 + .15 * nz(OBI.max() + 1, n)[OBI]; T = zw if world == 'light a week earlier' else q * zl + (1 - q) * zp
    so, sr, t = g.uniform(.03, .2, n), g.uniform(.06, .2, n), g.integers(6, size=n); same = OBI[:, None] == OBI; dt = np.abs(DAY[:, None] - DAY); R = np.empty((m, n))
    for j, d in enumerate((1, 2, 4, 8, 16, 32)): h = t == j; R[:, h] = np.linalg.cholesky(np.exp(-dt / d) * same + 1e-9 * np.eye(m)) @ nz(m, h.sum())
    heavy = np.where(g.random(n) < .5, 1., np.sqrt(2 / np.maximum(g.chisquare(4, (m, n)), .05))); R = sr * heavy * (np.sqrt(.7) * R + np.sqrt(.3) * nz(m, n)); gap = np.where(g.random(n) < .5, 0, g.uniform(-.25, .25, n))
    y0 = k * own_ * T + so * nz(OBI.max() + 1, n)[OBI] + R + EY[:, None] * nz(m, n); return y0 + gap * ARM[:, None], y0, dict(gap=gap, light=k * q, pitch=k * (1 - q))
def cell(a): c, w, s = a; Y, Y0, t = plant(w, c, s, N); return a, readings(c, Y, Y0), t
def run(seeds):
    with ProcessPoolExecutor(CPU) as p: return {a: (r, t) for a, r, t in p.map(cell, [(c, w, s) for c in CHOICE for w in WORLD for s in seeds])}

def tighter(r, C):
    up1, dn1 = (r['B1'] > C['b1_hi']) & (r['B1'] >= C['b1_lo']), (r['B1'] < C['b1_lo']) & (r['B1'] <= C['b1_hi']); up2 = (r['B2'] > C['b2_hi']) & (r['B2'] >= C['b2_lo']); return np.where(up1 & up2 & (r['P0'] > C['p0']), 'CLOCK TIGHTER', np.where(dn1 & (r['L0'] > C['l0']), 'LIGHT TIGHTER', 'CANNOT_TELL'))
def out(q, w): return q[0], q[0] - w * (q[0] - q[1]), q[0] + w * (q[2] - q[0])
def loop(q, w): m, lo, hi = out(q, w); return np.where((lo > 0) | (hi < 0), 'OPEN', np.where((lo >= -.1) & (hi <= .1), 'CLOSED', 'CANNOT_TELL'))
def loopP(r, W):
    a, b = loop(r['gapP'], W['gapP']), loop(r['gapPs'], W['gapPs']); same = np.sign(r['gapP'][0]) == np.sign(r['gapPs'][0]); return np.where((a == 'OPEN') & (b == 'OPEN') & same, 'OPEN', np.where((a == 'CLOSED') & (b != 'OPEN'), 'CLOSED', 'CANNOT_TELL'))
READ = {'gapP': ('gap', ('pitch', 'pitch past the band')), 'gapPs': ('gap', ('pitch', 'pitch past the band')), 'gapL': ('gap', ('light',)), 'gapW': ('gap', ('light a week earlier',)), 'light': ('light', WORLD[:2] + WORLD[3:4]), 'pitch': ('pitch', WORLD[:2] + WORLD[3:4]), 'light3': ('light', WORLD[:2] + WORLD[3:4]), 'pitch3': ('pitch', WORLD[:2] + WORLD[3:4])}
THREE = ('main: half-power pitch', 'both tracks may bend', 'pointings within half a day'); WHO = {k: THREE if k in ('gapL', 'gapW') else THREE[:1] if k in ('light3', 'pitch3') else tuple(CHOICE) for k in READ}
WHAT = {'gapP': 'gap at the same pitch, all days', 'gapPs': 'gap at the same pitch, shared range', 'gapL': 'gap at the same light, all days', 'gapW': 'gap at the same light a week earlier', 'light': 'light at fixed pitch', 'pitch': 'pitch at fixed light', 'light3': 'light at fixed pitch and arm', 'pitch3': 'pitch at fixed light and arm'}
def matters(q, w): m, lo, hi = out(q, w); return (lo > 0) | (hi < 0)
def hits(r, t, k, w): m, lo, hi = out(r[k], w); v = t[READ[k][0]]; return (lo <= v) & (v <= hi)
def later(r, C): return np.where((r['B3'] > C['b3_hi']) & (r['B3'] >= C['b3_lo']) & (r['W0'] > C['w0']), 'WEEK-EARLIER LIGHT TIGHTER', np.where((r['B3'] < C['b3_lo']) & (r['B3'] <= C['b3_hi']) & (r['L0'] > C['l0']), 'LIGHT NOW TIGHTER', 'CANNOT_TELL'))
def rates(R, S, seeds, say=print):
    v = {}
    for c in CHOICE:
        al = lambda f, w, pick=None: np.concatenate([f(R[c, w, s][0])[slice(None) if pick is None else pick(R[c, w, s][1])] for s in seeds]); tr, lo, la = (lambda r: tighter(r, S['cut'][c])), (lambda r: loopP(r, S['wide'])), (lambda r: later(r, S['cut'][c]))
        say('  %-27s %s' % (c, ' | '.join('%s: %s' % (w, ' / '.join('%.3f' % (al(tr, w) == k).mean() for k in ('CLOCK TIGHTER', 'LIGHT TIGHTER', 'CANNOT_TELL'))) for w in WORLD)))
        v[c] = {'CLOCK TIGHTER': (al(tr, 'pitch') == 'CLOCK TIGHTER').mean(), 'LIGHT TIGHTER': (al(tr, 'light') == 'LIGHT TIGHTER').mean(), 'OPEN': (al(lo, 'light') == 'OPEN').mean(), 'CLOSED': (al(lo, 'pitch', lambda t: t['gap'] == 0) == 'CLOSED').mean(), 'WEEK-EARLIER LIGHT TIGHTER': (al(la, 'light a week earlier') == 'WEEK-EARLIER LIGHT TIGHTER').mean(), 'LIGHT NOW TIGHTER': (al(la, 'light') == 'LIGHT NOW TIGHTER').mean(), 'PITCH MATTERS AT FIXED LIGHT': al(lambda r: matters(r['pitch'], S['wide']['pitch']), 'pitch').mean(), 'LIGHT MATTERS AT FIXED PITCH': al(lambda r: matters(r['light'], S['wide']['light']), 'light').mean()}
        say('     right call where it is true: %s | wrongly OPEN on the pitch: %.3f' % (', '.join('%s %.2f' % (k, x) for k, x in v[c].items()), (al(lo, 'pitch', lambda t: t['gap'] == 0) == 'OPEN').mean()))
    return v
LAB = lambda c, w: '%s, radio follows: %s' % (c, w)
if __name__ == '__main__':
    if mode == 'practice':
        assert not os.path.exists(H + '/AH35_RULE_5.sha256') or 'again' in sys.argv, 'sealed: practice is over'
        if not os.path.exists(X_ + 'past_band.npz'): pool()
        seeds = (21, 22); R = run(seeds); S = dict(cut={}, wide={}); al = lambda c, w, k: np.concatenate([R[c, w, s][0][k] for s in seeds])
        for c in CHOICE: S['cut'][c] = dict(b1_hi=float(np.quantile(al(c, 'light', 'B1'), .98)), b1_lo=float(np.quantile(al(c, 'pitch', 'B1'), .02)), b2_hi=float(np.quantile(al(c, 'light a week earlier', 'B2'), .98)), b2_lo=float(np.quantile(al(c, 'pitch', 'B2'), .02)), l0=float(np.quantile(al(c, 'neither', 'L0'), .98)), p0=float(np.quantile(al(c, 'neither', 'P0'), .98)), w0=float(np.quantile(al(c, 'neither', 'W0'), .98)), b3_hi=float(np.quantile(al(c, 'light', 'B3'), .98)), b3_lo=float(np.quantile(al(c, 'light a week earlier', 'B3'), .02)))
        for k, (nm, ws) in READ.items():
            row = []; S['wide'][k] = None
            for w in (1, 1.5, 2, 3, 4):
                h = [(int(x.sum()), len(x)) for c in WHO[k] for q in ws for s in seeds for x in [hits(*R[c, q, s], k, w)]]; row.append('x%g %.3f' % (w, min(a / b for a, b in h)))
                if all(COV['verdict'](a, b, .95) == 'PASS' for a, b in h): S['wide'][k] = w; break
            print('%-37s lowest practice coverage by widening: %s -> %s' % (WHAT[k], ', '.join(row), S['wide'][k] or 'NONE PASSES'))
        print('cut-offs, log10 evidence:'); [print('  %-27s clock over light: above %+.2f for CLOCK, below %+.2f for LIGHT | clock over light a week earlier: above %+.2f, below %+.2f | over no track: light %+.2f, clock %+.2f' % (c, *[v[k] for k in ('b1_hi', 'b1_lo', 'b2_hi', 'b2_lo', 'l0', 'p0')])) for c, v in S['cut'].items()]
        T = {**S, 'wide': {k: v or 4 for k, v in S['wide'].items()}}; print('calls by world, CLOCK / LIGHT / CANNOT_TELL:'); v = rates(R, T, seeds); S['vote'] = {k: [c for c in CHOICE if v[c][k] >= .5] for k in v['main: half-power pitch']}; [print('  votes on %-27s %s' % (k + ':', '; '.join(x) or 'NONE, so this call cannot be made')) for k, x in S['vote'].items()]; json.dump(S, open(SELF[1], 'w'), indent=1)
    if mode != 'practice': S = json.load(open(SELF[1])); T = {**S, 'wide': {k: v or 4 for k, v in S['wide'].items()}}
    WRONG = {'ah35-clock-tighter': (tuple(CHOICE), ('light', 'light a week earlier', 'neither'), lambda r, c: tighter(r, S['cut'][c]) == 'CLOCK TIGHTER'), 'ah35-light-tighter': (tuple(CHOICE), ('pitch', 'neither'), lambda r, c: tighter(r, S['cut'][c]) == 'LIGHT TIGHTER'),
             'ah35-week-earlier-tighter': (THREE, ('light', 'neither'), lambda r, c: later(r, S['cut'][c]) == 'WEEK-EARLIER LIGHT TIGHTER'), 'ah35-light-now-tighter': (THREE, ('light a week earlier', 'neither'), lambda r, c: later(r, S['cut'][c]) == 'LIGHT NOW TIGHTER')}
    if mode == 'cover':
        OUT = 'ah35_cover_out.txt'
        for k, (_, ws) in READ.items():
            if S['wide'][k]: COV['plan']('ah35-' + k, SELF, [(LAB(c, w), s) for c in WHO[k] for w in ws for s in (3, 4)], OUT)
        for k, (cs, ws, _) in WRONG.items(): COV['plan'](k, SELF, [(LAB(c, w), s) for c in cs for w in ws for s in (3, 4)], OUT)
        R = run((3, 4))
        for k, (nm, ws) in READ.items():
            if not S['wide'][k]: print('%-37s no widening passed practice: not scored' % WHAT[k]); continue
            low = []
            for c in WHO[k]:
                for w in ws:
                    for s in (3, 4):
                        r, t = R[c, w, s]; h = hits(r, t, k, S['wide'][k]); COV['record']('ah35-' + k, SELF, .95, LAB(c, w), int(h.sum()), len(h), s, OUT); low.append((h.mean(), LAB(c, w), s)); b = np.abs(t[nm]) < 1e-9
                        for a, q in (('truth 0', b), ('truth not 0', ~b)):
                            if q.sum() >= 40 and COV['wilson'](int(h[q].sum()), int(q.sum()))[1] < .90: COV['record']('ah35-' + k, SELF, .95, LAB(c, w) + ', ' + a, int(h[q].sum()), int(q.sum()), s, OUT, cell=a); low.append((h[q].mean(), LAB(c, w) + ', ' + a, s))
            print('%-37s widening x%g | lowest coverage %.3f (%s, seed %d) | %s' % (WHAT[k], S['wide'][k], *min(low), COV['standing']('ah35-' + k, SELF)))
        for k, (cs, ws, f) in WRONG.items():
            low = []
            for c in cs:
                for w in ws:
                    for s in (3, 4): h = ~f(R[c, w, s][0], c); COV['record'](k, SELF, .975, LAB(c, w), int(h.sum()), len(h), s, OUT); low.append((h.mean(), LAB(c, w), s))
            print('%-37s wrong at most %.3f of the time (%s, seed %d) | %s' % (k, 1 - min(low)[0], *min(low)[1:], COV['standing'](k, SELF)))
        print('calls by world, CLOCK / LIGHT / CANNOT_TELL, fresh plants:'); rates(R, T, (3, 4))
    if mode == 'shuffle':
        y = radio(); g = np.random.default_rng(2); Y = np.array([y[g.permutation(len(y))] for _ in range(N)]).T
        for c in CHOICE: r = readings(c, Y); a, b, l = tighter(r, S['cut'][c]), loopP(r, T['wide']), later(r, S['cut'][c]); print('%-27s days shuffled: CLOCK %.3f, LIGHT %.3f, neither %.3f | loop on the pitch OPEN %.3f, CLOSED %.3f | pitch matters %.3f, light matters %.3f' % (c, *[(a == k).mean() for k in ('CLOCK TIGHTER', 'LIGHT TIGHTER', 'CANNOT_TELL')], (b == 'OPEN').mean(), (b == 'CLOSED').mean(), matters(r['pitch'], T['wide']['pitch']).mean(), matters(r['light'], T['wide']['light']).mean()))
    if mode == 'read':
        Y = radio()[:, None]; st = {k: COV['standing']('ah35-' + k, SELF)[0] for k in READ}; ok = {k: COV['standing'](k, SELF)[0] for k in WRONG}; dex = lambda q, k: ('x%.2f [x%.2f, x%.2f]' % tuple(10 ** v[0] for v in out(q, T['wide'][k]))) if st[k] else 'x%.2f, interval not proven' % 10 ** q[0][0]
        num = lambda q, k: ('%+.2f [%+.2f, %+.2f]' % tuple(v[0] for v in out(q, T['wide'][k]))) if st[k] else '%+.2f, interval not proven' % q[0][0]
        print('days with radio, light and a readable pitch: %d (%d rising, %d falling, %d neither) | with a light reading a week earlier: %d (%d rising, %d falling)' % (len(DAY), (ARM < 0).sum(), (ARM > 0).sum(), (ARM == 0).sum(), HAS.sum(), (HAS & (ARM < 0)).sum(), (HAS & (ARM > 0)).sum())); up = PITCH[:, 0] > np.log10(1.05); print('days run off the 4 Hz band (half-power pitch above 1.05 Hz): %d rising, %d falling' % ((up & (ARM < 0)).sum(), (up & (ARM > 0)).sum()))
        def show(drop=(), say=print):
            C = {}
            for c in CHOICE:
                r = readings(c, Y, drop=drop); a, l, b = tighter(r, S['cut'][c])[0], later(r, S['cut'][c])[0], loopP(r, T['wide'])[0]; C[c] = (r, a, l, b, bool(matters(r['pitch'], T['wide']['pitch'])[0]), bool(matters(r['light'], T['wide']['light'])[0]))
                say('  %-27s log10 evidence, clock over light %+.1f, clock over light a week earlier %+.1f, week-earlier light over light now %+.1f | %s; %s' % (c, r['B1'][0], r['B2'][0], r['B3'][0], a, l)); i = CHOICE[c][0]; on = np.ones(len(DAY), bool) if CHOICE[c][2] is None else CHOICE[c][2]; sh = shared(PITCH[:, i]) & on; n = lambda k: '%d rising, %d falling' % ((k & (ARM < 0)).sum(), (k & (ARM > 0)).sum())
                say('     falling over rising at the same pitch: all days (%s) %s; shared range (%s) %s | loop on the pitch: %s%s' % (n(on), dex(r['gapP'], 'gapP'), n(sh), dex(r['gapPs'], 'gapPs'), b, '' if b != 'OPEN' else ', falling days ' + ('brighter' if r['gapP'][0][0] > 0 else 'fainter'))); say('     both at once, change in log radio per one spread of the input: light at fixed pitch %s; pitch at fixed light %s' % (num(r['light'], 'light'), num(r['pitch'], 'pitch')))
            return C
        def final(C, j, k): v = S['vote'][k]; return C['main: half-power pitch'][j] == k and bool(v) and all(C[c][j] == k for c in v)
        def close(C): return next((k for k in ('CLOCK TIGHTER', 'LIGHT TIGHTER') if final(C, 1, k) and ok['ah35-clock-tighter' if k[0] == 'C' else 'ah35-light-tighter']), 'CANNOT_TELL'), next((k for k in ('WEEK-EARLIER LIGHT TIGHTER', 'LIGHT NOW TIGHTER') if final(C, 2, k) and ok['ah35-week-earlier-tighter' if k[0] == 'W' else 'ah35-light-now-tighter']), 'CANNOT_TELL'), next((k for k in ('OPEN', 'CLOSED') if final(C, 3, k) and st['gapP'] and st['gapPs']), 'CANNOT_TELL'), *[('MATTERS' if S['vote'][k] and all(C[c][j] for c in S['vote'][k]) and st[q] else 'CANNOT_TELL') for j, k, q in ((4, 'PITCH MATTERS AT FIXED LIGHT', 'pitch'), (5, 'LIGHT MATTERS AT FIXED PITCH', 'light'))]
        C = show(); m = C['main: half-power pitch'][0]; f = lambda k: 'x%.2f within an outburst, x%.2f from outburst to outburst' % tuple(10 ** v[0] for v in m['sc'][k]); print('scatter of the radio about each track, main choice: about the light %s | about the pitch %s | about the light a week earlier %s' % (f('L'), f('P'), f('W')))
        y = Y[:, 0]; hand = lambda z, k: np.std(y[k] - np.polyval(np.polyfit(z[k], y[k], 1), z[k]), ddof=2); print('the same by hand, one straight line and no offsets: about the light x%.2f, about the pitch x%.2f, about nothing x%.2f | correlation with the light %.2f, with the pitch %.2f' % (10 ** hand(LIGHT, HAS | True), 10 ** hand(PITCH[:, 0], HAS | True), 10 ** np.std(y, ddof=1), np.corrcoef(LIGHT, y)[0, 1], np.corrcoef(PITCH[:, 0], y)[0, 1]))
        for k, z in (('gapL', LIGHT), ('gapW', WEEK)): sh = shared(z); n = ((sh & (ARM < 0)).sum(), (sh & (ARM > 0)).sum()); print('%s: %s | shared range holds %d rising and %d falling: %s' % (WHAT[k], dex(m[k], k), *n, loop(m[k], T['wide'][k])[0] if min(n) >= 5 and st[k] else 'CANNOT_TELL, too few to share a range'));
        print('with an arm term too: %s %s; %s %s' % (WHAT['light3'], num(m['light3'], 'light3'), WHAT['pitch3'], num(m['pitch3'], 'pitch3'))); a = close(C); print('CALLS (after a changed gate): tracks %s | rival %s | loop on the pitch %s | pitch at fixed light %s | light at fixed pitch %s' % a)
        off = []
        for nm, z in (('light', ZL), ('pitch', ZP[0])): b = np.polyfit(z, y, 1); d = y - np.polyval(b, z); d -= np.median(d); w = 1.4826 * np.median(np.abs(d)); q = np.where(np.abs(d) > 3 * w)[0]; off += list(q); print('more than 3 widths off the %s track, kept above: %s' % (nm, ', '.join('%s (%s, x%.2f)' % (NAME[i], PH[i], 10 ** d[i]) for i in q) or 'none'))
        if off: D = show(sorted(set(off)), say=lambda x: None); print('without those %d days: tracks %s | rival %s | loop on the pitch %s | pitch at fixed light %s | light at fixed pitch %s' % (len(set(off)), *close(D)))
        print('radio upper limits, kept apart: %d' % len(T33['LIM'])); print('intervals:', '; '.join('%s %s' % (WHAT[k], 'proven' if v else 'NOT proven') for k, v in st.items()), '| calls:', '; '.join('%s %s' % (k, 'proven' if v else 'NOT proven') for k, v in ok.items()))
