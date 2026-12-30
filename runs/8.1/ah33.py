# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

None
import hashlib, os, re, sys, tarfile
import numpy as np
from scipy.stats import t as tdist
H = os.path.dirname(os.path.abspath(__file__)); C = {'__file__': H + '/h2/coverage.py', '__name__': 'x'}; exec(open(H + '/h2/coverage.py').read(), C)
for n in ('/AH33_RULE', '/AH33_RULE_2'): assert hashlib.sha256(open(H + n + '.md', 'rb').read()).hexdigest() in open(H + n + '.sha256').read(), 'rule does not match its seal'
SELF = [H + '/ah33.py', H + '/raw/ah33/1211.1600.src']

OB = [(50000, '1997 long hard state'), (51000, '1998/99'), (52000, '2002/03'), (53000, '2004/05'), (54000, '2006/07'), (54460, '2008'), (55000, '2009'), (55200, '2010/11'), (56000, '2012')]
RISE = [(52368, 52383), (53039, 53084), (54044, 54136), (55217, 55293)]; DECAY = [(51221, 51437), (52784, 52785), (53481, 53503), (54251, 54263), (55605, 55814)]
def num(s):
    s = s.strip().replace('--', '-')
    if '<' in s: return None
    m = re.match(r'\(?\s*([\d.]+)\s*\$\\pm\$\s*([\d.]+)\s*\)?(?:\s*\$\\times\$\s*10\$\^\{(-?\d+)\}\$)?', s); return None if not m else (float(m[1]) * 10 ** int(m[3] or 0), float(m[2]) * 10 ** int(m[3] or 0))
def table():
    s = tarfile.open(SELF[1]).extractfile('correl07_v3.tex').read().decode('latin-1'); R, lim = [], []
    for l in s.split('\n'):
        l = re.sub(r'(?<!\\)%.*', '', l)
        if not re.match(r'\s*(1997|1999|20\d\d) [A-Z]', l): continue
        c = [x.strip() for x in l.split('&')]; day = float(re.search(r'\d{5}(\.\d+)?', c[1]).group())
        if 'multicolumn' in l: lim.append((c[0], day, 'both bands ' + re.search(r'<\$ ([\d.]+)', l).group(1), num(c[4])[0])); continue
        lo, hi, x = num(c[2]), num(c[3]), num(c[5]); ob = [n for d, n in OB if day >= d][-1]; ph = 'rise' if any(a <= day <= b + 1 for a, b in RISE) else 'decay' if any(a <= day <= b + 1 for a, b in DECAY) else 'reflare' if 54276 <= day <= 54432 else 'no full outburst'
        if '<' in c[3]: lim.append((c[0], day, c[3], x[0]))
        R.append(dict(date=c[0], day=day, lo=lo, hi=hi, x=x, ob=ob, ph=ph))
    return R, lim
def ols(x, y): x, y = x - x.mean(-1, keepdims=True), y - y.mean(-1, keepdims=True); sxy = (x * y).sum(-1); return sxy / (x * x).sum(-1), (y * y).sum(-1) / sxy
def ts(x, y): i, j = np.triu_indices(len(x), 1); d = x[j] - x[i]; k = np.abs(d) > .02; b = np.median((y[..., j] - y[..., i])[..., k] / d[k], axis=-1); return b, b

def jack(x, y, g, f=ols):
    est = np.log(np.array(f(x, y))); U = np.unique(g); L = np.log(np.array([f(x[g != u], y[..., g != u]) for u in U])); G = len(U); se = np.sqrt((G - 1) / G * ((L - est) ** 2).sum(0)); w = tdist.ppf(.975, 1 / ((np.array([(g == u).mean() for u in U]) ** 2).sum()) - 2) * se; return np.exp(est), np.exp(est - w), np.exp(est + w)
R, LIM = table(); use = [r for r in R if r['hi'] and r['x']]; X = np.log10([r['x'][0] for r in use]); Y = np.log10([r['hi'][0] for r in use]); O = np.array([r['ob'] for r in use])
if 'cover' in sys.argv:
    for b, so, sr in ((1., .1, .1), (.6, .1, .1), (.6, .15, .08), (1., .15, .08)):
        for seed in (7, 8):
            g = np.random.default_rng(seed); n = 1000; y = np.empty((n, len(X))); rho = .7; off = {u: so * g.normal(size=n) for u in np.unique(O)}; e = None
            for i in range(len(X)): z = g.normal(size=n); e = sr * z if i == 0 or O[i] != O[i - 1] else rho * e + sr * np.sqrt(1 - rho ** 2) * z; y[:, i] = b * X[i] + off[O[i]] + e
            _, a, c = jack(X, y, O); _, a2, c2 = jack(X, y, O, ts); lo, hi = np.vstack([a, a2[:1]]), np.vstack([c, c2[:1]]); true = (b, b + (so ** 2 + sr ** 2) / (b * X.var()), b)
            for j, nm in enumerate(('radio given X-ray', 'turned over', 'Theil-Sen')): k = int(((lo[j] <= true[j]) & (true[j] <= hi[j])).sum()); print('coverage, %s, true %.3f, outburst offset %.2f, row scatter %.2f, seed %d: %.3f %s' % (nm, true[j], so, sr, seed, k / n, C['record']('ah33-slope', SELF, .95, '%s, true %.2f, 9 outbursts, offset %.2f row %.2f' % (nm, b, so, sr), k, n, seed, 'ah33_cover_out.txt')))
    sys.exit()
ok = C['proven']('ah33-slope', SELF); fmt = lambda e, l, h: '%.3f %s' % (e, '[%.3f, %.3f]' % (l, h) if ok else 'interval not proven')
def show(tag, x, y, g, f=ols):
    e, l, h = jack(x, y, g, f); v = 'BELOW' if (h < 1).all() else 'ABOVE' if (l > 1).all() else 'CONSISTENT' if ((l <= 1) & (h >= 1) & (l >= .8) & (h <= 1.2)).all() else 'CANNOT_TELL'
    print('%-44s rows %d, outbursts %d | radio given X-ray %s | turned over %s -> %s' % (tag, len(x), len(np.unique(g)), fmt(e[0], l[0], h[0]), fmt(e[1], l[1], h[1]), v if ok else 'no call')); return e, v
if __name__ == '__main__':
    print('rows read %d, both lights detected at 8.6/9 GHz %d, at 4.8/5.5 GHz %d | upper-limit rows kept apart %d' % (len(R) + sum('both' in l[2] for l in LIM), len(use), sum(bool(r['lo'] and r['x']) for r in R), len(LIM))); print('X-ray flux spans a factor of %.0f, radio %.0f' % (10 ** np.ptp(X), 10 ** np.ptp(Y)))
    e, v = show('MAIN, 8.6/9 GHz', X, Y, O); b = e[0]; res = Y - b * X; res -= np.median(res); s = 1.4826 * np.median(np.abs(res)); far = np.abs(res) > 3 * s
    lo = [r for r in R if r['lo'] and r['x']]; V = [v, show('other band, 4.8/5.5 GHz', np.log10([r['x'][0] for r in lo]), np.log10([r['lo'][0] for r in lo]), np.array([r['ob'] for r in lo]))[1]]
    k = np.ones(len(X), bool); q = np.argsort(X); k[[q[0], q[1], q[-1], q[-2]]] = False; V += [show('two faintest, two brightest out', X[k], Y[k], O[k])[1], show('Theil-Sen (one slope, no turning over)', X, Y, O, ts)[1]]
    print('CALL:', (V[0] if len(set(V)) == 1 else 'CANNOT_TELL (choices disagree: %s)' % V) if ok else 'none, coverage not proven')
    show('without the %d off-track rows' % far.sum(), X[~far], Y[~far], O[~far]); print('robust width of the track %.3f in the log (x%.2f)' % (s, 10 ** s)); print('OFF THE TRACK, kept:')
    for r, d, f in zip(use, res, far):
        if f: print('  %-13s %-9s %-16s X-ray %8.3f  radio %5.2f | radio x%.2f of the track' % (r['date'], r['ob'], r['ph'], r['x'][0], r['hi'][0], 10 ** d))
    print('BY OUTBURST, middle offset from the track:')
    for u in dict.fromkeys(O): m = O == u; print('  %-22s rows %2d | radio x%.2f' % (u, m.sum(), 10 ** np.median(res[m])), '| own slope %.2f' % ols(X[m], Y[m])[0] if m.sum() > 4 and np.ptp(X[m]) > .5 else '')
    big = [np.mean(res[O == u]) for u in np.unique(O) if (O == u).sum() > 2]; print('  spread of the outburst offsets, 3+ rows each: %.3f in the log' % np.std(big, ddof=1))
    P = np.array([r['ph'] for r in use])
    for u in ('rise', 'decay', 'reflare', 'no full outburst'): m = P == u; print('  %-22s rows %2d | radio x%.2f | own slope %.2f | X-ray %.3f to %.1f' % (u, m.sum(), 10 ** np.median(res[m]), ols(X[m], Y[m])[0], 10 ** X[m].min(), 10 ** X[m].max()))
    ov = (X > max(X[P == 'rise'].min(), X[P == 'decay'].min())) & (X < min(X[P == 'rise'].max(), X[P == 'decay'].max())); print('  same X-ray range only: rise x%.2f (%d rows), decay x%.2f (%d rows)' % (10 ** np.median(res[ov & (P == 'rise')]), (ov & (P == 'rise')).sum(), 10 ** np.median(res[ov & (P == 'decay')]), (ov & (P == 'decay')).sum()))
    print('UPPER LIMITS, kept apart:'); a = np.median(Y - b * X)
    for d, day, l, x in LIM: print('  %-13s X-ray %.4f | radio %s mJy | track says %.3f' % (d, x, re.sub(r'\s+', ' ', l), 10 ** (a + b * np.log10(x))))
