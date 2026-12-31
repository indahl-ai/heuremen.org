# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

""
import sys, warnings, numpy as np
from scipy.optimize import curve_fit
warnings.filterwarnings('ignore'); P = {}
for l in open(sys.argv[1]):
    if l[0] != '#': q = l.rstrip('\n').split('\t'); P.setdefault(tuple(q[:3]), []).append((float(q[3]), float(q[4]), q[5]))
G, XT, U4, SW = 'GX 339-4', 'XTE J1550-564', '4U 1543-47', 'Swift J1910.2-0546'

def raw(o, b, band):
    r = P[o, b, band]; t, v = np.array([z[:2] for z in r]).T; zero = {G: 13.62, SW: 15}.get(o, 14)
    if r[0][2] == 'mag': v = 10**(-.4*(v-zero))*(3.5 if o == G else 1)
    k = np.argsort(t, kind='stable'); return np.array([t[k], v[k]])
def nights(o, b, band):
    t, v = raw(o, b, band); d = np.floor(t); u = np.unique(d)
    return np.array([[k+.5 if o == G else t[d == k].mean() for k in u], [np.median(v[d == k]) for k in u]])
def cut(S, a, b): return S[:, (S[0] >= a) & (S[0] < b)]
def three(v): return np.convolve(np.pad(v, 1, 'edge'), np.ones(3)/3, 'valid')
def rng(z): return '%.1f [%.1f %.1f]' % tuple(np.percentile(z, [50, 16, 84]))
def match(t, f, T, X, S, sign, need, share=0):
    r = np.full(len(S), -1.)
    for i, s in enumerate(sign*S):
        a = (t+s >= T[0]) & (t+s <= T[-1]); b = (T-s >= t[0]) & (T-s <= t[-1]); q = []
        if a.sum() >= max(need, share*len(t)): q.append(np.corrcoef(f[a], np.interp(t[a]+s, T, X))[0, 1])
        if b.sum() >= max(need, share*len(T)): q.append(np.corrcoef(X[b], np.interp(T[b]-s, t, f))[0, 1])
        if q: r[i] = np.mean(q)
    i = a = b = np.nanargmax(r)
    while a > 0 and r[a-1] > .8*r[i]: a -= 1
    while b < len(S)-1 and r[b+1] > .8*r[i]: b += 1
    return np.sum(S[a:b+1]*r[a:b+1])/np.sum(r[a:b+1]), S[i], r[i]

def halves(S, low, a, b):
    t, v = S; m = three(v); i = np.where((t >= a) & (t <= b))[0]; p = i[m[i].argmax()]
    lo = np.sort(v[(t >= low) & (t <= t[p])])[:3].mean(); s = (lo+m[p])/2
    u = np.where((t < t[p]) & (t >= low) & (v < s))[0]; d = np.where((t > t[p]) & (v < s))[0]
    return (t[u[-1]], t[u[-1]+1]), t[p], (t[d[0]-1], t[d[0]])
def one():
    print('1. THE WAY BACK, BY DATES. Each halfway day is a pair: the last reading before it and the first after it. So each wait is a least and a most, a gap between readings and not an error.')
    for name, o, b, bands, wx, wl in (
        ('GX 339-4, 2003', G, '2002-03', 'HV', (52700, 52720, 52760), (52718, 52740, 52800)), ('GX 339-4, 2005', G, '2004-05', 'HV', (53450, 53465, 53490), (53458, 53476, 53530)),
        ('GX 339-4, 2007, first X-ray flare', G, '2006-07', 'HV', (54217, 54230, 54260), (54224, 54240, 54300)), ('GX 339-4, 2007, second X-ray flare', G, '2006-07', 'HV', (54261, 54290, 54345), (54224, 54300, 54375)),
        ('GX 339-4, 2011', G, '2010-11', 'HV', (55587, 55590, 55625), (55588, 55606, 55650)), ('XTE J1550-564, 2000', XT, '2000', 'HV', (51668, 51670, 51690), (51676, 51687, 51715)), ('4U 1543-47, 2002', U4, '2002', 'JK', (52468, 52473, 52490), (52470, 52480, 52500))):
        x = halves(raw(o, b, 'X-hot-gas'), *wx); say = lambda m: 'halfway up %.1f to %.1f, top %.1f, halfway down %.1f to %.1f' % (*m[0], m[1], *m[2])
        print('  %s\n    X-rays: %s' % (name, say(x)))
        for f in bands:
            m = halves(nights(o, b, f), *wl); late = lambda i: '%.1f to %.1f' % (m[i][0]-x[i][1], m[i][1]-x[i][0])
            print('    %s: %s%s\n       light late by: halfway up %s, top %.1f, halfway down %s' % (f, say(m), ' (NO NIGHTS IN BETWEEN: the down wait says nothing)' if m[2][1]-m[2][0] > 30 else '', late(0), m[1]-x[1], late(2)))

def fade(t, f, top):
    h = lambda x, A, k, B, m, s, c: A*np.exp(-(x-t[0])/k)+B*np.exp(-.5*((x-m)/s)**2)+c
    p = curve_fit(h, t, f, p0=(f[:3].mean(), 40, f.max(), top, 8, max(f.min(), 0)), bounds=([0, 3, 0, t[0], 1, 0], [50*f.max(), 2000, 10*f.max(), t[-1], 60, f.max()]), maxfev=20000)[0]
    return p[0]*np.exp(-(t-t[0])/p[1])
def highest(t, f, start): m = np.where(t >= start, three(f), -1); return t[m.argmax()], m.max()
def two():
    print('\n2. THE WAY BACK, BY MATCHING, fade taken off. Days the light runs late. Made-up returns are 20 each, with noise of .04 of the top.\n   WHOLE: the light is a copy of the X-rays, so late.  FALL KEPT: the return comes so late, then holds until the light\'s own real fall.  RETURN KEPT: the real return, then a fall so late.')
    g = np.random.default_rng(6)
    for name, o, b, bands, w0, w1, lo, xlo, xhi in (('GX 339-4, 2003', G, '2002-03', 'HV', 52650, 53000, 52740, 52720, 9e9), ('GX 339-4, 2005', G, '2004-05', 'HV', 53400, 53550, 53480, 53465, 9e9), ('GX 339-4, 2007 (the authors give no wait)', G, '2006-07', 'HV', 54200, 54450, 54245, 54230, 54260),
        ('GX 339-4, 2011', G, '2010-11', 'HV', 55550, 55800, 55600, 55590, 9e9), ('XTE J1550-564, 2000', XT, '2000', 'HV', 51666, 51786, 51687, 51670, 9e9), ('4U 1543-47, 2002', U4, '2002', 'JK', 52465, 52565, 52480, 52470, 9e9)):
        T, X = cut(raw(o, b, 'X-hot-gas'), w0, w1); k = (T >= xlo) & (T <= xhi); xt, xv = highest(T[k], X[k], 0); S = np.arange(-20, 30.1, .5) if o == U4 else np.arange(-10, 60.1, .5)
        for f in bands:
            t, F = cut(nights(o, b, f), w0, w1); top, tv = highest(t, F, lo); base = fade(t, F, top); hump = F-base; amp = highest(t, hump, lo)[1]; pre = t <= top
            xr = lambda u: np.where(u < xlo, 0, np.interp(u, T, X)/xv)
            up = lambda u: np.array([max([X[i]/xv for i in range(len(T)) if xlo <= T[i] <= v] or [0]) for v in u]).clip(0, 1)
            m = lambda y: match(t, y, T, X, S, -1, 6, .35); c = m(hump); print('  %s, %s: REAL %.1f (best single shift %.1f, correlation %.2f)' % (name, f, *c))
            g.normal(size=240*len(t))
            for lab, made in (('whole', lambda w: amp*xr(t-w)), ('fall kept', lambda w: np.where(pre, amp*up(t-w), hump)), ('return kept', lambda w: np.where(pre, hump, amp*np.where(t-w <= xt, 1, xr(t-w))))):
                s = []
                for w in (0, 6, 10, 20):
                    z = []
                    for _ in range(20):
                        y = base+made(w)+g.normal(0, .04*tv, len(t))
                        try: z.append(m(y-fade(t, y, top))[0])
                        except (ValueError, RuntimeError): pass
                    s.append('%d late reads %s%s' % (w, rng(z), '' if len(z) == 20 else ' (%d of 20, the fade could not be fitted in the rest)' % len(z)))
                print('    %-12s %s' % (lab, ', '.join(s)))
            if (o, f) != (U4, 'K'): g.normal(size=240*len(t))

TOPS = []
def three_():
    print('\n3. THE CLIMBS, BY MATCHING. Days the X-rays run late. The window holds the climb and the first of the fall. Made-up climbs are 100 each: the light follows the X-rays that many days ahead up to its own top, then its real fall.')
    S = np.arange(-20, 20.1, .5); g = np.random.default_rng(9)
    for y, b, w0, w1 in ((2002, '2002-03', 52300, 52450), (2004, '2004-05', 53000, 53180), (2006, '2006-07', 54030, 54180), (2010, '2010-11', 55200, 55350)):
        T, X = cut(raw(G, b, 'X-hot-gas'), w0, w1); s4 = []
        for f in 'HV':
            t, F = cut(nights(G, b, f), w0, w1); top = t[three(F).argmax()]; up = (t <= top) & (t >= T[0]); s = []; s4.append('%s %.1f' % (f, top))
            for w in (0, 3, 6, 10):
                lx = np.interp(t+w, T, np.log(X)); p = np.polyfit(lx[up], np.log(F[up]), 1); sc = max(np.std((np.log(F)-np.polyval(p, lx))[up]), .03)
                s.append('%d late reads %s' % (w, rng([match(t, np.where(t <= top, np.exp(np.polyval(p, lx)+g.normal(0, sc, len(t))), F), T, X, S, 1, 7)[0] for _ in range(100)])))
            print('  GX 339-4, %d, %s: REAL %.1f | %s' % (y, f, match(t, F, T, X, S, 1, 7)[0], ', '.join(s)))
        TOPS.append('  GX 339-4, %d: light %s | X-rays %.1f' % (y, ', '.join(s4), T[X.argmax()]))
    T, X = cut(raw(XT, '2000', 'X-hot-gas'), 51600, 51666); g = np.random.default_rng(4); low = X < X.max(); s4 = []
    for f in 'HV':
        t, F = cut(nights(XT, '2000', f), 51600, 51666); top = t[F.argmax()]; s4.append('%s %.1f' % (f, top))
        for lab, A, B in (('every X-ray point', T, X), ('without the one high X-ray point', T[low], X[low])):
            s = []
            for w in (0, 3, 6, 10):
                l = np.interp(t+w, A, np.log(B)); k = (t <= top) & (t+w >= A[0]); off = np.mean(np.log(F[k])-l[k])
                s.append('%d late reads %s' % (w, rng([match(t, np.where(k, np.exp(l+off+g.normal(0, .05, len(t))), F), A, B, S, 1, 4)[0] for _ in range(100)])))
            print('  XTE J1550-564, 2000, %s, %s: REAL %.1f | %s' % (f, lab, match(t, F, A, B, S, 1, 4)[0], ', '.join(s)))
    TOPS.append('  XTE J1550-564, 2000: light %s (highest single night) | X-rays %.1f, or %.1f without the one high point' % (', '.join(s4), T[X.argmax()], T[low][X[low].argmax()]))
    print('\n4. THE DAY EACH ONE TOPPED ON THE CLIMB. Light by the highest mean of three nights, X-rays by the highest single reading.'); print('\n'.join(TOPS))

def five():
    print('\n5. GX 339-4 WHILE ALREADY ON, 2002, one swell. Days the X-rays run late. X-rays are slid along H, and the best correlation picks the shift.')
    b = '2002 soft'; S = np.arange(-10, 45.1, .5); O = 50000; th, h = raw(G, b, 'H-smoothed'); th = np.round(th-O, 4); r = raw(G, b, 'H-raw'); tr, fr = r[0]-O, r[1]
    cross = lambda t, y, level, a, z, up: next((round(float(q), 1) for q, u, v in zip(np.arange(a, z, .1), np.interp(np.arange(a, z, .1), t, y), np.interp(np.arange(a, z, .1)+.1, t, y)) if (u < level <= v if up else u >= level > v)), None)
    for lab, band in (('disk X-rays', 'X-disk'), ('all the X-rays', 'X-total')):
        t, y = raw(G, b, band); t = np.round(t-O, 4); out = []
        for a in (2425, 2430, 2437, 2445):
            for T in (t[t >= a], np.arange(a, 2536, 1.)):
                Y = np.interp(T, t, y); c = []
                for s in S: k = (T-s >= th.min()) & (T-s <= th.max()); c.append(np.corrcoef(Y[k], np.interp(T[k]-s, th, h))[0, 1] if k.sum() > 5 else -1)
                out.append((S[np.argmax(c)], max(c)))
        q = []
        for a in (2408, 2425, 2437):
            c = []
            for s in S: k = (tr >= a) & (tr+s <= t.max()) & (tr+s >= 2425); c.append(np.corrcoef(fr[k], np.interp(tr[k]+s, t, y))[0, 1])
            q.append((S[np.argmax(c)], max(c)))
        hp, xp = h[th > 2430].max(), y[t > 2430].max(); hl, xl = h[(th > 2410) & (th < 2450)].min(), y[(t > 2425) & (t < 2450)].min(); H2, X2 = (hl+hp)/2, (xl+xp)/2
        hu, xu, hd, xd = cross(th, h, H2, 2412, 2470, 1), cross(t, y, X2, 2430, 2490, 1), cross(th, h, H2, 2460, 2539, 0), cross(t, y, X2, 2475, 2539, 0)
        print('  %s against their smoothed H, by first day used (52425, 52430, 52437, 52445) and spacing (their points, then every day): %s (correlation %.2f to %.2f)' % (lab, ', '.join('%.1f' % z[0] for z in out), min(z[1] for z in out), max(z[1] for z in out)))
        print('    against the unsmoothed H, from day 52408, 52425, 52437: %s' % ', '.join('%.1f (correlation %.2f)' % z for z in q))
        print('    by dates: halfway up %.1f, tallest points %.1f, halfway down %s' % (xu-hu, t[t > 2430][y[t > 2430].argmax()]-th[th > 2430][h[th > 2430].argmax()], '%.1f' % (xd-hd) if xd else 'never, before the readings end'))

def six():
    print('\n6. THE DIP OF SWIFT J1910.2-0546, 2012. Days the hot-gas X-rays run behind each light. Halfway is between the level before the dip and the lowest reading. Days are pairs, as in 1.')
    for a, b, lab in ((80.5, 84.5, 'days 56158 to 56161'), (71.5, 79, 'days 56149 to 56156')):
        print('  level before = %s' % lab); x = None
        for band in ('X-hot-gas', 'X-disk', 'X-total', 'X-count', 'UV', 'B', 'V', 'R', 'I', 'J', 'H', 'K'):
            t, f = raw(SW, '2012', band); d = t-56077; pre = f[(d > a) & (d < b)].mean(); w = np.where((d > 84) & (d < 101))[0]; i = w[f[w].argmin()]
            j = next(z for z in range(i+1) if d[z] > a and f[z] < (pre+f[i])/2); m = (t[j-1], t[j], t[i]); x = x or m
            print('    %-9s lowest is %.2f of before | halfway down %.1f to %.1f, lowest %.1f%s' % (band, f[i]/pre, *m, '' if m is x else ' | hot gas later by: halfway down %.1f to %.1f, lowest %.1f' % (x[0]-m[1], x[1]-m[0], x[2]-m[2])))
print('SLOW LIGHT, finding 8.31. Defined after the data were seen. Ranges not proven. %d readings.\n' % sum(len(v) for v in P.values()))
one(); two(); three_(); five(); six()
