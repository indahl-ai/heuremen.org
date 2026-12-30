# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

None
import json, os, sys
import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); D = H + '/raw/grs1915/'
def bitmap():
    from pypdf import PdfReader
    return np.array(PdfReader(D + 'papers/n0501624/p.pdf').pages[2].images[0].image.convert('L'))
BM = {'infrared_52482': (22.0, 185.0, 52482 + (4 * 3600 + 32 * 60 + 46) / 86400), 'infrared_52483': (450.0, 613.0, 52483 + (3 * 3600 + 28 * 60 + 1) / 86400)}
def lift(a, r120, r60, t0):
    None
    o = []; k = lambda m: r120 + (120 - m) / 60 * (r60 - r120)
    for c in range(95, 1064):
        if min(abs(c - 111 - 32.12 * i) for i in range(30)) < .6: lo, hi = int(k(115)), int(k(63))
        else: lo, hi = int(k(116)), int(k(62))
        if c < 165: lo = max(lo, int(k(106)))
        if c > 860: lo = max(lo, int(k(111)))
        if 230 < c < 330: hi = min(hi, int(k(67.5)))
        r = np.where(a[lo:hi, c] < 200)[0]
        if len(r) >= 2: o.append((t0 + (c - 111) / .03212 / 86400, 120 - (np.median(r) + lo - r120) / (r60 - r120) * 60))
    return np.array(o)
def curve(n):
    if n in BM: v = lift(bitmap(), *BM[n]); return v[(v[:, 0] > {'infrared_52482': 52482.19, 'infrared_52483': 52483.1445}[n]) & (v[:, 0] < {'infrared_52482': 52482.475, 'infrared_52483': 52483.482}[n])]
    v = np.loadtxt(D + 'curves/' + n + '.tsv'); return v[~((v[:, 0] > 50583.6) & (v[:, 0] < 50584) & (v[:, 1] > 75) | (v[:, 0] > 50583.67) & (v[:, 0] < 50584) | (v[:, 0] > 50700.3785) & (v[:, 0] < 50701))]
RULE = {'infrared': (90, -500, 200, 0, 1400), 'radio15': (200, -300, 900, 500, 1900), 'radio8': (200, -300, 900, 500, 1900)}
def flare(v, t0, band, wide=None):
    None
    w, a, b, c, d = RULE[band]; w = wide or w; s = (v[:, 0] - t0) * 86400; T = np.arange(a, d + 1, 15.); n = np.array([(abs(s - t) <= w / 2).sum() for t in T]); need = 2 if band != 'infrared' or wide else 3; m = np.array([np.median(v[abs(s - t) <= w / 2, 1]) if k >= need else np.nan for t, k in zip(T, n)])
    p = (T >= c) & np.isfinite(m); q = (T >= a) & (T <= b) & np.isfinite(m)
    if p.sum() < 10 or q.sum() < 3: return None
    i = np.where(p)[0][np.nanargmax(m[p])]; q &= T < T[i]
    if q.sum() < 3: return None
    j = np.where(q)[0][np.nanargmin(m[q])]; g = lambda t, r: np.isfinite(m[(T >= t - r) & (T <= t + r)]).all(); hole = ('' if g(T[i], 120) else 'top by a hole ') + ('' if g(T[j], 100) else 'valley by a hole'); return dict(size=float(m[i] - m[j]), top=float(m[i]), valley=float(m[j]), top_s=float(T[i]), valley_s=float(T[j]), hole=hole.strip())
def closing(r, N):
    None
    F = N['G']['light'](r['obs'])[0]; b = r['b']; lo = max(r['a'] + r['low_at'] + 20, b - 250); hi = min(b + 30, len(F) - 1); z = [F[i] / np.nanmedian(F[i - 10:i - 2]) if np.isfinite(F[i]) and np.isfinite(F[i - 10:i - 2]).sum() > 4 else 0 for i in range(lo, hi)] if hi > lo + 5 else [0]; i = int(np.argmax(z)); r['jump'] = float(z[i]); s = lo + i if z[i] >= 1.5 else b
    after = F[b + 1:b + 61]; r['open'] = bool((np.isfinite(after) & (np.nan_to_num(after) > 500)).sum() < 30); r['spike_day'] = N['day'](r['obs'], s) - (63.184 if r['day'] < 51179 else 64.184) / 86400; r['spike_s'] = s; return r
def dips():
    None
    src = open(H + '/grs1915_unseen.py').read(); O = []; sys.argv = sys.argv + ['']
    for f in ('', 'more/'):
        N = {'__file__': H + '/grs1915_unseen.py', '__name__': 'x'}; exec(src.replace('xte/unseen/', 'xte/' + f), N); J = json.load(open(D + 'xte/' + (f + 'dips.json' if f else 'dips_marks.json')))
        for r in J:
            if r['sure'] < .6 or r['cut'] == 'both' or not any(abs(r['day'] - d - .5) < .75 for d in (50381, 50583, 50674, 50675, 50698, 50700, 50706, 51342, 51343, 52482, 52483)): continue
            closing(r, N); O.append(r)
    return sorted(O, key=lambda r: r['spike_day'])
if __name__ == '__main__' and sys.argv[1] == 'plant':
    g = np.random.default_rng(20261222); miss = []; back = []
    for k in range(40):
        r120, r60, t0 = BM['infrared_52482']; a = np.full((852, 1072), 255, np.uint8); s = np.arange(0, 24000, 5.); pk = np.sort(g.uniform(1500, 23000, 6)); A = g.uniform(5, 40, 6); y = 70 + sum(h * np.exp(-np.abs((s - p) / 500) ** 3) for h, p in zip(A, pk)); y = np.minimum(y, 109) + g.normal(0, 1.6, len(s)); r = np.round(r120 + (120 - y) / 60 * (r60 - r120)).astype(int); c = np.round(111 + s * .03212).astype(int); a[r, c] = 90; v = lift(a, r120, r60, t0)
        want = np.interp((v[:, 0] - t0) * 86400, s, np.convolve(np.pad(y, 10, mode='edge'), np.ones(21) / 21, 'valid')); miss.append(np.percentile(abs(v[:, 1] - want), 95))
    print('bitmap reader: 40 made-up nights, 240 flares; 95 of 100 columns come back within %.2f mJy (worst night %.2f)' % (np.median(miss), max(miss)))
    for band, dt, noise, amp in (('infrared', 5, .35, (1, 9)), ('radio15', 32, 7., (10, 110))):
        e = []
        for k in range(300):
            t0 = 50000.; s = np.arange(-2500, 3500, dt) + g.uniform(-1, 1); A = g.uniform(*amp); at = g.uniform(500, 900) if band == 'infrared' else g.uniform(800, 1300); wd = g.uniform(250, 400) if band == 'infrared' else g.uniform(350, 500); y = 4 + A * np.exp(-((s - at) / wd) ** 2) + g.normal(0, noise, len(s)); f = flare(np.c_[t0 + s / 86400, y], t0, band); e.append((f['size'] / A, A))
        e = np.array(e); print('flare rule, %s: 300 lone flares; size back over size put in: middle %.2f, 90 of 100 within %.2f to %.2f; the largest third %.2f, the smallest third %.2f' % (band, np.median(e[:, 0]), *np.percentile(e[:, 0], [5, 95]), np.median(e[e[:, 1] > np.percentile(e[:, 1], 67), 0]), np.median(e[e[:, 1] < np.percentile(e[:, 1], 33), 0])))
NIGHTS = ('radio15_50381', 'radio15_50583', 'radio15_50698', 'radio15_51343', 'radio15_50706', 'radio8_50583', 'radio8_50700', 'infrared_50674', 'infrared_50675', 'infrared_50700', 'infrared_52482', 'infrared_52483')
WIDE = {'infrared_50700': 150, 'radio15_50583': 400, 'radio8_50583': 400}
HAND = [('radio15_50583', '20187-02-02-00', 50583.5681, (50583.575, 50583.595), (50583.595, 50583.615), 'the dip starts in view at .533 and ends in the gap between .568 and .594; the flare climbs inside that gap'),
        ('radio8_50583', '20187-02-02-00', 50583.5681, (50583.575, 50583.595), (50583.595, 50583.625), 'the same dip at 8 GHz'),
        ('radio15_50583', '20187-02-02-00', 50583.4980, (50583.405, 50583.421), (50583.505, 50583.55), 'the start of the dip is unseen; the radio has a hole from .42 to .507, so its valley is the last level before it; the top is flat and double'),
        ('radio8_50583', '20187-02-02-00', 50583.4980, (50583.405, 50583.421), (50583.505, 50583.55), 'the same dip at 8 GHz')]
RED = {'infrared_50674': 20.9, 'infrared_50675': 20.9}
def pairs():
    None
    R = dips(); out = []
    for n in NIGHTS:
        v = curve(n); band = n.split('_')[0]; k = RED.get(n, 1.); C = []
        for r in R:
            if not v[:, 0].min() - .02 < r['spike_day'] < v[:, 0].max() or r['sec'] < 50: continue
            f = flare(v, r['spike_day'], band, WIDE.get(n)); C.append(dict(night=n, dip=r, flare=f, top_day=None if f is None else r['spike_day'] + f['top_s'] / 86400))
            if f is not None: f['size'] *= k; f['top'] *= k; f['valley'] *= k
        for c in C:
            c['owner'] = c['flare'] is not None and not any(d is not c and d['flare'] is not None and abs(d['top_day'] - c['top_day']) * 86400 < 260 and (d['dip']['low_pitch'], d['dip']['sec']) < (c['dip']['low_pitch'], c['dip']['sec']) for d in C)
        for m, o, d, lo, hi, why in HAND:
            if m != n: continue
            r = next(x for x in ALL(o) if abs(x['day'] - d) < .001); w = lambda q: (lambda k: [np.median(v[(abs(v[:, 0] - t) * 86400 <= 200), 1]) for t in np.arange(q[0], q[1], 60 / 86400) if (abs(v[:, 0] - t) * 86400 <= 200).sum() >= 2])(0); C = [c for c in C if abs(c['dip']['day'] - d) > .001] + [dict(night=n, dip=dict(r, jump=0., open=True, spike_day=d, spike_s=r['b']), flare=dict(size=float(max(w(hi)) - min(w(lo))), top=float(max(w(hi))), valley=float(min(w(lo))), top_s=float('nan'), valley_s=float('nan'), hole='BY HAND: ' + why), owner=True, top_day=None)]
        out += C
    return out
def ALL(o):
    J = [r for f in ('dips_marks.json', 'more/dips.json') for r in json.load(open(D + 'xte/' + f))]; return [r for r in J if r['obs'] == o]
def light_out(obs):
    None
    src = open(H + '/grs1915_unseen.py').read(); v = []
    for o in obs:
        f = next(x for x in ('', 'more/') if os.path.exists(D + 'xte/' + x + 'cache/' + o + '.npz')); N = {'__file__': H + '/grs1915_unseen.py', '__name__': 'x'}; exec(src.replace('xte/unseen/', 'xte/' + f), N); L = N['G']['light'](o)[0]; m = np.isfinite(L)
        for a, b, *_ in N['runs'](o)[2]: m[a:b] = False
        v.append(L[m])
    v = np.concatenate(v); return float(np.median(v))
def rank(x): x = np.asarray(x, float); return np.array([(np.sum(x < v) + np.sum(x <= v) - 1) / 2 for v in x])
def rho(x, y): a, b = rank(x), rank(y); return float(np.corrcoef(a, b)[0, 1])
if __name__ == '__main__' and sys.argv[1] == 'pairs':
    L = pairs(); n = ''
    for c in L:
        r, f = c['dip'], c['flare']
        if c['night'] != n: n = c['night']; v = curve(n); print('\n%s: %d points, day %.4f to %.4f%s' % (n, len(v), v[:, 0].min(), v[:, 0].max(), ', times 20.9 for 3.3 mag of dust' if n in RED else ''))
        if f is not None and not c['owner']: continue
        s = 'spike %.4f (jump x%.1f) | %4d s %-5s %-4s | lowest %.2f' % (r['spike_day'], r['jump'], r['spike_s'] - r['a'], r['cut'], 'OPEN' if r['open'] else '', r['low_pitch'])
        print('   ' + s + (' | the curve does not cover its flare' if f is None else ' | flare %6.1f mJy (top %.1f at %.0f s, valley %.1f at %.0f s)%s' % (f['size'], f['top'], f['top_s'], f['valley'], f['valley_s'], ' | ' + f['hole'] if f['hole'] else '')))
    print('\n%d dips in the shadow of a deeper one, not listed: %s' % (sum(c['flare'] is not None and not c['owner'] for c in L), ' '.join('%s:%.4f:%.1f' % (c['night'], c['dip']['spike_day'], c['dip']['low_pitch']) for c in L if c['flare'] is not None and not c['owner'])))
    json.dump([dict(night=c['night'], owner=c['owner'], flare=c['flare'], dip={k: w for k, w in c['dip'].items()}) for c in L], open(D + 'curves/pairs.json', 'w'))
if __name__ == '__main__' and sys.argv[1] == 'columns':
    P = [c for c in pairs() if c['flare'] is not None and c['owner']]; LO = {}; from itertools import permutations; line = lambda p: max(174.7 - 31.88 * p, 0) * .653; X = {'__file__': H + '/grs1915_shape.py', '__name__': 'x'}; exec(open(H + '/grs1915_shape.py').read(), X); lf, LR = X['length_rules'](); secs = lambda t, k='zero at 140 s or less, the shortest dip that threw': float(lf(t, *LR[k])) * .653
    print('one row a dip that sank under 5.5 a second and owns a flare. < its start was not seen, so its true bottom may be lower; > its end was not seen; line and seconds: F522 numbers times 0.653, a flare\'s own top over the fit size (15 GHz only)')
    T = {}
    for c in P:
        r, f, n = c['dip'], c['flare'], c['night']
        if r['low_pitch'] > 5.5 or r['sec'] < 100: continue
        if r['open'] and f['size'] < 5: print('   %-15s %.4f | lowest %.2f | %4d s | its end was not seen and nothing climbs after: the dip may still be running, no test' % (n, r['spike_day'], r['low_pitch'], r['sec'])); continue
        d = n.split('_')[1]; LO.setdefault(d, None)
        if LO[d] is None: LO[d] = light_out(sorted({x['dip']['obs'] for x in P if x['night'].split('_')[1] == d}))
        left = float(np.maximum(5.5 - np.array(r['_nu']), 0).sum()); whole = r['cut'] == '' and not r['open']; T.setdefault(n, []).append(dict(p=r['low_pitch'], s=r['sec'], left=left, size=f['size'], under=f['valley'], whole=whole, start='start' in r['cut'] or r['cut'] == 'both', light=LO[d], hand='HAND' in f['hole']))
        print('   %-15s %.4f | lowest %s%.2f%s | %4d s | beats left out %4.0f | light outside %4.0f | radio or infrared underneath %5.1f | flare %5.1f mJy%s%s' % (n, r['spike_day'], '<' if 'start' in r['cut'] or r['cut'] == 'both' and not 'starts in view' in f['hole'] else ' ', r['low_pitch'], '>' if r['open'] else ' ', r['sec'], left, LO[d], f['valley'], f['size'], ' | line %4.1f, seconds %4.1f' % (line(r['low_pitch']), secs(r['sec'])) if n.startswith('radio15') else '', ' | ' + f['hole'] if f['hole'] else ''))
    print('\nNIGHT BY NIGHT, the middle of the night: first the dips seen whole, then every dip above')
    for band, keep in (('infrared', 'whole'), ('infrared', 'all'), ('radio15', 'whole'), ('radio15', 'all')):
        A = T; T = {n: [x for x in v if x['whole'] or keep == 'all'] for n, v in A.items()}; T = {n: v for n, v in T.items() if v}; print('   ' + ('dips seen from start to end' if keep == 'whole' else 'every dip above, cut or not'))
        N = [n for n in T if n.startswith(band)]; M = {k: [float(np.median([x[k] for x in T[n]])) for n in N] for k in ('p', 's', 'left', 'size', 'under', 'light')}
        for i, n in enumerate(N): print('   %-15s %d dips | lowest %.2f | %4.0f s | beats left out %4.0f | light outside %4.0f | underneath %5.1f | flare %5.1f mJy' % (n, len(T[n]), M['p'][i], M['s'][i], M['left'][i], M['light'][i], M['under'][i], M['size'][i]))
        q = lambda x, y: np.mean([abs(rho(x, list(z))) >= abs(rho(x, y)) - 1e-9 for z in permutations(y)])
        for k, w in (('p', 'lowest pitch'), ('s', 'seconds'), ('left', 'beats left out under 5.5'), ('light', 'light outside the dips'), ('under', 'level underneath')): print('      %-9s %d nights: %-26s rank with the flare %+.2f | all orders as strong %.3f' % (band, len(N), w, rho(M[k], M['size']), q(M[k], M['size'])))
        T = A
    print('\nSAME NIGHT, whole dips only, bottoms at least 6 in 100 apart (the reader\'s own spread): did the deeper one throw more?'); g = b = 0
    for n, v in T.items():
        for i in range(len(v)):
            for j in range(i):
                x, y = v[i], v[j]
                if not x['whole'] or not y['whole'] or abs(np.log(x['p'] / y['p'])) < .06: continue
                d, s = (x, y) if x['p'] < y['p'] else (y, x); ok = d['size'] > s['size']; g += ok; b += not ok; print('   %-15s %.2f threw %5.1f, %.2f threw %5.1f: %s | the longer was the %s' % (n, d['p'], d['size'], s['p'], s['size'], 'deeper threw more' if ok else 'deeper threw less', 'deeper' if d['s'] > s['s'] else 'shallower'))
    print('   %d with, %d against; one 15 GHz flare scatters by some 10 to 15 mJy here and the line asks for 2 to 7 between bottoms this close, so the radio nights cannot tell' % (g, b))
    I = [(x['p'], x['size'], x['s']) for n, v in T.items() if n.startswith('infrared') for x in v if x['whole']]; a, b, c = map(list, zip(*I)); print('\nINFRARED, flare by flare, dips seen whole: %d flares, lowest pitch against size %+.2f, seconds against size %+.2f' % (len(I), rho(a, b), rho(c, b))); print('   ' + ' | '.join('%.2f: %.0f' % (p, z) for p, z, _ in sorted(I)))
    R = [(n, x) for n, v in T.items() if n.startswith('radio15') for x in v if n[-5:] in ('50583', '50706')]; print('\n15 GHz FLARES ON TWO DAYS THE LINE NEVER SAW: %d flares; mean miss of the pitch line %.1f mJy, of the paper\'s length rule %s' % (len(R), np.mean([abs(line(x['p']) - x['size']) for _, x in R]), ', '.join('%.1f mJy (%s)' % (np.mean([abs(secs(x['s'], k) - x['size']) for _, x in R]), k) for k in LR)))
    print('\nLONG BUT SHALLOW: quiet stretches of 150 s or more whose beat never went under 5.5 a second, end seen, curve over their flare; the floor is long past, the length rule gives them a full flare'); Z = []
    for c in P:
        r, f, n = c['dip'], c['flare'], c['night']
        if r['low_pitch'] < 5.5 or r['sec'] < 150 or r['open']: continue
        Z.append((n, f['size'])); print('   %-15s %.4f | lowest %.2f | %4d s %s | threw %5.1f mJy%s' % (n, r['spike_day'], r['low_pitch'], r['sec'], r['cut'], f['size'], ' | ' + f['hole'] if f['hole'] else ''))
    deep = [x['size'] for n, v in T.items() if n[-5:] in ('52482', '52483') for x in v]; print('   middle of these on the two July 2002 nights %.1f mJy; of the dips under 5.5 on the same nights %.1f mJy' % (np.median([z for n, z in Z if n[-5:] in ('52482', '52483')]), np.median(deep)))
