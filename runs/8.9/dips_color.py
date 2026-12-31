# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import os, sys, json, functools, warnings; warnings.filterwarnings('ignore'); os.environ.setdefault('OMP_NUM_THREADS', '1')
import numpy as np, multiprocessing as mp
ME = os.path.dirname(os.path.abspath(__file__)); LIGHT = os.path.abspath(sys.argv[1]) + '/'; mode = sys.argv[2] if len(sys.argv) > 2 else 'read'; FS = 128; WIN = 4; PAD = 4; CORES = 3
def lib(f): a = sys.argv; sys.argv = ['x', 'none', '']; N = {'__file__': ME + '/' + f, '__name__': 'x'}; exec(compile(open(ME + '/' + f).read(), f, 'exec'), N); sys.argv = a; return N
D = lib('grs1915_dips.py'); ridge = D['ridge']; F = np.arange(WIN * FS * PAD // 2 + 1) / (WIN * PAD); M = (F >= .75) & (F <= 18.5); f = F[M]; han = np.hanning(WIN * FS)
def windows(G, a, b):
    ""
    k = np.arange(a, b); st = np.clip((k - WIN // 2) * FS + FS // 2, 0, G.shape[1] - WIN * FS); i = st[:, None] + np.arange(WIN * FS); q = np.arange(WIN * FS) - (WIN * FS - 1) / 2; O = []; tot = []
    for g in G:
        y = g[i].astype(float); m = y.mean(1, keepdims=True); tot.append(y.sum(1)); y = y / np.maximum(m, 1e-9) - 1; y -= ((y * q).sum(1) / (q * q).sum())[:, None] * q; O.append(np.fft.rfft(y * han, WIN * FS * PAD, axis=1)[:, M])
    return O, i, np.array(tot)
def power(G, a, b):
    X, i, t = windows(G[:2].sum(0)[None], a, b); return np.abs(X[0]) ** 2 * 2 * t[0][:, None] / ((han ** 2).mean() * (WIN * FS) ** 2)
def cross(G, ok, nu, a, b, pair=(0, 1)):
    ""
    X, i, t = windows(G[list(pair)], a, b); good = ok[i].all(1) & (t.min(0) > 20); C = X[0] * np.conj(X[1]); P = np.abs(X[0]) ** 2, np.abs(X[1]) ** 2; at = np.abs(f - nu[:, None]) <= .5; r = f / nu[:, None]; by = ((r > .6) & (r < .75)) | ((r > 1.3) & (r < 1.45)); av = lambda Z, w: (Z * w).sum(1) / np.maximum(w.sum(1), 1); c, s = av(C, at), av(C, by); c[~good] = np.nan; s[~good] = np.nan; return c, s, av(P[0], at), av(P[1], at)
def angle(c, block=10, n=400, seed=7):
    ""
    c = np.where(np.isfinite(c), c, 0); K = [c[j:j + block].sum() for j in range(0, len(c), block)]; K = np.array(K); s = K.sum(); g = np.random.default_rng(seed); B = K[g.integers(0, len(K), (n, len(K)))].sum(1); d = np.angle(B * np.conj(s)); return float(np.angle(s)), float(np.sqrt(np.mean(d ** 2))) if len(K) > 2 else np.nan
KIND = {'none': (0, 0), 'late .3': (.3, 0), 'early .3': (-.3, 0), 'late 20 ms': (0, .02)}
def make(G, ok, nu, a, b, kind, seed, rms=.12, broad=.08):
    ""
    g = np.random.default_rng(seed); n = (b - a) * FS; t = np.arange(n) / FS; v = np.interp(t, np.arange(b - a) + .5, nu); p, d = KIND[kind]; ph = 2 * np.pi * np.cumsum(v) / FS + np.cumsum(g.normal(size=n)) * np.sqrt(2 * np.pi * v / 8 / FS); o = G.copy().astype(float); e = g.normal(size=n + FS); kr = np.exp(-np.arange(FS) * 2 * np.pi * 3 / FS); br = np.convolve(e, kr / np.sqrt((kr ** 2).sum()))[FS:FS + n]
    for j in range(3):
        y = G[j, a * FS:b * FS].astype(float); w = np.convolve(np.pad(y, 4 * FS, mode='edge'), np.ones(4 * FS + 1) / (4 * FS + 1), 'same')[4 * FS:-4 * FS]; turn = (p + 2 * np.pi * v * d) * (j > 0); o[j, a * FS:b * FS] = g.poisson(np.maximum(w * (1 + rms * np.sqrt(2) * np.cos(ph - turn) + broad * br), 0))
    return o
@functools.lru_cache(None)
def table(): return json.load(open(ME + '/dips_color_list.json'))
def light(d): z = np.load(LIGHT + d['fold'] + 'cache/' + d['obs'] + '.npz'); return z['fast'].astype(float), z['ok']
def track(G, d): S = power(G, d['t0'], d['t1']); m = (f >= 1) & (f <= 16); return ridge(S[:, m], f[m], 0, d['t1'] - d['t0'])[0]
def three(c, s): cut = c.copy(); cut[:6] = np.nan; cut[-6:] = np.nan; return angle(c), angle(c - s), angle(cut)
def whole(d): return d['t1'] - d['t0'] >= 6
def one(a):
    k, seeds = a; d = table()[k]; G, ok = light(d); O = dict(k=k, plants={})
    if not whole(d): return dict(k=k, sec=0)
    nu = track(G, d); c, s, p0, p1 = cross(G, ok, nu, d['t0'], d['t1']); O['sec'] = int(np.isfinite(c).sum())
    if O['sec'] < 6: return O
    if seeds:
        for kd in KIND:
            O['plants'][kd] = []
            for sd in range(seeds): g = make(G, ok, nu, d['t0'], d['t1'], kd, [k, sd, list(KIND).index(kd)]); c, s, _, _ = cross(g, ok, track(g, d), d['t0'], d['t1']); v = np.isfinite(c); O['plants'][kd].append((three(c, s), float(KIND[kd][0] + 2 * np.pi * KIND[kd][1] * nu[v].mean())))
        return O
    c2, s2, _, _ = cross(G, ok, nu, d['t0'], d['t1'], (0, 2)); v = np.isfinite(c); coh = abs(np.nansum(c)) / np.sqrt(np.sum(p0[v]) * np.sum(p1[v])); rate = float(nu[v].mean()); t = three(c, s); O.update(turn=t, top=angle(c2 - s2), c2=[[x.real, x.imag] for x in np.nan_to_num(c2)], s2=[[x.real, x.imag] for x in np.nan_to_num(s2)], rate=rate, low=float(np.convolve(np.pad(nu, 7, mode='edge'), np.ones(15) / 15, 'valid').min()), coh=float(coh), nu=nu.tolist(), c=[[x.real, x.imag] for x in np.nan_to_num(c)], s=[[x.real, x.imag] for x in np.nan_to_num(s)]); return O
def run(seeds):
    with mp.get_context('fork').Pool(CORES) as p: return list(p.imap(one, [(k, seeds) for k in range(len(table()))], chunksize=4))
if mode == 'read':
    print('SIGN CHECK on a made-up wave')
    g = np.random.default_rng(1); t = np.arange(60 * FS) / FS; nu = np.full(60, 3.); base = np.array([20., 20., 5.])
    for name, d in (('no delay', 0.), ('middle band 50 ms late', .05), ('middle band 50 ms early', -.05)):
        G = np.array([g.poisson(b * (1 + .3 * np.sin(2 * np.pi * 3 * (t - d * (j > 0))))) for j, b in enumerate(base)], float); c, s, _, _ = cross(G, np.ones(len(t), bool), nu, 0, 60); x, y = [v - v.mean() for v in G[:2]]; lag = np.arange(-20, 21); cc = [np.sum(x[30:-30] * np.roll(y, -k)[30:-30]) for k in lag]; print('%-26s this reader %+.3f rad = %+.0f ms (hard late is plus) | sliding one over the other: best when the middle band is moved back by %+.0f ms' % (name, angle(c)[0], angle(c)[0] / 6 / np.pi * 1000, lag[int(np.argmax(cc))] * 1000 / FS))
if mode == 'plant':
    R = [r for r in run(int(sys.argv[3])) if r.get('plants')]; print('%d dips with light, %s made-up beats of each kind on each' % (len(R), sys.argv[3]))
    for lab, sel in (('every dip', lambda s: True), ('under 30 s', lambda s: s < 30), ('30 to 100 s', lambda s: 30 <= s < 100), ('100 s or more', lambda s: s >= 100)):
        for kd in KIND:
            for j, w in enumerate(('raw', 'beside it off', 'ends off')):
                V = np.array([(p[0][j][0], p[0][j][1], p[1]) for r in R if sel(r['sec']) for p in r['plants'][kd]]).reshape(-1, 3)
                if not len(V): continue
                e = np.angle(np.exp(1j * (V[:, 0] - V[:, 2]))); z = np.abs(e) / V[:, 1]; q = np.isfinite(z); print('%-14s %-11s %-14s | put in %+.2f, read %+.3f (middle), off by %+.3f, spread %.3f, own error %.3f | inside 1 error %.2f, inside 2 %.2f | %d' % (lab, kd, w, np.median(V[:, 2]), np.median(V[:, 0]), np.median(e), 1.48 * np.median(np.abs(e - np.median(e))), np.nanmedian(V[:, 1]), np.mean(z[q] < 1), np.mean(z[q] < 2), len(V)))
if mode != 'read': sys.exit()
R = [dict(d, **{k: v for k, v in r.items() if k != 'plants'}) for d, r in zip(table(), run(0))]
DATE = {d['night']: d['date'] for d in R}
print()
print('PLUS = the harder color comes late, in radians (a full turn is 6.28); one standard error in brackets, not proven (plants: about 0.9 inside 2 errors)')
for n in sorted({r['night'] for r in R}):
    print('\n'+DATE[n])
    for r in R:
        if r['night']!=n: continue
        w='%5d to %5d %4d s'%(r['t0'],r['t1'],r['t1']-r['t0'])
        if r['sec']<6: print('  ',w,'too little light in view, %d whole seconds'%r['sec']); continue
        a,b,c=r['turn']; sh=r['shots'].get('infrared') or r['shots'].get('radio15') or r['shots'].get('radio8'); print('  ',w,'| beat %.2f, lowest %.2f | %+.3f (%.3f) | beside off %+.3f (%.3f) | ends off %+.3f | top band %+.3f (%.3f) | %+.0f ms | step %.2f | %s%s'%(r['rate'],r['low'],*a,*b,c[0],*r['top'],b[0]/2/np.pi/r['rate']*1000,r['coh'],r['flare'],' (own %.1f, scatter %.1f, full %.0f mJy)'%(sh['own'],sh['sc'],sh['full']) if sh else ''))
U = [r for r in R if r['sec'] >= 6]; deep = [r for r in U if r['stretch'] >= .4]; late = lambda r: all(x[0] < 0 for x in r['turn']); ms = lambda r, j: -r['turn'][j][0] / 2 / np.pi / r['rate'] * 1000
print('\nCOUNTS\n  dips %d, with light %d, without: %s' % (len(R), len(U), ', '.join('%s @%d' % (r['date'], r['t0']) for r in R if r['sec'] < 6)))
L = [r for r in deep if late(r)]; print('  deep dips (sank by .40 or more): low energies late all three ways in %d of %d' % (len(L), len(deep)))
for j, n in ((0, 'raw'), (1, 'beside it off')): v = np.array([ms(r, j) for r in L]); print('  the wait in those, %s: %.1f to %.1f ms, middle %.1f; %d of %d between 3 and 10 ms' % (n, v.min(), v.max(), np.median(v), ((v >= 3) & (v <= 10)).sum(), len(v)))
for r in deep:
    if not late(r): print('  the rest: %s @%d, beat %.1f, colors in step %.2f, three ways %s' % (r['date'], r['t0'], r['rate'], r['coh'], ', '.join('%+.3f (%.3f)' % tuple(x) for x in r['turn'])))
for n, S in (('colors in step at .5 or more', [r for r in U if r['coh'] >= .5]), ('under .5', [r for r in U if r['coh'] < .5])): print('  every dip, %s: low energies late in %d of %d, raw; hard late by 2 errors in %d' % (n, sum(r['turn'][0][0] < 0 for r in S), len(S), sum(r['turn'][0][0] > 2 * r['turn'][0][1] for r in S)))
print('\nSAME RATE. Every second goes in the bin of its own beat rate; whole dips redrawn 1,000 times')
R = U; E = [1.5, 2, 2.5, 3, 3.5, 4, 5, 6, 8, 12]
DRY=('50706','51004'); era=lambda r:{'5134':1999,'5248':2002}.get(r['night'][:4],1996)
for r in R: r['C']=np.array(r['c'])@[1,1j]; r['S']=np.array(r['s'])@[1,1j]; r['N']=np.array(r['nu'])
def sums(L,k,off): return np.array([(r['C']-off*r['S'])[(r['N']>=E[k])&(r['N']<E[k+1])].sum() for r in L])
def tell(L,k,off=1,seed=3):
    s=sums(L,k,off); n=sum(((r['N']>=E[k])&(r['N']<E[k+1])).sum() for r in L); u=int((s!=0).sum())
    if n<20 or u<1: return None
    if u==1:
        r=[r for r,x in zip(L,s) if x!=0][0]; c=(r['C']-off*r['S'])[(r['N']>=E[k])&(r['N']<E[k+1])]; s=np.array([c[j:j+10].sum() for j in range(0,len(c),10)])
    else: s=s[s!=0]
    g=np.random.default_rng(seed); B=s[g.integers(0,len(s),(1000,len(s)))].sum(1); t=s.sum(); return np.angle(t),np.sqrt(np.mean(np.angle(B*np.conj(t))**2)),u,n
def row(name,L,off=1):
    o=[]
    for k in range(len(E)-1): v=tell(L,k,off); o.append('%+.2f (%.2f) %2d,%5d'%v if v else '        none       ')
    print('   %-34s'%name+' | '.join(o))
print('PLUS = harder color late, radians (one standard error, not proven) dips, seconds. Light beside the beat taken off.\n   %-34s'%'beats a second'+' | '.join('%4.1f to %4.1f        '%(a,b) for a,b in zip(E,E[1:])))
for t,keep in (('EVERY DIP',lambda r:True),('ONLY WHERE THE TWO COLORS KEEP STEP AT .5 OR MORE (the rest is above)',lambda r:r['coh']>=.5)):
    L=[r for r in R if keep(r)]; print('\n'+t+': %d'%len(L)); row('all',L)
    for w in ('threw','none',"can't tell"): row(w,[r for r in L if r['flare']==w])
    row('the two nights with no flare',[r for r in L if r['night'] in DRY]); row('1996 to 1998, threw',[r for r in L if era(r)==1996 and r['flare']=='threw']); row('1996 to 1998, none, flaring nights',[r for r in L if era(r)==1996 and r['flare']=='none' and r['night'] not in DRY])
    row('deep (sank by .40 or more)',[r for r in L if r['stretch']>=.4]); row('deep, and threw',[r for r in L if r['stretch']>=.4 and r['flare']=='threw']); row('deep, and none',[r for r in L if r['stretch']>=.4 and r['flare']=='none'])
    for n in DATE: row(DATE[n],[r for r in L if r['night']==n])
    for w in ('threw','none'): row(w+', raw',[r for r in L if r['flare']==w],0)
for r in R: r['C1'],r['S1'],r['C'],r['S']=r['C'],r['S'],np.array(r['c2'])@[1,1j],np.array(r['s2'])@[1,1j]
print('\nTHE TOP BAND (channels 36 and up) AGAINST THE SOFT, every dip');
for w in ('threw','none',"can't tell"): row(w,[r for r in R if r['flare']==w])
row('the two nights with no flare',[r for r in R if r['night'] in DRY]); row('1996 to 1998, flaring nights',[r for r in R if era(r)==1996 and r['night'] not in DRY]); row('1999',[r for r in R if era(r)==1999]); row('2002',[r for r in R if era(r)==2002])
for n in DATE: row(DATE[n],[r for r in R if r['night']==n])
for r in R: r['C'],r['S']=r['C1'],r['S1']
print('\nTHE SAME TURN AS A WAIT, ms the soft light is behind, at the middle rate of each bin');
for lab,L in (('every dip',R),('threw',[r for r in R if r['flare']=='threw']),('none',[r for r in R if r['flare']=='none'])):
    o=[]
    for k in range(len(E)-1):
        v=tell(L,k); q=np.concatenate([r['N'][(r['N']>=E[k])&(r['N']<E[k+1])] for r in L]); o.append('%.1f (%.1f) at %.1f'%(-v[0]/2/np.pi/q.mean()*1000,v[1]/2/np.pi/q.mean()*1000,q.mean()) if v else 'none')
    print('   %-12s'%lab+' | '.join(o))
print('\nDEEP DIPS BY NAME');
for r in R:
    if r['stretch']>=.4: print('   ',DATE[r['night']],r['t0'],'stretch %.2f'%r['stretch'],r['flare'],' '.join('%s:%+.2f(%.2f)'%(E[k],*v[:2]) for k in range(9) if (v:=tell([r],k))))
