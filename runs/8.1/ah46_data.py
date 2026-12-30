# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

None
import csv, gzip, io, os, re, sys, tarfile
import numpy as np
from astropy.io import fits
H = os.path.dirname(os.path.abspath(__file__)); A = H + '/raw/ah46/'
def tex(path, name):
    with tarfile.open(path) as t: return next(t.extractfile(m).read().decode('latin1') for m in t.getmembers() if m.name.endswith(name))
num = lambda s: [float(v) for v in re.findall(r'-?\d+\.?\d*', s)]
def gx_light():
    h = fits.open(gzip.open(H + '/raw/ah35/xte/mllc_GX339-4.fits.gz'))['RXTEDATA']; t = np.array(h.data['TIME'], float) + h.header['MJDREFI'] + h.header['MJDREFF']; o = {}
    for n, c, e in (('4 to 9 keV', 'P49RATE', 'P49ERR'), ('9 to 20 keV', 'P920RATE', 'P920ERR')):
        r, s = np.array(h.data[c], float), np.array(h.data[e], float); k = np.isfinite(r) & (r > 0) & np.isfinite(s); q = np.argsort(t[k]); o[n] = (t[k][q], r[k][q], s[k][q])
    return o
def gx_radio():
    s = open(H + '/ah33.py').read(); T = {'__file__': H + '/ah33.py', '__name__': 'x'}; keep = sys.argv; sys.argv = ['x', 'none']; exec(s[:s.index("if 'cover' in sys.argv:")], T); sys.argv = keep
    u = [(a['day'], a['hi'][0], a['hi'][1], 0., str(a['ob']), a['ph']) for a in T['use']]; R = []
    for l in tex(A + '1303.2551/1303.2551.src', '.tex').splitlines():
        m = re.match(r'\s*2011 \w+\.? \d+\s*&\s*(55\d+\.\d+)\s*&[^&]*&([^&]*)&', l)
        if m: v = num(m.group(2).replace('$', ' ')); R.append((float(m.group(1)), v[0], v[1] if len(v) > 1 else v[0] / 3, float('<' in m.group(2))))
    return u, R
def beats(ret):
    v = [(float(a['mjd']), 10 ** float(a['all'])) for a in csv.DictReader(open(A + 'beats/beat.tsv'), delimiter='\t') if a['return'] == ret and a['readable'] == '1' and float(a['all']) > -1.5]; return np.array(sorted(v)).T
def j1820():
    T = {'__file__': H + '/ah33_time.py', '__name__': 'x'}; keep = sys.argv; sys.argv = ['x', 'none']; exec(compile(open(H + '/ah33_time.py').read(), 't', 'exec'), T); sys.argv = keep; g = T['points']
    b = [np.array(v, float) for v in T['xray']('BAT')]; ra, rl = g('AMI'), g('AMI_LIMIT'); m, me = g('MEERKAT'), g('MEERKAT_EARLY'); R = np.array(sorted([(a, y, .05 * y, 0.) for a, y in zip(*ra)] + [(a, y, y / 3, 1.) for a, y in zip(*rl)])); top = np.max(R[(R[:, 0] < 58250), 1]); R[:, 1:3] /= top
    M = np.array(sorted([(a, y, .05 * y, 0.) for a, y in np.concatenate([np.array(m), np.array(me)], 1).T])); M[:, 1:3] /= top; w, p = g('XRT_WT'), g('XRT_PC'); X = np.array(sorted(zip(*np.concatenate([np.array(w), np.array(p)], 1)))); X[:, 1] /= X[:, 1].max()
    h = np.array(sorted((float(a['mjd']), float(a['half_power_pitch'])) for a in csv.DictReader(open(H + '/raw/ah37/half.tsv'), delimiter='\t') if a['telescope'] == 'NICER')).T
    return tuple(b), R.T, M.T, (X[:, 0], X[:, 1], .03 * X[:, 1]), h
def j1348():
    s = tex(A + 'radio/2103.12190/2103.12190.src', 'mnras_maxi1348.tex'); R = []; X = []
    for l in s.splitlines():
        c = [v.strip() for v in l.split('&')]
        if len(c) >= 6 and re.match(r'\d{4}-\d\d-\d\d', c[0]) and ('MeerKAT' in c[2] or 'ATCA' in c[2]) and num(c[4].replace('$', ' ')): v = num(c[4].replace('$', ' ')); R.append((num(c[1])[0], v[0], v[1] if len(v) > 1 else v[0] / 3, float('<' in c[4]), float(num(c[3])[0])))
        if len(c) >= 8 and re.match(r'00\d{9}', c[0]): v = num(c[6].replace('$', ' ').replace('^', ' ').replace('_', ' ')); X.append((float(c[2]), v[0], abs(v[1]) if len(v) > 1 else .05 * v[0]))
    n = np.loadtxt(A + 'j1348_nicer.tsv', skiprows=1); R = R[:next(i for i in range(1, len(R)) if R[i][0] < R[i - 1][0] - 5)] if any(R[i][0] < R[i - 1][0] - 5 for i in range(1, len(R))) else R; return np.array(sorted(R)).T, np.array(sorted(X)).T, (n[:, 0], n[:, 1], .03 * n[:, 1])
def legs():
    L = {}; x = gx_light(); u, late = gx_radio(); up = {'2004/05': (53000, 53100), '2010/11': (55200, 55296), '2006/07': (54030, 54137), '2002/03': (52360, 52384)}; dn = {'2004/05': (53461.3, 53530), '2010/11': (55594.0, 55660), '2006/07': (54228.0, 54283), '2002/03': (52717.8, 52790)}
    for o in ('2010/11', '2004/05', '2006/07'):
        r = [v[:4] for v in u if v[4] == o and v[5] == 'rise'] + (late if o == '2010/11' else [v[:4] for v in u if v[4] == o and v[5] == 'decay']); y = {'2010/11': '2011', '2004/05': '2005', '2006/07': '2007'}[o]
        L['GX 339-4 ' + o] = dict(x=x, radio=np.array(sorted(r)).T, up=up[o], back=dn[o][0], down=dn[o], beat=beats('GX339-4 ' + y), unit='mJy, 9 GHz')
    b, R, M, X, h = j1820(); L['MAXI J1820+070 2018'] = dict(x={'1 to 10 keV (share of its top)': X, '15 to 50 keV': b}, radio=R, up=(58188, 58303.5), back=58386.84, down=(58386.84, 58500), beat=h, unit='share of its own top, 15.5 GHz')
    L['MAXI J1820+070 flare-up 1'] = dict(x={'1 to 10 keV (share of its top)': X}, radio=R, up=(58545, 58568), back=None, down=(58568, 58610), beat=None, unit='share of the 2018 top, 15.5 GHz'); L['MAXI J1820+070 flare-up 2'] = dict(x={'1 to 10 keV (share of its top)': X}, radio=M, up=(58695, 58712), back=None, down=(58712, 58760), beat=None, unit='share of the 2018 top, 1.3 GHz')
    R, X, n = j1348(); L['MAXI J1348-630 2019'] = dict(x={'2 to 12 keV': n, '1 to 10 keV flux': tuple(X)}, radio=R[:4], up=(58509, 58516), back=58600.4, down=(58600.4, 58622), beat=None, unit='mJy, 1.3 and 5.5 GHz'); L['MAXI J1348-630 flare-up'] = dict(x={'2 to 12 keV': n, '1 to 10 keV flux': tuple(X)}, radio=R[:4], up=(58628, 58651.5), back=None, down=(58651.5, 58700), beat=None, unit='mJy, 1.3 and 5.5 GHz')
    return L
if __name__ == '__main__':
    for n, d in legs().items():
        r = d['radio']; print('%s | up MJD %g to %g, flicker back %s, down to %g | radio in %s' % (n, *d['up'], d['back'], d['down'][1], d['unit']))
        for b, (t, v, e) in d['x'].items():
            for s, (a, z) in (('up', d['up']), ('down', d['down'])): k = (t >= a) & (t <= z); print('   light %-30s %-4s %3d readings, %.3g to %.3g' % (b, s, k.sum(), v[k].min() if k.any() else np.nan, v[k].max() if k.any() else np.nan))
        for s, (a, z) in (('up', d['up']), ('down', (d['down'][0] - 12, d['down'][1]))): k = (r[0] >= a) & (r[0] <= z); q = np.where(k)[0]; print('   radio %-4s %3d: %s' % (s, k.sum(), ' '.join('%.1f:%s%.3g' % (r[0, i], '<' if r[3, i] else '', r[1, i]) for i in q[::max(1, len(q) // 14)])))
        print('   pitch on %d days after the return' % (0 if d['beat'] is None else (d['beat'][0] >= d['down'][0]).sum()))
