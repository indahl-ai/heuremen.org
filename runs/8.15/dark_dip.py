# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
from iron_fit import *
W = .06
def dip(d, ew, c=6.9):
    q = dict(d); q['ab'] = d['ab'] * (1 - ew / 1000 / (W * np.sqrt(2 * np.pi)) * np.exp(-.5 * ((d['E'] - c) / W) ** 2)); return q
def day(n):
    f = H + 'rx/xp' + D[n][0].replace('-', '') + '_s2.pha.gz'; return fits.open(f)[1].header['DATE-OBS'][:10]
Z = list(range(106, 118)); FEB2 = [k for k, v in D.items() if v[0] == '40401-01-27-00'][0]; d = {n: load(n) for n in Z + [118, 119] + list(range(120, 129))}; assert FEB2 in d
print('spectrum, day | edge free: line in eV with no dip, with the dip | edge held at 9.03: the same')
K = {}
for n in d:
    r = [fit(q, Ec=e) for e in (None, 9.03) for q in (d[n], dip(d[n], 33))]; K[n] = r
    print('%d %s %s | %.0f, %.0f | %.0f, %.0f' % ((n, D[n][0], day(n)) + tuple(b['ew'] for b in r)), flush=True)
for nm, g in (('25 January', (120,)), ('26 to 28 January', (121, 122, 123)), ('30 January', (124, 125)), ('31 January to 3 February', (126, 127, 128))): print('%s, edge free, no dip: %s; with the dip: %s' % (nm, ', '.join('%.0f' % K[n][0]['ew'] for n in g), ', '.join('%.0f' % K[n][1]['ew'] for n in g)))
for j, w in enumerate(('edge free, no dip', 'edge free, dip', 'edge held, no dip', 'edge held, dip')):
    v = [K[n][j]['ew'] for n in Z]; print('the 12 January zeros, %s: %.0f to %.0f, summed misfit %.0f' % (w, min(v), max(v), sum(K[n][j]['chi'] for n in Z)))
base = [K[n][0]['chi'] for n in Z]
for c in (4.5, 5.2, 5.8, 6.2, 6.5, 6.9, 7.3, 7.8, 8.5, 10.):
    f = [fit(dip(d[n], 33, c)) for n in Z]; print('control, same dip put at %.1f keV: misfit changes by %.0f, better on %d of 12, middle line %.0f' % (c, sum(b['chi'] for b in f) - sum(base), sum(b['chi'] < x for b, x in zip(f, base)), np.median([b['ew'] for b in f])), flush=True)
