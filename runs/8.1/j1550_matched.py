# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import sys, numpy as np
from astropy.io import fits
from astropy.time import Time
B = sys.argv[1] + '/raw/'; TURN = 51674.; d = fits.open(B + 'ah46/xte/asm_XTEJ1550-564_colors.fits')[1].data
m = np.char.strip(np.asarray(d['BAND']).astype(str)) == 'C'; T, R, E = (np.array(d[c], float)[m] for c in ('TIME', 'RATE', 'ERROR')); T = T + 49353; k = np.isfinite(R) & np.isfinite(E) & (E > 0); T, R, E = T[k], R[k], E[k]
def mean(a, b): k = (T >= a) & (T < b); w = E[k] ** -2; return (R[k] * w).sum() / w.sum(), w.sum() ** -.5
zero = mean(51750, 51950)[0]; day = lambda t: Time(t, format='mjd').strftime('%-d %B %Y')
H = [l.split('\t') for l in open(B + 'ah49/j1550/nights.tsv')][1:]; H = [(float(q[1]), float(q[2])) for q in H if q[0] == 'H']; N = np.array([(np.mean([a for a, _ in H if int(a) == D]), np.median([b for a, b in H if int(a) == D])) for D in sorted({int(a) for a, _ in H})])
k = (T >= TURN) & (T < 51714.5); A, tau = min(((((R[k] - zero - A * np.exp(-(T[k] - TURN) / u)) / E[k]) ** 2).sum(), A, u) for A in np.arange(3, 11, .1) for u in np.arange(4, 16, .1))[1:]
near = lambda t: mean(t - 1.5, t + 1.5)[0] - zero; fall = lambda t: A * np.exp(-(t - TURN) / tau)
up = N[(N[:, 0] > 51640) & (N[:, 0] < 51655.5)]; home = N[(N[:, 0] >= TURN) & (N[:, 0] < 51714.5)]; xu = np.array([near(t) for t in up[:, 0]]); o = np.argsort(xu)
print('way up, %d nights, %s to %s: ' % (len(up), day(up[0, 0]), day(up[-1, 0])) + ', '.join('MJD %.0f X-ray %.2f H %.2f' % (t, x, h) for (t, h), x in zip(up, xu)))
for nm, su, sh in (('star H 16.17 both ways', 16.17, 16.17), ('star H 16.25 up, 16.0 home', 16.25, 16.0), ('star left in', 99, 99)):
    L = lambda h, s: 10 ** (-.4 * (h - 13.4)) - 10 ** (-.4 * (s - 13.4))
    for xn, X in (('monitor within 1.5 days', near), ('fitted fall', fall)):
        r = [(t, X(t), L(h, sh) / 10 ** np.interp(np.log10(X(t)), np.log10(xu[o]), np.log10(L(up[o, 1], su)))) for t, h in home if xu.min() <= X(t) <= xu.max()]; dk = [q for q in r if q[0] < 51687.6]
        print('%s, X-ray by %s: %d home nights inside the way-up range (%.2f to %.2f counts), %s to %s, light over the way up at the same X-ray %.2f to %.2f, middle %.2f' % (nm, xn, len(r), xu.min(), xu.max(), day(r[0][0]), day(r[-1][0]), min(q[2] for q in r), max(q[2] for q in r), np.median([q[2] for q in r])))
        print('   ' + ', '.join('MJD %.0f X-ray %.2f: %.2f' % q for q in r))
L = 10 ** (-.4 * (home[:, 1] - 13.4)) - 10 ** (-.4 * (16.17 - 13.4)); b = L.argmax(); dk = home[:, 0] < 51687.6
print('home light, star H 16.17 off: middle of %d nights to %s %.2f; brightest %s, %.0f days after the turn, %.1f times that' % (dk.sum(), day(home[dk][-1, 0]), np.median(L[dk]), day(home[b, 0]), home[b, 0] - TURN, L[b] / np.median(L[dk])))
