# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

None
import os, sys, csv
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS'): os.environ[k] = '4'
import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); S = H + '/raw/ah36/juno/supp/'; sys.path.insert(0, S)
from junofit.model import JunoCsvModel
import junofit.oscillate as O
M = JunoCsvModel(constrain_dmsq31=True); I = M.inputs; E = I.enu; R0 = I.kernel; NB = M.n_bins; LS = I.baselines_m; FL = np.array([I.core_flux[c] / O.four_pi_r2_cm2(L) for c, L in enumerate(LS)])
BEST = dict(dmsq31=2.509e-3, sinsq12=.3036, dmsq21=7.388e-5, sinsq13=.0217, rho=0.)
def prob(L, dq, ds, dmsq31, sinsq12, dmsq21, sinsq13, rho):
    a = E * O.matter_potential_A0(rho); ee = dmsq31 * (1 - sinsq12) + (dmsq31 - dmsq21) * sinsq12; c12, c13 = 1 - 2 * sinsq12, 1 - 2 * sinsq13; eM = ee * ((c13 - a / ee) ** 2 + 4 * sinsq13 * (1 - sinsq13)) ** .5; c13M = (ee * c13 - a) / eM; ap = .5 * (a + ee - eM); cd = (eM + ee - a * c13) * .5 / eM; m21 = dmsq21 * ((c12 - ap / dmsq21) ** 2 + cd * 4 * sinsq12 * (1 - sinsq12)) ** .5; c12M = (dmsq21 * c12 - ap) / m21
    s13, S13, s12, S12 = (1 - c13M) / 2, 1 - c13M ** 2, (1 - c12M) / 2, 1 - c12M ** 2; m31 = eM + s12 * m21; k = 2 * O.DM2_CONVERSION * L / E; f = lambda m, d: .5 * (1 - np.exp(-d * np.abs(m) * k) * np.cos(m * k)); return 1 - S13 * ((1 - s12) * f(m31, dq) + s12 * f(m31 - m21, dq)) - (1 - s13) ** 2 * S12 * f(m21, ds)
def widen(q):
    if q == 1: return R0
    c = (R0 @ E) / R0.sum(1); out = np.array([np.interp(c[i] + (E - c[i]) / q, E, R0[i], left=0, right=0) for i in range(NB)]); t = out.sum(0); return out * np.where(t > 0, R0.sum(0) / np.where(t > 0, t, 1), 0)
def sig(dq, ds, R=R0, **k): p = {**BEST, **k}; return R @ sum(FL[c] * prob(L, dq, ds, **p) for c, L in enumerate(LS))
def both(d, way): return {'both': (d, d), 'quick': (d, 0.), 'slow': (0., d)}[way]
for L in (LS[0], LS[8]): assert abs(prob(L, 0, 0, **BEST) - O.survival_probability(E, L, 2.509e-3, .3036, 7.388e-5, .0217)).max() < 1e-9, 'STOPPED: zero cost is not their formula'
P = list(csv.reader(l for l in open(S + 'data_juno207day/prompt_energy_spectrum.csv') if l[0] != '#')); PS = np.array([float(r[6]) for r in P]); s0 = sig(0, 0) * (1 + 8.101257558e-4); assert abs(s0 / PS - 1).max() < 1e-3, 'STOPPED: not their best-fit signal, off by %.2g' % abs(s0 / PS - 1).max()
BG = I.bkg_spectra; BSD = M.bkg_sigma * M.bkg_prefit_rate / M.bkg_postfit_rate; BSD = np.where([n in M.free_bkg_rate for n in M.bkg_names], 10., BSD); B2 = M.bkg_b2b_variance; CS = I.covariance; WD, NR = widen(1.05), widen(.95)
DD = np.array([0, .001, .002, .003, .004, .006, .008, .011, .015, .02, .025, .03, .036, .042, .048, .055, .065, .08, .1, .13, .17, .22, .3, .4]); DM = np.round(np.arange(2.30e-3, 2.7201e-3, .01e-3), 8); SIZE = (0., .002, .006, .02, .03, .042, .055, .108)
def build(way, order=1, blur=0., f=1., better=False, dd=DD):
    b0 = lambda **k: sig(*both(0., way), dmsq31=order * k.pop('m', 2.509e-3 if order > 0 else 2.482e-3), **k); m0 = b0(); J = [(b0(sinsq12=.3036 + .003) - b0(sinsq12=.3036 - .003)) / .006 * 1., (b0(dmsq21=7.388e-5 + 4e-7) - b0(dmsq21=7.388e-5 - 4e-7)) / 8e-7 * 1e-5, (b0(sinsq13=.0217 + 6.3e-4) - b0(sinsq13=.0217 - 6.3e-4)) / 2, (b0(rho=.0612) - b0(rho=-.0612)) / 2, m0 * .014] + [v * s for v, s in zip(BG, BSD)]
    if blur: J.append((sig(0., 0., WD, dmsq31=order * 2.509e-3) - sig(0., 0., NR, dmsq31=order * 2.509e-3)) / .1 * blur)
    J = np.array(J).T; g = 1 / f if better else 1.; base = m0 + BG.sum(0); V = np.diag(base * f + B2 * f * f * g) + CS * f * f * g + f * f * (J @ J.T) + np.eye(NB) * 1e-9; W = np.linalg.inv(V); T = np.array([[sig(*both(d, way), dmsq31=order * m) for d in dd] for m in DM]) * f; pull = ((DM - (2.5413e-3 if order > 0 else 2.4957e-3)) / 6e-5) ** 2; return dict(W=W, T=T, pull=pull, f=f, g=g, J=J, dd=dd, way=way, order=order, base=base)
def nodes(b, N, pull=None):
    T = b['T'].reshape(-1, NB); WT = T @ b['W']; q = ((N.T @ b['W']) * N.T).sum(1); c = q[None] - 2 * WT @ N + (WT * T).sum(1)[:, None]; return c.reshape(b['T'].shape[:2] + (-1,)) + (b['pull'][:, None, None] if pull is None else pull[:, None])
Lc = np.linalg.cholesky(CS + np.eye(NB) * 1e-6)
def worlds(b, d, g, n=400, R=R0, way=None):
    f = b['f']; s = sig(*both(d, way or b['way']), R=R, dmsq31=b['order'] * (2.509e-3 if b['order'] > 0 else 2.482e-3)); k = b['J'].shape[1]; J = b['J'].copy(); J[:, 0] *= .0064; J[:, 1] *= .078; Z = np.zeros((k, n)); Z[2:14] = g.normal(size=(12, n)); Z[[i + 5 for i, x in enumerate(M.bkg_names) if x in M.free_bkg_rate]] = 0; mu = np.maximum((s + BG.sum(0))[:, None] + b['g'] ** .5 * (Lc @ g.normal(size=(NB, n)) + np.sqrt(B2)[:, None] * g.normal(size=(NB, n))) + J @ Z, .01) * f; N = g.poisson(mu).astype(float) - BG.sum(0)[:, None] * f; c = (2.509e-3 if b['order'] > 0 else 2.482e-3) + 6e-5 * g.normal(size=n); return N, ((DM[:, None] - c) / 6e-5) ** 2
def find(b, N, pull): c = nodes(b, N, pull).min(0); i = c.argmin(0); x = np.linspace(0, .4, 4001); C = np.array([np.interp(x, b['dd'], v) for v in (c - c.min(0)).T]); return b['dd'][i], np.array([x[v <= 2.71].max() for v in C]), c[0] - c.min(0)
def table(t, b, R=R0, sizes=SIZE, n=400, seed=1, show=True):
    g = np.random.default_rng([36, seed]); F = {d: find(b, *worlds(b, d, g, n, R)) for d in sizes}; print('  ' + t)
    for d in sizes if show else (): x, top, z = F[d]; print('    laid %.3f: found, middle %.3f, 95 of 100 %.3f to %.3f; 90 in 100 top, middle %.3f; zero worse by 2.71 or more in %.0f of 100' % (d, np.median(x), *np.percentile(x, (2.5, 97.5)), np.median(top), 100 * np.mean(z >= 2.71)))
    rt = lambda a, c: 100 * np.mean(F[c][0] > np.percentile(F[a][0], 95)); print('    told from none: ' + '; '.join('%.3f %.0f%s' % (d, rt(0., d), ' TOLD APART' if rt(0., d) >= 95 else '') for d in sizes[1:]) + (' | .006 from .055: %.0f; .02 from .055: %.0f; .006 from .02: %.0f' % (rt(.006, .055), rt(.02, .055), rt(.006, .02)) if set((.006, .02, .055)) <= set(sizes) else '')); sys.stdout.flush(); return F
if __name__ == '__main__':
    print('JUNO, 207.2 days, 8294 candidates, 156 steps. Checks passed: zero cost is their formula to 1e-9; their best-fit signal to %.1g in every step' % abs(s0 / PS - 1).max())
    print('TURN AND WHAT IS LEFT at 52.5 km (radians; share left at .006, .02, .055)'); [print('  %d MeV: quick %.0f, %s | slow %.1f, %s' % ((e,) + sum(((t, ' '.join('%.3f' % np.exp(-d * t) for d in (.006, .02, .055))) for t in (2 * O.DM2_CONVERSION * m * 52500 / e for m in (2.509e-3, 7.388e-5))), ()))) for e in (2, 3, 4, 5, 7)]
    wig = [prob(L, 0, 0, **BEST) - prob(L, 50., 0, **BEST) for L in LS]; seen_, full = np.abs(R0 @ sum(FL[c] * v for c, v in enumerate(wig))), R0 @ sum(FL[c] * np.abs(v) for c, v in enumerate(wig)); mid = (I.bin_edges[:-1] + I.bin_edges[1:]) / 2 + .78
    print('  share of the quick wiggle left by their blur, their steps and their spread of distances, no cost laid: ' + ', '.join('%.1f MeV %.2f' % (e, seen_[np.abs(mid - e) < .4].sum() / full[np.abs(mid - e) < .4].sum()) for e in (2.5, 3, 4, 5, 7)))
    print('\n1. TODAY\'S CLICKS, their own blur and error table'); B = {}
    for way in ('both', 'quick', 'slow'): B[way] = build(way); table('cost on %s' % {'both': 'both beats', 'quick': 'the quick beat only', 'slow': 'the slow beat only'}[way], B[way])
    table('inverted order, both beats', build('both', -1), show=False)
    print('\n2. BLUR AGAINST COST, today')
    for way in ('both', 'quick'):
        for x in (.02, .05): table('%s, blur free by a further %d in 100' % (way, 100 * x), build(way, blur=x), show=False)
        for nm, R in (('wider', WD), ('narrower', NR)): F = table('%s, true blur 5 in 100 %s, read with theirs' % (way, nm), B[way], R, (0., .02, .055), show=False); print('      no cost laid: found, middle %.3f, 95 of 100 up to %.3f; zero worse by 2.71 or more in %.0f of 100' % (np.median(F[0.][0]), np.percentile(F[0.][0], 97.5), 100 * np.mean(F[0.][2] >= 2.71)))
    sc = np.sqrt(s0 + BG.sum(0)); mv = {n: (sig(0, 0, r) - sig(0, 0)) / sc for n, r in (('5 in 100 wider', WD), ('5 in 100 narrower', NR))}; cst = {d: (sig(d, 0.) - sig(0, 0)) / sc for d in (.006, .02, .055)}; r_ = lambda v: (v ** 2).sum() ** .5
    print('  GUARD, does the blur plant move the counts? Whole-spectrum size, in today\'s scatter: ' + ', '.join('%s %.2f' % (n, r_(v)) for n, v in mv.items()) + '; a quick-beat cost of ' + ', '.join('%.3f %.2f' % (d, r_(v)) for d, v in cst.items()) + '. Likeness of wider blur to cost .02 (1 = same shape): %.2f' % (mv['5 in 100 wider'] @ cst[.02] / r_(mv['5 in 100 wider']) / r_(cst[.02])))
    if min(r_(v) for v in mv.values()) < 1e-3: raise SystemExit('STOPPED: the blur plant changes nothing')
    for f in (10, 30, 100):
        b = build('both', f=f); [(lambda F: print('      no cost laid: found, middle %.3f, 95 of 100 up to %.3f; zero worse by 2.71 or more in %.0f of 100' % (np.median(F[0.][0]), np.percentile(F[0.][0], 97.5), 100 * np.mean(F[0.][2] >= 2.71))))(table('both, %dx, true blur 5 in 100 %s, read with theirs' % (f, nm), b, R, (0., .006, .02), show=False)) for nm, R in (('wider', WD), ('narrower', NR))]; table('both, %dx, blur free by a further 5 in 100' % f, build('both', f=f, blur=.05), show=False)
    g = np.random.default_rng(41); print('  how often a 90 in 100 top at or under .030 comes out today when the true cost is bigger: ' + '; '.join('%s: ' % w_ + ', '.join('%.3f laid %.0f of 100' % (d, 100 * np.mean(find(B[w_], *worlds(B[w_], d, g))[1] <= .030)) for d in (0., .055, .108, .3)) for w_ in ('quick', 'slow', 'both')))
    print('\n3. MORE CLICKS (times today)')
    for way in ('both', 'quick', 'slow'):
        for f in (2, 3, 5, 7, 10, 30, 100, 300): table('%s, %dx (%s clicks), error table as today' % (way, f, format(8294 * f, ',')), build(way, f=f), show=False)
    for f in (10, 30): table('both, %dx, error table shrinking with the clicks' % f, build('both', f=f, better=True), show=False); table('both, %dx, table as today, blur free by a further 2 in 100' % f, build('both', f=f, blur=.02), show=False)
    print('\n4. CAN THE QUICK BEAT BE SEEN AT ALL? 95 in 100 worlds past 99 in 100 of flat ones, its size free 1.5e-3 to 3.5e-3 with no Daya Bay help, and with it')
    keep = DM
    for nm, grid, dyb in (('no help', np.arange(1.5e-3, 3.5001e-3, .01e-3), False), ('Daya Bay\'s size', keep, True)):
        DM = grid
        for f in (1, 2, 3, 5, 7, 10, 15, 20):
            b = build('quick', f=f, dd=np.array([0., 50.])); g = np.random.default_rng([37, f]); gain = []
            for d in (0., 50.): N, p = worlds(b, d, g, 600); c = nodes(b, N, p * dyb); gain.append(c[:, 1].min(0) * 0 + (c[:, 1] - (p * dyb)).min(0) - c[:, 0].min(0))
            bar = np.percentile(gain[1], 99); print('  %-18s %2dx: gain with the beat, middle %.1f; flat worlds\' 99 in 100 bar %.1f; seen in %.0f of 100' % (nm, f, np.median(gain[0]), bar, 100 * np.mean(gain[0] > bar))); sys.stdout.flush()
    DM = keep
