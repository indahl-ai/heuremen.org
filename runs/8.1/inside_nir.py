# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

""
import os, sys, io, contextlib, importlib.util, numpy as np
P = importlib.util.spec_from_file_location('delay', os.path.join(os.path.dirname(os.path.abspath(__file__)), 'delay.py')); D = importlib.util.module_from_spec(P); sys.argv = ['delay.py', sys.argv[1]]
with contextlib.redirect_stdout(io.StringIO()): P.loader.exec_module(D)
D = vars(D)
HOLD, lit = D['HOLD'], D['lit']; lg = np.log10; YR = {'2002/03': '2003', '2004/05': '2005', '2006/07': '2007', '2010/11': '2011'}
for o, y in YR.items():
    key = 'GX 339-4 %s near-infrared 1.65 um' % o; M, n, band = HOLD[key][:3]; d = M['LEG'][n]; g = np.random.default_rng(5); R = D['run'](key, 0, 0, 0); days = float(np.median(R['days'])); v, me = M['rise'](n, band); ab = M['line'](v, me, g, 1200); rt, ry, re = M['fall'](n); a = d['down'][0]; X = lit(d['x'][band], rt, 15); k = (rt >= a) & (rt < a + days) & np.isfinite(X); lost = ((rt >= a) & (rt < a + days)).sum() - k.sum()
    t, x, f = rt[k] - a, X[k], 10 ** ry[k]; own = v[:, v[3] == me]; lo, hi, al, ah = own[0].min(), own[0].max(), v[0].min(), v[0].max(); L = 10 ** np.array(M['on_line'](ab, x)); L = L if L.shape[0] != len(x) else L.T; md = np.median(L, 0)
    inn = (x >= lo) & (x <= hi); any_ = (x >= al) & (x <= ah); s = np.argsort(own[0]); m = 10 ** np.interp(x, own[0][s], own[1][s])
    print('\n%s: gap %.1f days, filed count missing %.2f | way up X-ray %.1f to %.1f counts (%d nights), all four %.1f to %.1f | %d gap nights with an X-ray, %d without' % (y, days, np.median(R['dark']), 10 ** lo, 10 ** hi, own.shape[1], 10 ** al, 10 ** ah, k.sum(), lost))
    print('  night by night, day:X-ray:missing:where  ' + ' '.join('%.1f:%.1f:%.2f:%s' % (p, 10 ** c, 1 - u / w, 'OWN' if i else 'ANY' if j else 'BELOW') for p, c, u, w, i, j in zip(t, x, f, md, inn, any_)))
    for nm, c in (('OWN', inn), ('ANY', any_), ('BELOW', ~any_), ('ALL', inn | True)):
        if not c.any(): print('  %-5s none' % nm); continue
        i = np.where(c)[0]; b = [1 - f[j].sum() / L[r][j].sum() for r, j in zip(g.integers(0, L.shape[0], 1000), g.choice(i, (1000, len(i))))]; print('  %-5s %2d nights, day %.1f to %.1f: missing against the line %.2f (%.2f to %.2f)' % (nm, len(i), t[i].min(), t[i].max(), 1 - f[i].sum() / md[i].sum(), *np.percentile(b, [2.5, 97.5])) + (' | matched to way-up nights, no line: %.2f, nights %.2f to %.2f' % (1 - f[i].sum() / m[i].sum(), (1 - f[i] / m[i]).min(), (1 - f[i] / m[i]).max()) if nm == 'OWN' else ''))
    tr = lambda q, c: np.trapezoid(q[c], t[c]); near = np.array([np.abs(own[0] - c).min() for c in x]); pool = np.array([(10 ** v[0, j], YR[list(YR)[int(v[3, j])]]) for j in range(v.shape[1]) if x.min() - .1 <= v[0, j] <= x.max() + .1], dtype=object)
    print('  weighted by days: missing against the line %.2f' % (1 - tr(f, inn | True) / tr(md, inn | True)) + (', matched, no line %.2f' % (1 - tr(f, inn) / tr(m, inn)) if inn.all() else '') + ' | nearest own way-up night in X-ray: off by times %.2f in the middle, %.2f at worst' % (10 ** np.median(near), 10 ** near.max()))
    print('  way-up nights of any year inside the gap X-ray range (widened by a quarter): ' + ', '.join('%s %d' % (u, sum(q[1] == u for q in pool)) for u in YR.values()) + ' | their X-rays ' + ' '.join('%.0f(%s)' % (q[0], q[1][2:]) for q in sorted(pool.tolist())))
    oth = [];
    for i, u in enumerate(YR.values()):
        z = v[:, v[3] == i]; c = (x >= z[0].min()) & (x <= z[0].max())
        if c.sum() > 2: z = z[:, np.argsort(z[0])]; mm = 10 ** np.interp(x[c], z[0], z[1]); oth.append('%s way up: %d nights, %.2f by nights, %.2f by days' % (u, c.sum(), 1 - f[c].sum() / mm.sum(), 1 - np.trapezoid(f[c], t[c]) / np.trapezoid(mm, t[c])))
    print('  matched to one year at a time, no line: ' + ' | '.join(oth))
    e = np.sort(own[0])[:4]; print('  faintest way-up nights: ' + ' '.join('%.1f' % 10 ** q for q in e) + ' | gap X-ray %.1f down to %.1f' % (10 ** x.max(), 10 ** x.min()))
