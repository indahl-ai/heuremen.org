# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

None
import functools, os, sys, warnings; warnings.filterwarnings('ignore')
os.environ.setdefault('OMP_NUM_THREADS', '1')
import numpy as np
from scipy.stats import rankdata
H = os.path.dirname(os.path.abspath(__file__)); mode = sys.argv[1] if __name__ == '__main__' and len(sys.argv) > 1 else ''
def lib(f): a = sys.argv; sys.argv = ['x', 'none', '']; N = {'__file__': H + '/' + f, '__name__': 'x'}; exec(compile(open(H + '/' + f).read(), f, 'exec'), N); sys.argv = a; return N
@functools.lru_cache(None)
def LINE(): return lib('grs1915_line.py')
sx = lambda y: float(np.exp(np.nanstd(np.log(y), ddof=1)))
rk = lambda a, b: float(np.corrcoef(rankdata(a), rankdata(b))[0, 1])
def votes(x, day, f=np.nanmedian): x, day = np.asarray(x, float), np.asarray(day); return np.array([f(x[day == d]) for d in sorted(set(day))])
def price(a, b, g, n=4000): c = rk(a, b); return c, float(np.mean([abs(rk(g.permutation(a), b)) >= abs(c) - 1e-9 for _ in range(n)]))
def held(a, b, C, g, n=4000):
    None
    R = rankdata; M = np.column_stack([np.ones(len(b))] + [R(c) for c in C]); f = lambda y: y - M @ np.linalg.lstsq(M, y, rcond=None)[0]; w = f(R(b)); q = lambda x: np.corrcoef(f(R(x)), w)[0, 1]; c = q(a); return c, float(np.mean([abs(q(g.permutation(a))) >= abs(c) - 1e-9 for _ in range(n)]))
@functools.lru_cache(None)
def ticks():
    None
    L = LINE(); R = L['runs'](); A = L['whole']()[1]; out = []; light = {}
    for q in R:
        m = A['F'][q['at']:q['at'] + q['b'] - q['a']].copy(); [m.__setitem__(slice(max(s['t0'] - q['a'], 0), max(s['row']['b'] - q['a'], 0)), np.nan) for s in q['stretch']]; light.setdefault(q['day'], []).append(m[np.isfinite(m)])
    light = {d: np.concatenate(v) for d, v in light.items()}
    for q in R:
        for i, s in enumerate(q['stretch']):
            if not (s['fired'] and s['deep']): continue
            r, n = s['row'], s['length']; nu = A['s_nu'][r['nu_at']:r['nu_at'] + r['sec']].astype(float); nu = np.r_[nu, np.full(max(n - len(nu), 0), nu[-1])][:n]; F = A['F'][q['at']:q['at'] + q['b'] - q['a']][max(s['t0'] - q['a'], 0):max(s['t1'] - q['a'], 1)].astype(float); o = light[q['day']]
            out.append(dict(day=q['day'], obs=q['obs'], run=q['id'], new=q['fold'] == 'all/', tt=q['tt'] + (s['t1'] - q['a']) / 86400, t0=s['t0'], t1=s['t1'], n=n, whole=s['start'], nu=nu, F=F, low=s['pitch'], low_at=min(r['low_at'], n - 1), start=float(np.median(nu[8:30])), top=float(np.median(nu[-25:-10])), least=r['low_light'], jump=r['jump'], light=float(np.nanmedian(F)), out=float(np.median(o)) if len(o) > 60 else np.nan, on=q['on'], hard=r['hard'], beats=float(nu.sum())))
    for t in out: t['steady'] = max(t['start'], t['top']) < 1.25 * t['low']; t['rail'] = t['low'] <= 1.52
    return out
def smooth(v): return np.convolve(np.pad(v, 7, mode='edge'), np.ones(15) / 15, 'valid')
def head(): L = LINE(); import hashlib; print('grs1915_lineup.py %s | whole.json %s' % (mode, hashlib.sha256(open(L['W'] + 'whole.json', 'rb').read()).hexdigest()[:16]))
def swings(whole=True, least=200): return [t for t in ticks() if not t['steady'] and (t['whole'] or not whole) and t['n'] >= least and t['n'] - t['low_at'] > 51]
if mode == 'release':
    head(); g = np.random.default_rng(5); T = ticks(); looked = 0; big = [t for t in T if t['whole'] and t['n'] >= 200]; S = swings(); st = [t for t in big if t['steady']]
    print('%d fired deep dips on %d days; %d of 200 s or more with both ends seen on %d days | STEADY, the beat never swung: %d on %d days (beat %.1f to %.1f a second, middle light %.0f) | bottom within 51 s of the end, no climb to read: %d | swings read here: %d on %d days | lowest beat at the reader\'s own floor of 1.5: %d' % (len(T), len({t['day'] for t in T}), len(big), len({t['day'] for t in big}), len(st), len({t['day'] for t in st}), min(t['low'] for t in st), max(t['top'] for t in st), np.median([t['light'] for t in st]), sum(not t['steady'] and t['n'] - t['low_at'] <= 51 for t in big), len(S), len({t['day'] for t in S}), sum(t['rail'] for t in S)))
    SETS = (('the first 104 pointings', [t for t in S if not t['new']]), ('the 1,705 new ones', [t for t in S if t['new']]), ('all', S), ('all, ending in a jump of x1.5 or more in 10 s', [t for t in S if t['jump'] >= 1.5]), ('all, bottoms under 4', [t for t in S if t['low'] < 4]))
    print('\nTHE BEAT AT THE RELEASE, one vote a day: middle, spread over days | the same for the start, the bottom | release over start | release over bottom | power of the start in the release, of the bottom, both in one fit')
    for tag, V in SETS:
        d = [t['day'] for t in V]; a, b, c = (votes([t[k] for t in V], d) for k in ('top', 'start', 'low')); la, lb, lc = np.log(a), np.log(b), np.log(c); X = np.column_stack([np.ones(len(a)), lb, lc]); B = np.linalg.lstsq(X, la, rcond=None)[0]; Q = np.array([np.linalg.lstsq(X[i], la[i], rcond=None)[0][1:] for i in (g.integers(0, len(a), len(a)) for _ in range(3000))]); one = [np.polyfit(z, la, 1)[0] for z in (lb, lc)]; looked += 7
        print('   %-46s %3d dips, %3d days | %.2f, x%.2f | %.2f, x%.2f | %.2f, x%.2f | %.2f, x%.2f | %.2f, x%.2f | %+.2f | %+.2f | start %+.2f [%+.2f, %+.2f], bottom %+.2f [%+.2f, %+.2f] (days redrawn, interval not proven)' % (tag, len(V), len(a), np.median(a), sx(a), np.median(b), sx(b), np.median(c), sx(c), np.median(a / b), sx(a / b), np.median(a / c), sx(a / c), *one, B[1], *np.quantile(Q[:, 0], [.025, .975]), B[2], *np.quantile(Q[:, 1], [.025, .975])))
    print('\nWHAT THE RELEASE BEAT FOLLOWS over days: rank (shuffled days as strong) | with the start held even | with the start and the bottom held even')
    for tag, V in (SETS[0], SETS[1], SETS[2]):
        d = [t['day'] for t in V]; a = votes([t['top'] for t in V], d); print('  ' + tag)
        cols = {'start of the dip': [t['start'] for t in V], 'bottom': [t['low'] for t in V], 'light outside the dips': [t['out'] for t in V], 'middle light of the dip': [t['light'] for t in V], 'least light': [t['least'] for t in V], 'length': [t['n'] for t in V], 'seconds of climb': [t['n'] - t['low_at'] for t in V], 'hardness at the bottom': [t['hard'] for t in V], 'date': d, 'detectors on': [t['on'] for t in V]}; C = {k: votes(v, d) for k, v in cols.items()}
        for k, x in C.items(): o = np.isfinite(x); looked += 3; r = price(x[o], a[o], g); h1 = held(x[o], a[o], [C['start of the dip'][o]], g) if k != 'start of the dip' else held(x[o], a[o], [C['bottom'][o]], g); h2 = held(x[o], a[o], [C['start of the dip'][o], C['bottom'][o]], g) if k not in ('start of the dip', 'bottom') else (np.nan, np.nan); print('     %-26s %+.2f (%.4f) on %3d days | %s %+.2f (%.4f) | %s' % (k, *r, o.sum(), 'bottom held' if k == 'start of the dip' else 'start held ', *h1, '%+.2f (%.4f)' % h2 if np.isfinite(h2[0]) else '-'))
    print('\nIS THE RELEASE SPECIAL? the same ratio at random moments of the same climbs (each dip stopped anywhere from 45 s after its bottom to its end), 400 sets; as tight = share of sets with a spread as small')
    for tag, V in SETS:
        d = np.array([t['day'] for t in V]); Y = [smooth(t['nu']) for t in V]; real = {k: sx(votes([t['top'] / z for t, z in zip(V, Z)], d)) for k, Z in (('height alone', np.ones(len(V))), ('over the start', [t['start'] for t in V]), ('over the bottom', [t['low'] for t in V]))}; made = {k: [] for k in real}
        for _ in range(400):
            m = [int(g.integers(t['low_at'] + 45, t['n'] + 1)) for t in V]; v = np.array([np.median(y[max(e - 25, 0):max(e - 10, 1)]) for y, e in zip(Y, m)])
            for k, Z in (('height alone', np.ones(len(V))), ('over the start', np.array([t['start'] for t in V])), ('over the bottom', np.array([t['low'] for t in V]))): made[k].append(sx(votes(v / Z, d)))
        looked += 3; print('   %-46s ' % tag + ' | '.join('%s x%.2f, random moments x%.2f, as tight %.4f' % (k, real[k], np.median(z), np.mean(np.array(z) <= real[k])) for k, z in made.items()))
    print('\nINSIDE ONE DAY, pairs of dips whose starts differ by 10% or more: does the one that began at the higher beat let go at the higher beat? and the same for the bottom')
    for tag, V in (SETS[0], SETS[1], SETS[2]):
        for k in ('start', 'low'):
            P = {}
            for i, x in enumerate(V):
                for y in V[i + 1:]:
                    if x['day'] == y['day'] and abs(np.log(x[k] / y[k])) > .1 and x['top'] != y['top']: P.setdefault(x['day'], []).append((x[k] > y[k]) == (x['top'] > y['top']))
            m = np.array([np.mean(p) for p in P.values()]); z = np.array([np.mean(m if s is None else np.where(s, m, 1 - m)) for s in [None] + [g.random(len(m)) < .5 for _ in range(4000)]]); looked += 1; print('   %-26s %-6s %3d pairs on %2d days: yes on %.2f of them, one vote a day; days flipped at random as far from half %.4f' % (tag, 'start' if k == 'start' else 'bottom', sum(map(len, P.values())), len(m), z[0], np.mean(abs(z[1:] - .5) >= abs(z[0] - .5) - 1e-9)))
    print('\nEACH DAY: dips | start, bottom, release (middles) | release over start | light outside'); d = np.array([t['day'] for t in S])
    print('   ' + '\n   '.join(' || '.join(x[i:i + 3]) for x in [['%d %2d | %4.1f %4.1f %4.1f | %.2f | %5.0f' % (u, (d == u).sum(), *(np.median([t[k] for t in S if t['day'] == u]) for k in ('start', 'low', 'top')), np.median([t['top'] / t['start'] for t in S if t['day'] == u]), np.median([t['out'] for t in S if t['day'] == u])) for u in sorted(set(d))]] for i in range(0, len(x), 3)))
    print('\nthings looked at: %d' % looked)
