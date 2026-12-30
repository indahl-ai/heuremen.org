# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

None
import functools, hashlib, json, os, sys, warnings; warnings.filterwarnings('ignore')
os.environ.setdefault('OMP_NUM_THREADS', '1')
from concurrent.futures import ProcessPoolExecutor
import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); W = H + '/raw/grs1915/xte/'; mode = sys.argv[1] if __name__ == '__main__' else ''; CORES = int(sys.argv[2]) if __name__ == '__main__' and len(sys.argv) > 2 else 4
FOLDS = ('', 'more/', 'unseen/', 'all/'); USES = ('grs1915_whole.py', 'xte_loader.py', 'fits_lite.py', 'grs1915_dips.py', 'grs1915_unseen.py', 'grs1915_marks.py', 'grs1915_flares.py', 'grs1915_fired.py'); FS = 128; gone = [f for f in USES if not os.path.exists(H + '/' + f)]; assert not gone, 'scripts this reader needs are not here: %s' % gone
text = lambda f: open(H + '/' + f, encoding='utf-8').read(); sha = lambda f: hashlib.sha256(text(f).encode()).hexdigest()[:16]
def lib(f, *swap):
    a = sys.argv; sys.argv = ['x', 'none', '']; s = text(f)
    for x, y in swap: assert s.count(x) == 1, (f, x); s = s.replace(x, y)
    N = {'__file__': H + '/' + f, '__name__': 'x'}; exec(s, N); sys.argv = a; return N
lib('fits_lite.py')['stand_in'](); L = lib('xte_loader.py'); spans = lib('grs1915_fired.py')['spans']; LOADER = sha('xte_loader.py') + ' ' + sha('fits_lite.py')
def all_of(): return [(f, o) for f in FOLDS if os.path.isdir(W + f + 'obs') for o in sorted(os.listdir(W + f + 'obs'))]
@functools.lru_cache(None)
def reader(f):
    None
    N = lib('grs1915_unseen.py', ('xte/unseen/', 'xte/' + f), ("OBS = sorted(os.listdir(U + 'obs')) if os.path.isdir(U + 'obs') else []; DAY0 = {o: zero(o) for o in OBS}", 'OBS = []; DAY0 = {}')); s = text('grs1915_flares.py'); i = s.index('def closing('); exec(s[i:s.index('\ndef ', i + 5)], N); N['light0'], N['spectra0'] = N['G']['light'], N['G']['spectra']; return N
def load(a):
    f, o = a
    try: r = L['load'](W + f + 'obs/', o, W + f + 'cache/')
    except Exception as e: r = (o, 0, 0, 0, 'FAILED %s: %s' % (type(e).__name__, str(e)[:160]))
    ratio = np.nan
    if r[3]: z = np.load(W + f + 'cache/' + o + '.npz'); g = z['ok'].reshape(-1, FS).all(1); P = np.where(z['pcu'] > 5, z['pcu'], 0).sum(0); x = z['fast'].sum(0).reshape(-1, FS).sum(1); k = g & (P > 100); ratio = float(np.median(x[k] / P[k])) if k.any() else np.nan
    return f, *r, ratio
def rows(N, o):
    None
    out, bad = [], []
    for r in N['runs'](o)[2]:
        try: q = N['one']((o, *r)); N['closing'](q, N); out.append(q)
        except Exception as e: bad.append((int(r[0]), int(r[1]), '%s: %s' % (type(e).__name__, str(e)[:100])))
    return out, bad
def stand(N, o, A): S = N['spectra0'](A[2], A[3]); N['G']['light'] = lambda _: A; N['G']['spectra'] = lambda x, ok: S; return S
def read(a):
    f, o = a; N = reader(f); G = N['G']; out = dict(obs=o, fold=f, runs=[], rows=[], bad=[], seen=0)
    try:
        if not os.path.exists(W + f + 'cache/' + o + '.npz'): return out | dict(why='no light file'), None
        N['DAY0'][o] = N['zero'](o); A = N['light0'](o); F, s, x, ok, on = A; out['t0'] = float(N['day'](o, 0)); out['n'] = len(F); V = spans(np.isfinite(F)); out['seen'] = int(np.isfinite(F).sum())
        if not V: return out | dict(why='no second on the hole'), None
        S = stand(N, o, A); nu, sc = np.full(len(F), np.nan, np.float32), np.full(len(F), np.nan, np.float32)
        for i, j in V:
            if j - i >= 20: nu[i:j], sc[i:j] = G['ridge'](*S, i, j)
        out['rows'], out['bad'] = rows(N, o); out['runs'] = [list(v) for v in V]; out['on'] = float(np.median(on[np.isfinite(F)])); c = lambda v: np.concatenate([v[i:j] for i, j in V]).astype(np.float32)
        return out, dict(F=c(F), nu=c(nu), sc=c(sc), b0=c(s[0]), b1=c(s[1]), b2=c(s[2]), on=c(on), s_nu=np.concatenate([np.array(r['_nu'], np.float32) for r in out['rows']] or [np.zeros(0, np.float32)]))
    except Exception as e: return out | dict(why='FAILED %s: %s' % (type(e).__name__, str(e)[:160])), None
def thin(a):
    None
    f, o, k, seed = a; N = reader(f); N['DAY0'][o] = N['zero'](o); F, s, x, ok, on = N['light0'](o); g = np.random.default_rng(seed); p = np.minimum(k / on, 1); y = g.binomial(np.round(x).astype(int), np.repeat(p, FS)).astype(np.float32); f1 = y.reshape(-1, FS).sum(1) / np.minimum(on, k); F1 = np.where(np.isfinite(F), f1, np.nan); stand(N, o, (F1, s * (F1 / F), y, ok, np.minimum(on, k))); R, bad = rows(N, o); return f, o, k, float(np.median(on[np.isfinite(F)])), [{u: r[u] for u in ('a', 'b', 'cut', 'sure', 'low_pitch', 'open', 'spike_s', 'low_at', 'jump')} for r in R]
fired = lambda r: r['spike_s'] - r['a'] >= 100 and r['sure'] >= .6 and r['cut'] not in ('end', 'both') and not r['open']
if mode == 'load':
    J = all_of()
    with ProcessPoolExecutor(CORES) as p: R = list(p.map(load, J, chunksize=4))
    for f in FOLDS: os.makedirs(W + f + 'cache', exist_ok=True); open(W + f + 'cache/MADE_BY.txt', 'w').write(LOADER)
    json.dump(R, open(W + 'whole_loaded.json', 'w')); g = [r for r in R if r[4]]; q = np.array([r[6] for r in g]); print('%d pointings, %d with fast light: %.0f s on the slow light curve, %.0f s on the fast one; fast counts over slow ones: middle %.3f, 98 of 100 between %.3f and %.3f' % (len(R), len(g), sum(r[3] for r in R), sum(r[4] for r in R), np.nanmedian(q), *np.nanquantile(q, [.01, .99])))
    print('\nNOT READ, %d:' % (len(R) - len(g))); [print('   %s%s: %s (%d s of slow light)' % (r[0], r[1], r[5], r[3])) for r in R if not r[4]]
    print('\nFAST COUNTS OFF BY MORE THAN 4 IN 100 FROM THE SLOW ONES:'); [print('   %s%s: %.3f, %s' % (r[0], r[1], r[6], r[5])) for r in g if not abs(r[6] - 1) < .04]
if mode == 'read':
    J = all_of(); assert all(open(W + f + 'cache/MADE_BY.txt').read() == LOADER for f in FOLDS), 'the light files were made by another loader: run load first'
    r, z = read(('', '50703-01-36-01')); assert z and len(r['rows']) > 3, 'one pointing first, and it would not read: %s' % r.get('why')
    with ProcessPoolExecutor(CORES) as p: R = list(p.map(read, J, chunksize=2))
    lost = [r for r, z in R if 'FAILED' in r.get('why', '')]; [print('   %s%s: %s' % (r['fold'], r['obs'], r['why'])) for r in lost[:20]]; assert len(lost) < 20, '%d pointings failed' % len(lost)
    R.sort(key=lambda r: r[0].get('t0', 9e9)); at = ns = 0; A = {k: [] for k in ('F', 'nu', 'sc', 'b0', 'b1', 'b2', 'on', 's_nu')}
    for r, z in R:
        r['at'] = at
        if z: [A[k].append(z[k]) for k in A]; at += len(z['F'])
        for q in r['rows']: q['nu_at'] = ns; ns += len(q['_nu']); [q.pop(k) for k in ('_nu', '_L', 'spike_day')]
    np.savez_compressed(W + 'whole.npz', **{k: np.concatenate(v) for k, v in A.items()}); json.dump(dict(sha={f: sha(f) for f in USES}, pointings=[r for r, _ in R]), open(W + 'whole.json', 'w')); Q = [q for r, _ in R for q in r['rows']]
    print('%d pointings, %d with light on the hole, %d s | %d quiet stretches, %d of them fired | stretches that would not read: %d | %s' % (len(R), sum(bool(z) for _, z in R), at, len(Q), sum(map(fired, Q)), sum(len(r['bad']) for r, _ in R), ' '.join('%s %s' % (f, sha(f)) for f in USES))); [print('   %s%s: %s' % (r['fold'], r['obs'], r['why'])) for r, _ in R if 'why' in r]; [print('   would not read: %s %s' % (r['obs'], b)) for r, _ in R for b in r['bad']]
if mode == 'fewer':
    D = json.load(open(W + 'whole.json')); P = [r for r in D['pointings'] if r['fold'] != 'all/' and any(fired(q) for q in r['rows'])]; J = [(r['fold'], r['obs'], k, 7 * i + k) for i, r in enumerate(P) for k in (3, 2, 1) if r['on'] > k]
    with ProcessPoolExecutor(CORES) as p: R = list(p.map(thin, J, chunksize=1))
    json.dump(R, open(W + 'whole_fewer.json', 'w')); full = {(r['fold'], r['obs']): r['rows'] for r in P}; print('%d pointings with a fired dip, thinned; each dip of the full read looked for again' % len(P))
    for tag, pick in (('deep dips (sank under 5.5)', lambda q: fired(q) and q['low_pitch'] < 5.5), ('quiet stretches that fired', lambda q: fired(q) and q['low_pitch'] >= 5.5), ('100 s or more with no beat standing', lambda q: q['spike_s'] - q['a'] >= 100 and q['sure'] < .6 and q['cut'] not in ('end', 'both') and not q['open'])):
        for k in (3, 2, 1):
            n = hit = fire = side = 0; off = []; share = []
            for f, o, kk, on, S in R:
                if kk != k: continue
                for q in filter(pick, full[(f, o)]):
                    n += 1; m = [s for s in S if min(s['b'], q['b']) - max(s['a'], q['a']) > .6 * (q['b'] - q['a'])]
                    if m: hit += 1; fire += fired(m[0]); side += (m[0]['low_pitch'] < 5.5) == (q['low_pitch'] < 5.5); off.append(np.log(m[0]['low_pitch'] / q['low_pitch'])); share.append(m[0]['sure'] - q['sure'])
            if n: print('   %-38s kept to %d detector%s: %3d of them, found again %3d, called fired %3d, same side of 5.5 %3d | lowest pitch off by %+.1f in 100 in the middle, half within %.1f, 9 in 10 within %.1f | share of seconds the beat stands %+.2f' % (tag, k, ' ' if k == 1 else 's', n, hit, fire, side, 100 * np.median(off), 100 * np.quantile(np.abs(off), .5), 100 * np.quantile(np.abs(off), .9), np.median(share)))
if mode == 'same':
    D = json.load(open(W + 'whole.json')); bad = {f: (D['sha'][f], sha(f)) for f in USES if D['sha'][f] != sha(f)}; print('scripts that made whole.json against the ones here: %s' % ('all %d the same' % len(USES) if not bad else 'NOT THE SAME: %s' % bad)); T = lib('grs1915_watch.py')['dips'](); N = {(r['fold'], r['obs'], q['a']): q for r in D['pointings'] if r['fold'] != 'all/' for q in r['rows']}; off = []; K = ('b', 'cut', 'sec', 'beats', 'low_pitch', 'low_at', 'end_pitch', 'low_light', 'spike', 'hard', 'sure', 'jump', 'open', 'spike_s')
    for r in T:
        q = N.get((r['fold'], r['obs'], r['a'])); off += [(r['obs'], r['a'], 'missing')] if q is None else [(r['obs'], r['a'], k, r[k], q[k]) for k in K if (r[k] != q[k] if isinstance(r[k], (str, bool, int)) else not np.isclose(r[k], q[k], rtol=1e-6, atol=1e-9))]
    print('%d quiet stretches read on the first machine, %d on this one: %d numbers compared, %d not the same %s' % (len(T), len(N), len(T) * len(K), len(off), off[:12] if off else ''))
