# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

None
import json, os, sys
from concurrent.futures import ProcessPoolExecutor
import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); U = H + '/raw/grs1915/xte/more/'; src = open(H + '/grs1915_unseen.py').read(); assert src.count('xte/unseen/') == 1
N = {'__file__': H + '/grs1915_unseen.py', '__name__': 'x'}; sys.argv = sys.argv + ['']; exec(src.replace('xte/unseen/', 'xte/more/'), N); F = {'__file__': H + '/grs1915_more_fetch.py', '__name__': 'x'}; exec(open(H + '/grs1915_more_fetch.py').read(), F)
def load(o):
    try: return N['load'](o)
    except Exception as e: return o, repr(e)[:200]
def runs(o): return N['runs'](o)
def one(a): return N['one'](a)
hard = lambda r: r['sure'] >= .6 and r['low_light'] < 2000
if __name__ == '__main__':
    g = F['groups'](); have = set(N['OBS']); w = [x for x in sys.argv[2:] if x] or ['cycles', 'infrared', 'radio', 'may97']; obs = [o for o in dict.fromkeys(o for k in w for o in g[k]) if o in have]; m = sys.argv[1]
    if m == 'load':
        with ProcessPoolExecutor(4) as p:
            for r in p.map(load, obs): print('%-16s %s' % (r[0], r[1]) if len(r) == 2 else '%-16s starts day %.4f | span %5d s | slow light curve %5d s | fast %5d s | middle %.0f counts/s each | fast over slow counts %.3f' % (r[0], N['day'](r[0], 0), r[1], r[2], r[3], r[6], r[7]), flush=True)
    if m == 'read':
        done = [o for o in obs if os.path.exists(U + 'cache/' + o + '.npz')]
        with ProcessPoolExecutor(4) as p: A = [(o, *r) for o, n, R in p.map(runs, done) for r in R]; R = list(p.map(one, A, chunksize=2))
        f = U + 'dips.json'; old = [r for r in json.load(open(f)) if r['obs'] not in done] if os.path.exists(f) else []; json.dump(old + R, open(f, 'w')); print('%d pointings, %d quiet stretches; the line throw = 174.7 - 31.88 x lowest pitch was fixed before these files were pulled' % (len(done), len(R)))
        for r in R: print('%-16s ends day %.4f | %4d s %-5s | %5.0f beats | lowest %.2f a second (summed %.2f), %4d s before the end | ends at %.1f | light least %4.0f, spike %5.0f, top band over bottom %.3f | beat stands on %3.0f%% of seconds | the line %5.1f mJy' % (r['obs'], r['day'], r['sec'], r['cut'], r['beats'], r['low_pitch'], r['summed_top'], r['climb_s'], r['end_pitch'], r['low_light'], r['spike'], r['hard'], 100 * r['sure'], r['line']))
