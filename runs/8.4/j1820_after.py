# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

None
import os, sys, hashlib, types
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS'): os.environ[_k] = '1'
import multiprocessing
from concurrent.futures import ProcessPoolExecutor
import numpy as np
H = os.path.expanduser('~/repo/DISCO/holes'); W = H + '/j1820_switch.py'; HASH = '54cac0e47a8bc91b'
src = open(W, 'rb').read(); assert hashlib.sha256(src).hexdigest()[:16] == HASH, 'j1820_switch.py is not the filed one'
S = types.ModuleType('switch'); S.__file__ = W; sys.modules['switch'] = S; a_ = sys.argv; sys.argv = ['x', 'none']; exec(compile(src.decode(), W, 'exec'), S.__dict__); sys.argv = a_
VISITS = tuple('12001202%02d' % k for k in range(1, 13)); VISITS = ('1200120199',) + VISITS; FILED = ('1200120198',)
S.OBS = VISITS; S.GROUPS = dict(S.GROUPS, **{o: (0, 1, 2, 3, 4, 5, 6) for o in VISITS})
OLD = S.OUT; NEW = H + '/raw/j1820_after/'; BANDS = ((.5, 1), (1, 2), (2, 3), (3, 5), (5, 10))
def counted(a): S.OUT = NEW; return S.count(a)
def visit(o):
    S.OUT = OLD if o in FILED else NEW; R, d = S.stretches(o); return o, R, d
if __name__ == '__main__':
    mode = sys.argv[1]; fork = multiprocessing.get_context('fork')
    if mode == 'fetch': S.fetch(sys.argv[2])
    if mode == 'count':
        import glob
        for o in VISITS:
            if len(glob.glob(NEW + 'group_%s_*.npz' % o)) == 7: continue
            h = []
            for m in S.GROUPS[o]: E = S.events(sys.argv[2] + '/' + o + '/' + S.FILE % (o, m)); h.append(next(E))
            t0 = min(np.floor(float(x['TSTART'])) for x in h) - 2; N = int((max(float(x['TSTOP']) for x in h) - t0 + 4) / S.DT)
            with ProcessPoolExecutor(4, mp_context=fork) as p:
                for r in p.map(counted, [(o, sys.argv[2], m, (t0, N)) for m in S.GROUPS[o]]): print(*r[:4], r[-1], flush=True)
    if mode == 'read':
        with ProcessPoolExecutor(3, mp_context=fork) as p: A = list(p.map(visit, FILED + VISITS))
        print('MAXI J1820+070 after the switch, read with j1820_switch.py %s. Known answer first: 7 July again, its beat-is-back hours (filed 86 +- 5 ms at 2 to 3 a second)' % HASH)
        print('wait = soft light behind hard light, ms at the middle pitch [95 in 100 over 16 s stretches, interval not proven]; step = share of the two lights swinging together; soft, hard = strength, % a root(cycle a second)')
        for o, R, d in A:
            on, bad = np.flatnonzero(R['whole'] == 1), np.flatnonzero(R['whole'] != 1)
            if o in FILED: on = on[R['t'][on] >= 58306.55]
            print('\n%s | LEDGER 16 s stretches: %d on file = %d used + %d kept apart (a packet lost in every group, or at the ceiling), %d s on target%s' % (o, len(R['t']), (R['whole'] == 1).sum(), len(bad), d['on_target'], '; only the hours after 58306.55 here' if o in FILED else ''))
            for nm, k in (('used', on), ('kept apart', bad)):
                if len(k) < 4: print('   %s: %d stretches, too few to draw again' % (nm, len(k))) if len(k) else None; continue
                print('   %s: MJD %.2f to %.2f, %d stretches | light %.0f | hard over soft light %.4f' % (nm, R['t'][k].min(), R['t'][k].max(), len(k), np.nanmean(R['mid'][k]), np.nanmean(R['hard'][k]) / np.nanmean(R['mid'][k])))
                for lo, up in BANDS:
                    if not np.isfinite(R['LH'][k][:, 0]).sum() > 3: print('      no two whole groups at once'); break
                    r = S.lag(R, k, lo, up); print('      %4.1f to %4.1f a second: wait %+6.0f ms [%+.0f, %+.0f] | turn %+.3f of a cycle, error %.3f | step %.2f | soft %.2f hard %.2f' % (lo, up, r['ms'], r['lo'], r['hi'], r['turn'], r['err'], r['step'], r['soft'], r['hard']))
        print('no relativity-built number used')
