# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

None
import json, os, sys
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS', 'MKL_NUM_THREADS'): os.environ[_k] = '1'
import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); mode = (sys.argv[1:] or ['read'])[0]; keep = sys.argv; sys.argv = ['x', 'none']; src = open(H + '/ah55_joules.py').read()
for a, b in (('O.append([q3(R[i]) for i in (0, 2, 5)])', 'O.append([q3(R[i]) for i in (4,)])'), ('return key, T[[0, 2, 5]], np.array(O)', 'return key, T[[4]], np.array(O)'), ('R[5], R[3], R[2], R[6], R[7]])', 'R[5], R[4], R[2], R[6], R[7]])'),
             ("def ex(f): d = {'__file__': H + '/' + f, '__name__': 'x'}; exec(compile(open(H + '/' + f).read(), f, 'exec'), d); return d", "def ex(f): d = {'__file__': H + '/' + f, '__name__': 'x'}; t = open(H + '/' + f).read(); t = LEDGER(t) if f == 'ah46_ledger.py' else t; exec(compile(t, f, 'exec'), d); return d")): assert src.count(a) == 1; src = src.replace(a, b)
def LEDGER(t): a = 'a / (got * on * w).sum(1) / .05'; assert t.count(a) == 1; return t.replace(a, 'a / np.maximum((due * pre * w).sum(1) * .05, 1e-12)')
J = {'__file__': H + '/ah55_joules.py', '__name__': 'x', 'LEDGER': LEDGER}; exec(compile(src, 'ah55_joules.py, row 4 swapped', 'exec'), J); sys.argv = keep; COV, HOLD, q3, wide, f3 = (J[k] for k in ('COV', 'HOLD', 'q3', 'wide', 'f3'))
SET = H + '/ah55_dark_set.json'; OUT = 'ah55_dark_cover_out.txt'; NAME = 'ah55-dark-while-held'; SELF = [H + '/fall_days.py', H + '/ah55_dark.py', SET, H + '/ah55_joules.py'] + J['SELF'][2:]; ASK = ('share of what was due while held',)
def plant(a): return J['plant'](a)
def main():
    from concurrent.futures import ProcessPoolExecutor
    if mode in ('practice', 'cover'):
        seeds, m = ((55,), 40) if mode == 'practice' else ((3, 4), 50); W = json.load(open(SET)) if mode == 'cover' else {}
        if mode == 'cover': COV['plan'](NAME, SELF, [('%s, %s' % (k, a), s) for k in HOLD for a in ASK for s in seeds], OUT)
        jobs = [(k, w, s, f, q, m) for k in HOLD for w, s, f in J['CASE'](k) for q in seeds]
        with ProcessPoolExecutor(4) as p: P = list(zip(jobs, p.map(plant, jobs, chunksize=2)))
        print('HOLDS OF KNOWN LENGTH planted on the real days: read less true, and how often the 95%% bracket holds the truth, %d sets a hold' % (m * 12 * len(seeds)))
        for k in HOLD:
            for i, a in enumerate(ASK):
                r = [(j[4], q, T[i]) for j, (_, T, O) in P if j[0] == k for q in O[:, i]]; x = np.array([q[0] - t for _, q, t in r]); nd = np.array([J['need'](q, t) for _, q, t in r])
                if mode == 'practice': W.setdefault(k, {})[a] = float(max(1., np.ceil(10 * np.quantile(nd, .965)) / 10))
                hit = nd <= W[k][a]; print('  %-44s %-32s %+.2f (middle half %+.2f to %+.2f), widened x%.1f, held %.3f' % (k, a, *np.percentile(x, [50, 25, 75]), W[k][a], hit.mean()))
                if mode == 'cover':
                    for s in seeds: u = np.array([z[0] == s for z in r]); COV['record'](NAME, SELF, .95, '%s, %s' % (k, a), int(hit[u].sum()), int(u.sum()), s, OUT, widths=[W[k][a] * (z[1][2] - z[1][1]) for z, b in zip(r, u) if b])
        if mode == 'practice': json.dump(W, open(SET, 'w'), indent=1)
        else: print('standing: %s' % (COV['standing'](NAME, SELF),))
    if mode == 'read':
        W = json.load(open(SET)); ok = COV['proven'](NAME, SELF); D = json.load(open(H + '/raw/ah55/days.json')); SAVE = {}; print('AH55, HOW DARK EACH HOLD IS WHILE IT LASTS. Brackets 95%%, %s on planted holds.' % ('proven' if ok else 'not proven'))
        for k, h in HOLD.items():
            n = h[1]; d = h[0]['LEG'][n]; R, (v, me, ab, rt, ry, re) = J['hold'](k); q = q3(wide(R[4], W[k][ASK[0]])); q[1:] = np.minimum(q[1:], 1); end = J['ex']('fall_days.py')['fall_days'](k, *d['down'], d['x'][h[2]][0], rt, ry, 'mJy')
            print('  %-44s while held: %s of what was due is missing | over the whole fall on file, day 0 to day %.0f: %s%s' % (k, f3(q), end, f3(D[k]['of_due']), ' | no visit inside the stretch' if h[8] else '')); SAVE[k] = dict(dark=[float(z) for z in q], last_day=float(end), whole_fall=D[k]['of_due'], proven=bool(ok))
        json.dump(SAVE, open(H + '/raw/ah55/dark.json', 'w'), indent=1)
if __name__ == '__main__': main()
