# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

""
import json, os, sys
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS', 'MKL_NUM_THREADS'): os.environ[_k] = '1'
import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); mode = (sys.argv[1:] or ['read'])[0]; keep = sys.argv; sys.argv = ['x', 'none']; src = open(H + '/ah55_joules.py').read()
for a, b in (('O.append([q3(R[i]) for i in (0, 2, 5)])', 'O.append([q3(R[i]) for i in (3, 4)])'), ('return key, T[[0, 2, 5]], np.array(O)', 'return key, T[[3, 4]], np.array(O)')): assert src.count(a) == 1; src = src.replace(a, b)
J = {'__file__': H + '/ah55_joules.py', '__name__': 'x'}; exec(compile(src, 'ah55_joules.py, rows 3 and 4', 'exec'), J); sys.argv = keep; COV, HOLD, q3, wide, f3 = (J[k] for k in ('COV', 'HOLD', 'q3', 'wide', 'f3'))
SET = H + '/ah55_days_set.json'; OUT = 'ah55_days_cover_out.txt'; NAME = 'ah55-days-held'; SELF = [H + '/ah55_days.py', SET, H + '/ah55_joules.py'] + J['SELF'][2:]; ASK = ('days to the line', 'share of what was due')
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
                hit = nd <= W[k][a]; print('  %-44s %-22s %+.2f (middle half %+.2f to %+.2f), widened x%.1f, held %.3f' % (k, a, *np.percentile(x, [50, 25, 75]), W[k][a], hit.mean()))
                if mode == 'cover':
                    for s in seeds: u = np.array([z[0] == s for z in r]); COV['record'](NAME, SELF, .95, '%s, %s' % (k, a), int(hit[u].sum()), int(u.sum()), s, OUT, widths=[W[k][a] * (z[1][2] - z[1][1]) for z, b in zip(r, u) if b])
        if mode == 'practice': json.dump(W, open(SET, 'w'), indent=1)
        else: print('standing: %s' % (COV['standing'](NAME, SELF),))
    if mode == 'read':
        W = json.load(open(SET)); ok = COV['proven'](NAME, SELF); SAVE = {}; print('AH55, HOW LONG EACH HOLD LASTS. From the flicker\'s return to the day the wave is back on its own way-up line; brackets 95%%, %s on planted holds.' % ('proven' if ok else 'not proven'))
        for k, h in HOLD.items():
            n = h[1]; d = h[0]['LEG'][n]; R = J['hold'](k)[0]; days, due = q3(np.maximum(wide(R[3], W[k][ASK[0]]), 0)), q3(wide(R[4], W[k][ASK[1]])); own = [J['beats'](n, d['down'][0] + z) for z in days]; names = list(J['clock'](n)); b = {c: [float(q[i]) for q in own] for i, c in enumerate(names)}
            print('  %-44s %s days | %s | kept back %s of what was due%s' % (k, f3(days, '%.1f'), '; '.join('%s thousand own beats, %s' % (f3(b[c], '%.0f'), c) for c in names), f3(due), ' | no visit inside the stretch' if h[8] else '')); SAVE[k] = dict(days=[float(v) for v in days], of_due=[float(v) for v in due], beats=b, proven=bool(ok))
        json.dump(SAVE, open(H + '/raw/ah55/days.json', 'w'), indent=1); print('  The own-beat brackets carry the error on the days only; the beats\' own error is scored apart (ah46_every_row.py).')
if __name__ == '__main__': main()
