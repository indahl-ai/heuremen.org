# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

None
import hashlib, os, sys, collections, warnings
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS'): os.environ[_k] = '1'
import numpy as np
warnings.filterwarnings('ignore'); H_ = os.path.dirname(os.path.abspath(__file__)); H_ = H_ if os.path.exists(H_ + '/nodrop.py') else os.path.expanduser('~/repo/DISCO/holes'); sys.path.insert(0, H_); from nodrop import ledger
SRC = os.path.expanduser('~/repo/checks/reads_seat/tls_spread.py'); mode = (sys.argv[1:] or ['read'])[0]; NAMES = ('log-straight', 'curve', 'stretched', 'straight'); CH = ('aachen', 'boston', 'fez', 'kingston', 'marrakesh', 'phoenix', 'pittsburgh')
TAU, BET = [v.ravel() for v in np.meshgrid(np.exp(np.linspace(np.log(3), np.log(6000), 160)), np.linspace(.4, 4, 46))]
def fade(ts, C): m = np.exp(-(ts[:, None] / TAU) ** BET); i = ((C ** 2).sum(1)[:, None] - 2 * C @ m + (m ** 2).sum(0)).argmin(1); return TAU[i], BET[i]
def fills(t, ts, C):
    None
    C = np.atleast_2d(C); y = np.log(np.maximum(C, 1e-3)); hi = int(np.clip(np.searchsorted(ts, t), 1, len(ts) - 1)); lo = hi - 1; x = [lo - 1 if lo >= 1 else hi + 1, lo, hi]; a, b = fade(ts, C); f = np.clip((t - ts[lo]) / (ts[hi] - ts[lo]), 0, 1)
    return np.stack([np.exp(y[:, lo] + f * (y[:, hi] - y[:, lo])), np.exp(sum(y[:, n] * np.prod([(t - ts[m]) / (ts[n] - ts[m]) for m in x if m != n]) for n in x)), np.exp(-(t / a) ** b), C[:, lo] + f * (C[:, hi] - C[:, lo])], 1)
def pack(r): r['k'], r['kn'] = np.array([p[0] for p in r['per']]), np.array([p[1] for p in r['per']]); r['C'], r['Cn'] = np.array([p[2] for p in r['per']]), np.array([p[3] for p in r['per']]); r['F'] = fills(r['t'], r['ts'], r['C']); return r
def load():
    s = open(SRC).read(); print('reader: tls_spread.py %s | this script %s' % (hashlib.sha256(s.encode()).hexdigest()[:16], hashlib.sha256(open(os.path.abspath(__file__), 'rb').read()).hexdigest()[:16]))
    def one(a, b):
        nonlocal s; assert s.count(a) == 1, (s.count(a), a[:60]); s = s.replace(a, b)
    one('if n not in (9,32) or', 'if n not in (9,16,24,32) or')
    one("            idle=np.exp(np.interp(t,ts,np.log(np.maximum(cw,1e-3))))\n            if idle<0.15: continue\n            per.append(abs(H('K%d'%k)[w]/T0[w])/idle)\n", "            per.append((abs(H('K%d'%k)[w]/T0[w]), NO('K%d'%k)[w]/abs(T0[w])**2, cw, np.array([NO('T%d'%int(tt))[w]/abs(T0[w])**2 for tt in ts]), abs(T0[w])))\n")
    one("    H=lambda a:(2*lv[a+'|X']-1)", "    NO=lambda a:sum(4*np.var(np.real((A[a+'|'+q]-c0)*np.conj(dd))/np.abs(dd)**2,axis=0)/len(A[a+'|'+q]) for q in 'XY')\n    H=lambda a:(2*lv[a+'|X']-1)")
    one('if per: rows.append(dict(chip=chip,run=run,n=n,per=per,kinds=kinds))', 'if per: rows.append(dict(chip=chip,run=run,n=n,per=per,kinds=kinds,ts=ts,t=t,stretch=P[chip]))')
    s = s.split("print('runs read %d'")[0]; G = {'__name__': 'x', '__file__': SRC}; exec(compile(s, 'tls_spread.py', 'exec'), G); return [pack(r) for r in G['rows']]
def boot(rm, g): rm = np.array(rm); return '%.3f [%.3f, %.3f]' % (np.median(rm), *np.percentile(np.median(rm[g.integers(0, len(rm), (4000, len(rm)))], 1), [2.5, 97.5]))
def perclock(rr, cut):
    None
    out = [[] for _ in NAMES]
    for r in rr:
        F, k = r['F'], r['k']; u = F[:, 0] >= .15 if cut else np.full(len(k), True)
        for j in range(4):
            if u.any(): out[j].append(np.median(k[u] / F[u, j]))
    return out
def f412(rr):
    None
    v = []
    for r in rr: u = np.array([q != 'near' for q in r['kinds']]); v += list((r['k'] / fills(r['t'] / r['stretch'], r['ts'], r['C'])[:, 0])[u])
    return np.median(v) if v else np.nan
def part(r, u): return dict(r, k=r['k'][u], kn=r['kn'][u], C=r['C'][u], Cn=r['Cn'][u])
def rms(r):
    None
    k = np.sqrt(max(np.mean(r['k'] ** 2 - r['kn']), 1e-6)); c = np.sqrt(np.maximum(np.mean(r['C'] ** 2 - r['Cn'], 0), 1e-6)); return k / c[0], c / c[0]
if __name__ == '__main__':
    g = np.random.default_rng(20261220)
    if mode == 'read':
        rows = load(); print('Kept after N pulses over the same wait, median over runs [95% over runs, interval not proven]. Ordinary reading: idle fades along a curve, and a straight fill between far-apart waits reads that curve too low or too high.')
        T = {c: {} for c in CH}
        for n in (9, 16, 24, 32):
            print('\nAFTER %d PULSES' % n); rn = [r for r in rows if r['n'] == n]; ids = [(r['chip'], r['run'], i) for r in rn for i in range(len(r['per']))]; low = sum((r['F'][:, 0] < .15).sum() for r in rn)
            ledger('%d pulses, clock-runs' % n, ids, ids, {}, show=True); print('  of these, F498\'s own cut leaves out %d (read beside as "as filed")' % low)
            for c in CH:
                rr = [r for r in rn if r['chip'] == c]
                if not rr: continue
                t, ts = rr[0]['t'], max((r['ts'] for r in rr), key=len); reach = [r for r in rr if len(r['ts']) == len(ts)]; F, E = perclock(rr, True), perclock(rr, False); hi = int(np.clip(np.searchsorted(ts, t), 1, len(ts) - 1)); Q = [rms(r) for r in rr]; W = [[] for _ in NAMES]
                for r, (k, cv) in zip(rr, Q):
                    for j, v in enumerate(fills(r['t'], r['ts'], cv)[0]): W[j].append(k / v)
                past = [r for r in rr if r['ts'][-1] >= t]; later = [np.median(r['k'] / r['C'][:, int(np.searchsorted(r['ts'], t))]) for r in past]; near = int(np.argmin(np.abs(ts - t))); m = [np.median(v) for v in E + W]
                print('  %-10s %2d runs, %4d clock-runs, %5.1f us (waits %d and %d)%s' % (c, len(rr), sum(len(r['per']) for r in rr), t, ts[hi - 1], ts[hi], '' if len(past) == len(rr) else ' | %d of these runs have no wait past %d us: there F498 divides by the last wait' % (len(rr) - len(past), min(r['ts'][-1] for r in rr))))
                print('     clock by clock, as filed       ' + ' | '.join('%s %s' % (a, boot(v, g)) for a, v in zip(NAMES, F)))
                print('     clock by clock, every clock    ' + ' | '.join('%s %s' % (a, boot(v, g)) for a, v in zip(NAMES, E)))
                print('     whole run, noise floor off     ' + ' | '.join('%s %s' % (a, boot(v, g)) for a, v in zip(NAMES, W)))
                T[c][n] = (boot(W[1], g), W[0], later)
                far = [part(r, np.array([q != 'near' for q in r['kinds']])) for r in rr]; far = [r for r in far if len(r['k']) > 4]; W2 = [[k / fills(r['t'], r['ts'], cv)[0][j] for r in far for k, cv in [rms(r)]] for j in (0, 1)]
                print('     clocks with no pulsed neighbor: F412\'s own way %.3f | whole run, noise floor off: %s' % (f412(rr), ' | '.join('%s %s' % (a, boot(v, g)) for a, v in zip(NAMES, W2)) if far else 'none'))
                print('     no fill: over the later wait %s%s | across fills and rulers, every clock in: %.2f to %.2f, %s' % (boot(later, g), ' | over the wait %.1f us away %s' % (abs(ts[near] - t), boot([np.median(r['k'] / r['C'][:, near]) for r in reach], g)) if abs(ts[near] - t) <= 1 else '', min(m), max(m), 'the sign holds' if max(m) < 1 or min(m) > 1 else 'the sign turns on the fill or the ruler'))
        print('\nONE LINE A CHIP, on the ruler the plants favor (whole run, every clock, noise floor off, curve through three measured waits): kept over the same wait')
        for c in CH: print('  %-10s %s%s' % (c, ' | '.join('%d pulses %s' % (n, v[0]) for n, v in sorted(T[c].items())), ' | its idle comes back up between 30 and 60 us, so no fill stands there: can\'t tell from 16 on' if c == 'phoenix' else ''))
    if mode == 'plant':
        rows = load(); print('\nPLANTED: every clock given its own idle curve and a known share kept after 32 pulses, at the real waits, clocks and counting noise; 100 sets. What each fill calls it, middle over sets (5 to 95 in 100).')
        SHAPE = {'plain fade': lambda u, a, b: np.exp(-u / a), 'its own stretched fade': lambda u, a, b: np.exp(-(u / a) ** b), 'bends down (fade times a bell)': lambda u, a, b: np.exp(-u / (2 * a) - (u / (1.4 * a)) ** 2), 'swings (fade times a slow beat)': lambda u, a, b: np.exp(-u / a) * np.abs(np.cos(np.pi * u / 260))}
        for c in ('fez', 'kingston', 'marrakesh', 'pittsburgh', 'aachen', 'boston'):
            rr = [r for r in rows if r['chip'] == c and r['n'] == 32]
            for nm, f in SHAPE.items():
                for kept in (1., .9):
                    S = []
                    for s in range(100):
                        h = np.random.default_rng([s, len(nm), int(100 * kept)]); fake = []; z = lambda v, no: np.abs(v + np.sqrt(no / 2) * (h.normal(size=np.shape(v)) + 1j * h.normal(size=np.shape(v))))
                        for r in rr: a, b = fade(r['ts'], r['C']); a = np.minimum(a, 400); C = z(np.stack([f(u, a, b) for u in r['ts']], 1), r['Cn']); k = z(kept * f(r['t'], a, b), r['kn']); fake.append(dict(t=r['t'], ts=r['ts'], C=C / C[:, :1], Cn=r['Cn'], k=k / C[:, 0], kn=r['kn'], kinds=r['kinds'], stretch=r['stretch'])); fake[-1]['F'] = fills(r['t'], r['ts'], fake[-1]['C'])
                        W = np.median([k / fills(r['t'], r['ts'], cv)[0] for r in fake for k, cv in [rms(r)]], 0); S.append([np.median(v) for v in perclock(fake, False)] + [np.median(perclock(fake, True)[0])] + list(W) + [f412(fake)])
                    S = np.array(S); q = lambda j: '%.2f (%.2f to %.2f)' % (np.median(S[:, j]), *np.quantile(S[:, j], (.05, .95)))
                    print('  %-10s %-32s kept %.2f | every clock: %s | F498 as filed %s | F412\'s own way %s | whole run, floor off: %s' % (c, nm, kept, ', '.join('%s %s' % (NAMES[j], q(j)) for j in range(4)), q(4), q(9), ', '.join('%s %s' % (NAMES[j], q(5 + j)) for j in range(4))), flush=True)
