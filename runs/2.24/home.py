# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

None
import hashlib, os, sys
import numpy as np
from scipy.optimize import least_squares
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H); import per_unit
Z = os.path.join(H, '..', '..', 'arxiv_one_readout', 'zz_revival'); sys.path.insert(0, Z); import analyze_zz as A
A.HERE = Z
CH = ('fez', 'phoenix'); FG = np.arange(0, 60, .02); SIDE = (('P1', 0, 'b1'), ('P2', 2, 'b2')); SH = 2000; HC = SH // 2; LINE = 2.
def arrows(f, d, u, t):
    None
    a, b, c, e = -u, d, u, -d + 2j * np.pi * f * 1e-3; m, q = (a + e) / 2, np.sqrt((a - e) ** 2 / 4 + b * c + 0j); q = np.where(abs(q) < 1e-12, 1e-12, q); E, C, S = np.exp(m * t), np.cosh(q * t), np.sinh(q * t) / q
    return .5 * E * (C + S * (a - m + b)), .5 * E * (C + S * (e - m + c))
def pop(p0, d, u, t): k = d + u + 1e-12; return u / k + (p0 - u / k) * np.exp(-k * t)
def rates(o1, z0, t):
    None
    fn = lambda p: np.r_[p[2] + (1 - p[2] - p[3]) * pop(1., p[0], p[1], t) - o1, p[2] + (1 - p[2] - p[3]) * pop(0., p[0], p[1], t) - z0]; r = [least_squares(fn, (1 / g, 1e-4, .01, .02), bounds=([1e-5, 0, 0, 0], [1, .5, .4, .4])) for g in (30, 150)]; return min(r, key=lambda x: x.cost).x
def mix(s, e01, e10): return (1 - e01) * s[0] + e10 * s[1], e01 * s[0] + (1 - e10) * s[1]
def length(x, y, v): return np.sqrt(np.maximum(x ** 2 + y ** 2 - v, 0))
def read(D, g, nd=300):
    None
    t = D['t']; vz = (2 - D['zx'] ** 2 - D['zy'] ** 2) / SH; L = length(D['zx'], D['zy'], vz); P = np.hypot(D['px'].sum(0), D['py'].sum(0)); d, u, e01, e10 = rates(D['o1'], D['z0'], t); F = abs(sum(arrows(FG[:, None], d, u, t[None]))); f = FG[((np.sqrt((L * F) ** 2 + 2 / SH) - P) ** 2).sum(1).argmin()]
    out = dict(f=f, T1=1 / d, u=u, e01=e01, e10=e10, L=L)
    for nm, tm in (('dip', 500 / f if f else np.inf), ('home', 1000 / f if f else np.inf)):
        if tm > t[-2]: continue
        k = np.argsort(abs(t - tm))[:3]; k = k[L[k] > 5 * (1 / SH) ** .5]
        if not len(k): continue
        def stat(px, py, n, N=SH): v = lambda q, m: (1 - np.minimum(q ** 2, 1)) / np.maximum(m, 1); a = length(px.sum(0), py.sum(0), 2 / N); w = n / N; X, Y = px / np.maximum(w, 1e-9), py / np.maximum(w, 1e-9); return a, (w * length(X, Y, v(X, n) + v(Y, n))).sum(0)
        seen = stat(D['px'][:, k], D['py'][:, k], D['n'][:, k]); far = stat(D['wx'][:, k], D['wy'][:, k], D['wn'][:, k])[1]; mean = lambda q, l: float((q * l).sum(-1) / (l * l).sum(-1)) if np.ndim(q) == 1 else (q * l).sum(-1) / (l * l).sum(-1); r = dict(k=t[k], alone=mean(seen[0], L[k]), split=mean(seen[1], L[k]), far=mean(far, L[k]), copies=[mean(stat(x[:, k], y[:, k], n[:, k], HC)[1], L[k]) for x, y, n in D['pc']], left=[])
        for tag, (d_, u_, a_, b_) in (('own', (d, u, e01, e10)), ('printed', (1 / D['pr'][1], 0., D['pr'][2], D['pr'][3]))):
            f_ = f if tag == 'own' else FG[((np.sqrt((L * abs(sum(arrows(FG[:, None], d_, u_, t[None])))) ** 2 + 2 / SH) - P) ** 2).sum(1).argmin()]
            s = np.array(mix(arrows(f_, d_, u_, t[k]), a_, b_)); p1 = pop(.5, d_, u_, t[k]); w = np.array([(1 - a_) * (1 - p1) + b_ * p1, a_ * (1 - p1) + (1 - b_) * p1]); q = s * L[k]; no = lambda N: g.normal(size=(nd,) + q.shape) * np.sqrt(w / N); X, Y = q.real + no(HC), q.imag + no(HC); hs = mean(length(X, Y, 2 * w / HC).sum(1), L[k]); r['left'].append([(hs.mean() - c) / hs.std() for c in r['copies']]); X, Y = q.real + no(SH), q.imag + no(SH); lz = np.maximum(L[k] + g.normal(size=(nd, len(k))) * SH ** -.5, .02); al = length(X.sum(1), Y.sum(1), 2 / SH); sp = (length(X, Y, 2 * w / SH)).sum(1); al, sp = mean(al, lz), mean(sp, lz); r[tag] = (al.mean(), al.std(), sp.mean(), sp.std(), (sp - al).std())
        out[nm] = r
    return out
def fake(chip, g, odd=None, miss=.5, scale=None, hop=None, lean=0.):
    None
    J = A.Job('ibm_' + chip); t = np.array(J.taus, float); prs = printed(J, chip); D = []
    for i, r in enumerate(prs):
        f, T1, e01, e10, T2 = r['pr'][0], *r['pr'][1:4], r['T2']; f = (f if np.isfinite(f) else 0.) * (scale or {'fez': 1., 'phoenix': .5}[chip]) * np.exp(.1 * g.normal()); d = np.exp(.2 * g.normal()) / T1; u = d * .01; T2 = T2 * np.exp(.2 * g.normal()); L = .96 * np.exp(-t / T2); ph = 2 * np.pi * g.normal() * 1e-3 * t; bn = lambda p: g.binomial(SH, np.clip(p, 0, 1)) / SH; s = np.array(mix(arrows(f, d, u, t), e01, e10)) * L * np.exp(1j * ph)
        hit = odd is not None and i in odd; part, kh = g.uniform(.2, .5), g.uniform(5, 30) * g.choice([-1, 1]); off = 1 - part + part * np.exp(2j * np.pi * kh * 1e-3 * t); one = g.integers(2); HF = [off if hit and hop and (hop != 'one' or c == one) else np.ones(len(t)) for c in (0, 1)]
        if hit and not hop: s = s * (1 - miss * np.sin(np.pi * f * 1e-3 * t) ** 2)
        p1 = pop(.5, d, u, t); w1 = e01 * (1 - p1) + (1 - e10) * p1; w = np.array([1 - w1, w1]); no = lambda v: v + lean * w + g.normal(size=v.shape) * np.sqrt(w / HC); pc = [(no((s * h).real), no((s * h).imag), w * HC) for h in HF]; px, py = [(pc[0][k] + pc[1][k]) / 2 for k in (0, 1)]; a = (s * (HF[0] + HF[1]) / 2).sum(0); hw = np.full((2, len(t)), .5); fx = lambda v: (v + lean) * hw + g.normal(size=hw.shape) * np.sqrt(hw / SH); Zr = L * np.exp(1j * ph) * (off if hit and hop == 'all' else 1) + lean * (1 + 1j)
        D.append(dict(r, t=t, zx=Zr.real + g.normal(size=len(t)) * SH ** -.5, zy=Zr.imag + g.normal(size=len(t)) * SH ** -.5, px=px, py=py, n=w * SH, pc=pc, wx=fx(a.real), wy=fx(a.imag), wn=hw * SH, o1=bn(e01 + (1 - e01 - e10) * pop(1., d, u, t)), z0=bn(e01 + (1 - e01 - e10) * pop(0., d, u, t)), true=f))
    return D
def printed(J, chip):
    zz = A.zz_table(J.props, J.edges); q = lambda s, n, df: (lambda v: v if np.isfinite(v) else df)(A.qp(J.props, s, n)); R = []
    for arm, side, reg in SIDE:
        for j, tr in enumerate(J.trip): a, b = tr[1], tr[side]; ro = q(b, 'readout_error', .02); R.append(dict(chip=chip, arm=arm, reg=reg, j=j, a=a, b=b, pr=(zz.get((min(a, b), max(a, b)), np.nan) / 1e3, q(b, 'T1', 100.), q(b, 'prob_meas1_prep0', ro), q(b, 'prob_meas0_prep1', ro)), T2=q(a, 'T2', 100.), lean=q(a, 'prob_meas0_prep1', np.nan) - q(a, 'prob_meas1_prep0', np.nan)))
    return R
def real(chip):
    None
    J = A.Job('ibm_' + chip); t = np.array(J.taus, float); m = J.m; S = {}
    for arm in ('Z', 'P1', 'P2', 'O1'):
        for k, tau in enumerate(J.taus):
            for s in 'XY':
                ix = [i for c in (0, 1) for i in J.idx(arm=arm, tau_us=tau, setting=s, copy=c)]; a = np.vstack([J.reg('a', i) for i in ix]); assert len(ix) == 2 and len(a) == SH; b = {r: np.vstack([J.reg(r, i) for i in ix]) for r in ('b1', 'b2')}; S[arm, k, s] = (1. - 2 * a, b)
    D = []
    for r in printed(J, chip):
        j, reg = r['j'], r['reg']; col = lambda arm, s: np.array([S[arm, k, s][0][:, j].mean() for k in range(len(t))]); one = lambda arm: np.array([np.mean([S[arm, k, s][1][reg][:, j].mean() for s in 'XY']) for k in range(len(t))]); far = (j + m // 2) % m
        def cut(c, z=slice(None), N=SH): return [np.array([[(v[z][:, j] * (B[reg][z][:, c] == b)).mean() for v, B in [S[r['arm'], k, s]]][0] for k in range(len(t)) for b in (0, 1)]).reshape(-1, 2).T for s in 'XY'] + [np.array([np.mean([(S[r['arm'], k, s][1][reg][z][:, c] == b).mean() for s in 'XY']) for k in range(len(t)) for b in (0, 1)]).reshape(-1, 2).T * N]
        px, py, n = cut(j); wx, wy, wn = cut(far); z0 = one('Z'); o1 = one('O1') if reg == 'b1' else 2 * one('P2') - z0; D.append(dict(r, t=t, zx=col('Z', 'X'), zy=col('Z', 'Y'), px=px, py=py, n=n, pc=[cut(j, slice(c * HC, (c + 1) * HC), HC) for c in (0, 1)], wx=wx, wy=wy, wn=wn, o1=o1, z0=z0))
    return D
def gaps(r):
    None
    q = r.get('dip'); h = r.get('home'); m = [(q[k][2] - q['split']) / q[k][3] for k in ('own', 'printed')] if q else [np.nan] * 2; c = [(h['alone'] - h[k][0]) / h[k][1] for k in ('own', 'printed')] if h else [np.nan] * 2; return m, c
def words(r):
    m, c = gaps(r); q = r.get('dip'); a = "NOT ON THE GRID" if not q else 'SHORT, %s' % ('BOTH COPIES' if np.min(q['left']) > LINE else 'ONE COPY') if min(m) > 3 else 'HOLDS IT' if (q['split'] - q['alone']) > 3 * q['own'][4] and max(m) < 3 else "CAN'T TELL"; b = 'NOT ON THE GRID' if 'home' not in r else 'COMES HOME TALL' if min(c) > 3 else 'COMES HOME SHORT' if max(c) < -3 else 'HOME AS FORETOLD' if max(map(abs, c)) < 3 else "CAN'T TELL"; return a, b
if __name__ == '__main__':
    mode = sys.argv[1]; g = np.random.default_rng(79)
    if mode == 'plants':
        W = int(sys.argv[2]) if len(sys.argv) > 2 else 20
        for c in CH:
            n = len(fake(c, g)); cnt = {}; z = []; zh = []; hit = []; fe = []; er = []
            for w in range(W):
                R = [read(D, g) for D in fake(c, g)]; ok = [i for i, r in enumerate(R) if 'dip' in r]; [cnt.__setitem__(x, cnt.get(x, 0) + 1) for r in R for x in words(r)]; z += [gaps(r)[0][0] for r in R if 'dip' in r]; zh += [gaps(r)[1][0] for r in R if 'home' in r]; er += [r['dip']['own'][3] for r in R if 'dip' in r]
                o = int(g.choice(ok))
                for miss in (.5, .25): R2 = [read(D, g) for D in fake(c, g, {o}, miss)]; s = np.array([min(gaps(r)[0]) if 'dip' in r else -np.inf for r in R2]); hit.append((miss, s.argmax() == o, words(R2[o])[0].startswith('SHORT')))
            sd = lambda v: np.diff(np.percentile(v, [16, 84]))[0] / 2; print('%s: %d pairs a world, %d plain worlds. Words, share in 100 of pairs, dip then home: %s' % (c, n, W, ', '.join('%s %.1f' % (k, 100 * v / W / n) for k, v in sorted(cnt.items(), key=lambda x: -x[1])))); print('   plain pairs, own clocks: missing at the dip %+.2f errors in the middle, scatter %.2f; home %+.2f, scatter %.2f; middle error on SPLIT %.3f' % (np.median(z), sd(z), np.median(zh), sd(zh), np.median(er))); [print('   ONE pair missing %s of what is held: ranked first in %d of %d worlds, named SHORT in %d' % (nm, sum(h[1] for h in hit if h[0] == v), W, sum(h[2] for h in hit if h[0] == v))) for v, nm in ((.5, 'half'), (.25, 'a quarter'))]
            for nm, kw in (('half of it held elsewhere', dict(miss=.5)), ('a quarter held elsewhere', dict(miss=.25)), ("A hops, one copy", dict(hop='one')), ("A hops, both copies of the half-way circuits only", dict(hop='half')), ("A hops everywhere", dict(hop='all')), ('A leans .01', dict(lean=.01, odd=())), ('A leans .03', dict(lean=.03, odd=()))):
                Q = [read(D, g) for _ in range(max(W // 4, 1)) for D in fake(c, g, **{'odd': set(range(n)), **kw})]; Q = [r for r in Q if 'dip' in r]; s = [r for r in Q if words(r)[0].startswith('SHORT')]; hm = [words(r)[1] for r in s]
                print('   EVERY pair: %-50s SHORT %4d of %d | of the SHORT, both copies past 1, 1.5, 2, 2.5 errors: %s | then home: %s' % (nm, len(s), len(Q), ', '.join('%d' % sum(np.min(r['dip']['left']) > x for r in s) for x in (1, 1.5, 2, 2.5)), ', '.join('%s %d' % (x, hm.count(x)) for x in sorted(set(hm))) or 'nobody'), flush=True)
        sys.exit()
    pt = open(H + '/HOME_PLAN_clock.md', 'rb').read() if os.path.exists(H + '/HOME_PLAN_clock.md') else b''; me = hashlib.sha256(open(os.path.abspath(__file__), 'rb').read()).hexdigest()[:16]
    if mode != 'open' or len(sys.argv) < 3 or len(sys.argv[2]) < 16 or not hashlib.sha256(pt).hexdigest().startswith(sys.argv[2]) or me.encode() not in pt: sys.exit("SHUT: the plan on disk must have this hash and name this script's hash")
    for c in CH:
        for arm, _, _ in SIDE:
            D = [x for x in real(c) if x['arm'] == arm]; R = [read(d, g) for d in D]; W = [words(r) for r in R]; ids = ['q%d<-q%d' % (d['a'], d['b']) for d in D]; key = [min(gaps(r)[0]) if 'dip' in r else -99 for r in R]
            print('\n######## %s, %s: %d pairs, %s' % (c.upper(), 'FIRST NEIGHBOR HALF-WAY (middles seen 22 Oct)' if arm == 'P1' else 'SECOND NEIGHBOR HALF-WAY (never split before)', len(D), ' | '.join(', '.join('%s %d' % (x, [w[i] for w in W].count(x)) for x in sorted({w[i] for w in W})) for i in (0, 1))))
            for nm, fn in (('split at the dip', lambda r: r['dip']['split']), ('held between them', lambda r: r['dip']['split'] - r['dip']['alone'])):
                i = [k for k, r in enumerate(R) if 'dip' in r]; per_unit.beside(np.array([fn(R[k]) for k in i]), np.array([1 / R[k]['dip']['own'][3] for k in i]), '   ' + nm, ids=[ids[k] for k in i])
            print('   one line a pair, most missing first. A<-B | link fitted / printed kHz | B T1 own / printed us | dip: alone, split (foretold own, printed), missing in errors, split by a far B, missing in each copy by itself in its own errors (own clocks), printed lean of A | home: seen (foretold own, printed)')
            for i in sorted(range(len(D)), key=lambda i: -key[i]):
                d, r = D[i], R[i]; q, h = r.get('dip'), r.get('home'); (m0, m1), (c0, c1) = gaps(r); print('   %-12s %5.2f / %5.2f | %4.0f / %4.0f | %s | %s | %s; %s' % (ids[i], r['f'], d['pr'][0], r['T1'], d['pr'][1], 'dip %.0f us: %.2f+-%.2f, %.2f+-%.2f (%.2f, %.2f) %+.1f %+.1f, far %.2f, copies %+.1f %+.1f, lean %+.3f' % (q['k'][0], q['alone'], q['own'][1], q['split'], q['own'][3], q['own'][2], q['printed'][2], m0, m1, q['far'], *q['left'][0], d['lean']) if q else 'dip off the grid or no length left', 'home %.0f us: %.2f+-%.2f (%.2f, %.2f) %+.1f %+.1f' % (h['k'][0], h['alone'], h['own'][1], h['own'][0], h['printed'][0], c0, c1) if h else 'home off the grid or no length left', *W[i]))
