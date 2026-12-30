# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
None
import sys, json, hashlib, collections, numpy as np
sys.path.insert(0, '~/repo/DISCO/holes'); import shut_runs, calib as CB, pair_match as PM
sys.path.insert(0, '~/repo/checks/tools'); import qubit_columns
PASS = '~/work/clock/touch_pass.txt'; CHIPS = ('fez', 'kingston', 'marrakesh'); FILES = PM.FILES; READ = {('marrakesh', 22), ('marrakesh', 119)}; BAR = .014; K = 20; FARSTEP = 5
SHARES = json.load(open('~/work/clock/light_up_shares.json'))
NB = collections.defaultdict(set)
for a, b in json.load(open('~/repo/parallax/out/qubit_fifth_run/data/reads/layout_156_family.json'))['edges']: NB[a].add(b); NB[b].add(a)
def steps(e):
    d = {e: 0}; f = [e]
    while f: f = [y for x in f for y in NB[x] if y not in d and not d.update({y: d[x] + 1})]
    return d
def job(c, f): return json.load(open(PM.R + '%s/pairsjob_ibm_%s_copy%d.json' % (f[0], c, f[1])))
def sides(j):
    o = {}
    for e in j['E']: d = steps(e); m = [min(d[a], d[b]) for a, b in j['pairs']]; o[e] = tuple([i for i, x in enumerate(m) if lo <= x <= hi] for lo, hi in ((1, 1), (2, FARSTEP - 1), (FARSTEP, 999)))
    return o
def bits(j, z, N):
    i = PM.at(j, 'M', N); S = PM.stored(j); up = np.stack([np.any([PM.seat(j, z, 'm%d_%d' % (k, i), j['E'], e).real > .5 for k in range(N)], 0) for e in j['E']], 1); b = np.stack([1 - 2. * (PM.seat(j, z, 'fin_%d' % i, S, q).real > .5) for q in S[:2 * len(j['pairs'])]], 1); return up, b[:, 0::2] * b[:, 1::2]
def parts(up, x):
    n = len(x) // K; X = x[:n * K].reshape(K, n); u = up[:n * K].reshape(K, n); r = X - X.mean(1, keepdims=True); k = u.sum(1); return (r * u).sum(), (k * (n - k) / n).sum(), (k * (n - k) / (n - 1) * r.var(1)).sum()
def table(data, sd):
    o = {}
    for c, runs in data.items():
        for li, (e, (t, m, f)) in enumerate(sd[c].items()):
            acc = np.zeros((5, 3)); nu = ns = 0; oth = [0, 0, 0, 0]
            for up, s in runs:
                u = up[:, li]; nu += int(u.sum()); ns += len(u); T_, M_, F_ = (s[:, g].mean(1) for g in (t, m, f)); others = [k for k, e2 in enumerate(sd[c]) if e2 != e and set(sd[c][e2][0]) & set(t)]; ot = up[:, others].any(1) if others else np.zeros(len(u), bool); oth = [oth[0] + (ot & u).sum(), oth[1] + u.sum(), oth[2] + (ot & ~u).sum(), oth[3] + (~u).sum()]
                for a, x in enumerate((T_ - F_, T_, M_, F_)): acc[a] += parts(u, x)
                al = np.flatnonzero(~ot); acc[4] += parts(u[al], (T_ - F_)[al]) if len(al) >= 2 * K else 0
            o[c, e] = dict(acc=acc, up=nu, shots=ns, oth=oth, word=(c, e) not in READ and nu <= ns / 2)
    return o
def pool(tb, keys, a=0): A = np.array([tb[k]['acc'][a] for k in keys]); U, W, V = A.sum(0); lo = (U - A[:, 0]) / (W - A[:, 1]); n = len(keys); T = U / W; return T, float(np.sqrt((n - 1) / n * ((lo - lo.mean()) ** 2).sum())), V ** .5 / W
def judge(tb):
    keys = [k for k in tb if tb[k]['word'] and tb[k]['acc'][0][1] > 0]; T, eL, eD = pool(tb, keys); outs = [(pool(tb, [q for q in keys if q != k]), 'q%d' % k[1] + ' ' + k[0]) for k in keys]; chips = [(pool(tb, [q for q in keys if q[0] != c]), c) for c in CHIPS]
    worst = max(outs + chips, key=lambda r: r[0][0] / r[0][1]); lose = T < -3 * eL and T < -3 * eD and worst[0][0] < -3 * worst[0][1]
    return ('TOUCHING PAIRS LOSE THEIR MATCH' if lose else 'THEY KEEP IT' if T > -BAR + 2 * eL else "CAN'T TELL"), T, eL, eD, worst, keys, chips
def made(g, kind, raw=False):
    sd = {}; data = {}
    for c in CHIPS:
        J = [job(c, f) for f in FILES]; j = J[0]; sd[c] = sides(j); E = j['E']; runs = []; base = g.choice([.55, .7, .78, .84, .9], 48)
        for f in FILES:
            for N in (2, 4):
                sh = np.array(SHARES['%s %s %d %d' % (c, *f, N)]) / 4000; ramp = np.linspace(0, 2, 4000)[:, None] if kind == 'drift' else 1; up = g.random((4000, 39)) < np.minimum(sh * ramp, 1); m = np.tile(base, (4000, 1))
                if kind == 'drift': m = m - .3 * np.linspace(0, 1, 4000)[:, None] * (np.arange(48) % 2 == 0)
                for li, e in enumerate(E):
                    hit = {'all .14': .14, 'all .03': .03, 'all .014': .014}.get(kind, 0)
                    if kind == 'one loud light' and (c, e) == ('fez', 149) or kind == 'one light in ten' and (li + CHIPS.index(c)) % 10 == 0 or kind == 'one light in three' and (li + CHIPS.index(c)) % 3 == 0: hit = .14
                    if kind == 'one loud, everything' and (c, e) == ('fez', 149): m -= .14 * up[:, li][:, None]
                    if kind == 'one very loud light' and (c, e) == ('fez', 149): hit = .6
                    if kind == 'one chip only' and c == 'fez': hit = .05
                    if hit: m[:, sd[c][e][0]] -= hit * up[:, li][:, None]
                runs.append((up, 1. - 2 * (g.random((4000, 48)) > (1 + np.clip(m, -1, 1)) / 2)))
        data[c] = runs
    return data, sd
def rawfiles(g, drop):
    data, sd = {}, {}
    for c in CHIPS:
        runs = []
        for f in FILES:
            j = job(c, f); sd[c] = sides(j); E, S = j['E'], np.array(PM.stored(j)); z = {}; c0 = g.normal(0, 5, 156) + 1j * g.normal(0, 5, 156); c1 = c0 + 6 * np.exp(1j * g.uniform(0, 6.28, 156)); pt = lambda b, q: (c0[q] + (c1 - c0)[q] * b + .7 * (g.normal(size=b.shape) + 1j * g.normal(size=b.shape))).astype('c8')
            for i, x in enumerate(j['meta']):
                if x['arm'] == 'CAL': z['c_%d' % i] = pt(np.full((2000, 156), float(x['state'])), np.arange(156))
            for N in (2, 4):
                i = PM.at(j, 'M', N); up = g.random((4000, 39)) < np.array(SHARES['%s %s %d %d' % (c, *f, N)]) / 4000; when = g.integers(0, N, (4000, 39)); m = np.full((4000, 48), .75)
                for li, e in enumerate(E): m[:, sd[c][e][0]] -= drop * up[:, li][:, None]
                b = (g.random((4000, 117)) < .5).astype(float); b[:, 1:96:2] = np.where(g.random((4000, 48)) > (1 + np.clip(m, -1, 1)) / 2, 1 - b[:, 0:96:2], b[:, 0:96:2]); z['fin_%d' % i] = pt(b, S); [z.__setitem__('m%d_%d' % (k, i), pt((up & (when <= k)).astype(float), np.array(E))) for k in range(N)]; runs.append(bits(j, z, N))
        data[c] = runs
    return data, sd
def report(data, sd, g, deals=1000):
    tb = table(data, sd); w, T, eL, eD, worst, keys, chips = judge(tb); r = lambda ks, a=0: '%+.4f +- %.4f (luck %.4f)' % pool(tb, ks, a); allk = [k for k in tb if tb[k]['acc'][0][1] > 0]
    print('WORD: %s | T %+.4f, LIGHTS error %.4f, LUCK error %.4f, %d lights | weakest with one left out: without %s %+.4f +- %.4f' % (w, T, eL, eD, len(keys), worst[1], *worst[0][:2]))
    print('  every light in, the held ones too: %s, %d lights' % (r(allk), len(allk))); print('  touch alone %s | between %s | far %s' % (r(keys, 1), r(keys, 2), r(keys, 3))); print('  only shots with no other light on those pairs up: %s' % r([k for k in keys if tb[k]['acc'][4][1] > 0], 4))
    for c in CHIPS: ks = [k for k in keys if k[0] == c]; print('  %-9s %s, %d lights, %d of them under 0' % (c, r(ks), len(ks), sum(tb[k]['acc'][0][0] < 0 for k in ks)))
    z = {k: tb[k]['acc'][0][0] / tb[k]['acc'][0][2] ** .5 for k in allk}; low = []
    Z = np.zeros((deals, len(allk)))
    for q, (c, e) in enumerate(allk):
        li = list(sd[c]).index(e); t, _, f = sd[c][e]; U = np.zeros(deals)
        for up, s in data[c]:
            x = (s[:, t].mean(1) - s[:, f].mean(1)).reshape(K, -1); x = x - x.mean(1, keepdims=True); n = up[:, li].reshape(K, -1).sum(1)
            for k in np.flatnonzero(n): m = min(n[k], x.shape[1] - n[k]); sg = 1 if m == n[k] else -1; U += sg * x[k][np.argpartition(g.random((deals, x.shape[1])), max(m - 1, 0), 1)[:, :m]].sum(1) if m else 0
        Z[:, q] = U / tb[c, e]['acc'][0][2] ** .5
    low = Z.min(1); print('  lowest light of %d in %d deals: middle %.1f errors, 1 in 100 under %.1f' % (len(allk), deals, np.median(low), np.quantile(low, .01)))
    for c in CHIPS:
        print('%s, light by light, lowest first: loss touch less far, in LUCK errors | touch, between, far | up shots | another light on those pairs up: when up, when never | deals with any light this low' % c)
        for k in sorted([k for k in allk if k[0] == c], key=lambda k: z[k]): a = tb[k]; p = [a['acc'][i][0] / a['acc'][i][1] for i in range(4)]; print('   q%-4d %-22s %+.3f (%+.1f) | %+.3f %+.3f %+.3f | %5d | %.3f %.3f | %.3f%s' % (k[1], ' '.join('q%d-q%d' % tuple(PAIRS[c][i]) for i in sd[c][k[1]][0]), p[0], z[k], *p[1:], a['up'], a['oth'][0] / a['oth'][1], a['oth'][2] / a['oth'][3], (low <= z[k]).mean(0), '' if a['word'] else '  HELD OUT OF THE WORD'))
        print('   no up shot to compare: %s' % ([k[1] for k in tb if k[0] == c and tb[k]['acc'][0][1] == 0] or 'none'))
    return w
PAIRS = {c: job(c, FILES[0])['pairs'] for c in CHIPS}
if __name__ == '__main__':
    a = sys.argv[1]; g = np.random.default_rng(407)
    if a == 'plant':
        L, KE = 'TOUCHING PAIRS LOSE THEIR MATCH', 'THEY KEEP IT'; WRONG = {'nothing': L, 'all .014': KE, 'all .03': KE, 'all .14': KE, 'one light in three': KE, 'one light in ten': None, 'one loud light': L, 'one very loud light': L, 'one loud, everything': L, 'one chip only': L, 'drift': L}
        for w, kind in enumerate(WRONG):
            if len(sys.argv) > 3 and w % 3 != int(sys.argv[3]): continue
            g = np.random.default_rng([407, w]); r = []
            for _ in range(int(sys.argv[2]) if len(sys.argv) > 2 else 40): r.append(judge(table(*made(g, kind)))[:4])
            ws = [x[0] for x in r]; n = np.array([x[1:] for x in r]); print('%-22s of %d: LOSE %3d | KEEP %3d | CAN\'T TELL %3d | wrong word: %s | T middle %+.4f, spread %.4f, LIGHTS error %.4f, LUCK error %.4f' % (kind, len(r), ws.count(L), ws.count(KE), ws.count("CAN'T TELL"), 'none is wrong here' if WRONG[kind] is None else '%s, %d times' % ('LOSE' if WRONG[kind] == L else 'KEEP', ws.count(WRONG[kind])), np.median(n[:, 0]), n[:, 0].std(), np.median(n[:, 1]), np.median(n[:, 2])), flush=True)
    if a == 'dry':
        for drop, bad in ((0, 'TOUCHING PAIRS LOSE THEIR MATCH'), (.08, 'THEY KEEP IT')): print('MADE-UP RAW POINTS, touching pairs lose %.2f' % drop); d, sd = rawfiles(g, drop); assert report(d, sd, g, 100) != bad
        print('MADE-UP SHOTS ONLY. The whole opening ran, and neither world gave the opposite word.')
    if a == 'open':
        h = hashlib.sha256(open(__file__, 'rb').read()).hexdigest()[:16]
        try: ok = h in open(PASS).read()
        except FileNotFoundError: ok = False
        if not ok: print('SHUT: %s has not been passed; nothing opened' % h); sys.exit()
        data, sd = {}, {}
        for c in CHIPS:
            sd[c] = sides(job(c, FILES[0])); data[c] = []
            for f in FILES:
                j = job(c, f); z = np.load(PM.R + '%s/pairsraw_ibm_%s_copy%d.npz' % (f[0], c, f[1])); qubit_columns.check(j, z); assert j['pairs'] == PAIRS[c] and list(sd[c]) == j['E']; data[c] += [bits(j, z, N) for N in (2, 4)]
        report(data, sd, g)
