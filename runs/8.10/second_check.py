# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

""
import collections, contextlib, csv, glob, hashlib, io, json, os, re, sys
for k in ('OMP_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS'): os.environ.setdefault(k, '2')
import numpy as np
from scipy.stats import fisher_exact, spearmanr
H = os.path.dirname(os.path.abspath(__file__))
def load(path):
    ""
    old = sys.argv; sys.argv = ['x']; ns = {'__file__': path, '__name__': 'x'}
    try: exec(compile(open(path).read(), path, 'exec'), ns)
    finally: sys.argv = old
    return ns
def wilson(k, n):
    z = 1.96; p = k / n; c = (p + z * z / 2 / n) / (1 + z * z / n); w = z * (p * (1 - p) / n + z * z / 4 / n / n) ** .5 / (1 + z * z / n); return max(0., c - w), min(1., c + w)
def share(k, n): return '%d of %d = %.3f [%.3f, %.3f]' % (k, n, k / n, *wilson(k, n))
def strength(deg): z = np.exp(1j * np.radians(deg)).mean(); return abs(z), np.degrees(np.angle(z))
ROWS = 3640
def registry():
    ""
    C = load(H + '/h2/coverage.py'); b = open(H + '/h2/COVERAGE.tsv', 'rb').read().split(b'\n')[:ROWS + 1]; assert len(b) == ROWS + 1 and b[-1], 'the registry holds fewer rows than were read here'
    s = lambda x: hashlib.sha256(x).hexdigest()[:16]; print('registry: the first %d rows of h2/COVERAGE.tsv, sha256 %s | rule: h2/coverage.py, sha256 %s' % (ROWS, s(b'\n'.join(b) + b'\n'), s(open(H + '/h2/coverage.py', 'rb').read())))
    return C, list(csv.DictReader(io.StringIO(b'\n'.join(b).decode()), delimiter='\t'))

def angles():
    R = []
    for l in open(H + '/h2/xphase_report_out.txt'):
        m = re.match(r'(GW\S+)\s+(open|held)\s+(heard|faint)\s+\| flip\s+([-+ ]?[\d.]+) \+-\s*([\d.]+) ms.*?\| free\s+([-+ ]?[\d.]+) \+-\s*([\d.]+) ms.*?phi0\s+([-+]?\d+) deg.*?\+-\s*(\d+) deg', l)
        if m and m[1] not in {r[0] for r in R}: R.append((m[1], m[3], float(m[4]), float(m[6]), float(m[8]), float(m[9])))
    ear = [r for r in R if r[1] == 'heard']; arc = np.array([r[5] for r in ear]); print('mergers %d, heard %d (Wilson 95%% on every share)' % (len(R), len(ear)))
    print('half-width of the angle arc: under 60 deg %d, under 90 deg %d, 175 or more (says nothing) %d | middle %.0f deg' % ((arc < 60).sum(), (arc < 90).sum(), (arc >= 175).sum(), np.median(arc)))
    off = lambda r: r[4] - 180 if r[4] > 0 else r[4] + 180
    tight = [r for r in ear if r[5] < 90]; o = np.array([off(r) for r in tight]); mv = np.array([r[3] - r[2] for r in tight])
    print('the %d that can say: off the flip by %.0f to %.0f deg, rms %.0f, %d one way and %d the other; largest offset over its own arc %.2f' % (len(tight), abs(o).min(), abs(o).max(), np.sqrt((o ** 2).mean()), (o > 0).sum(), (o < 0).sum(), max(abs(a) / r[5] for a, r in zip(o, tight))))
    for tag, g in (('those %d' % len(tight), tight), ('the other %d heard' % (len(ear) - len(tight)), [r for r in ear if r[5] >= 90]), ('the %d faint' % (len(R) - len(ear)), [r for r in R if r[1] == 'faint'])):
        s, a = strength([r[4] for r in g]); print('  pile-up of the angles, %-20s strength %.2f at %+.0f deg' % (tag, s, a))
    ao = np.array([off(r) for r in ear]); am = np.array([r[3] - r[2] for r in ear])
    print('angle off the flip against how far the delay moves, rank correlation: heard %.2f, the %d that can say %.2f' % (spearmanr(ao, am)[0], len(tight), spearmanr(o, mv)[0]))
    C, every = registry(); mine = [r for r in every if r['reader'] == 'xphase-phi-A']; big = {r['seed']: r for r in sorted((r for r in mine if r['cell'] == 'whole'), key=lambda r: int(r['n']))}
    print('the arcs come from reader xphase-phi-A: %s | %s' % (C['judge'](mine)[1], '; '.join('seed %s holds %s [%s, %s] of a claimed %s on %s plants' % (s, r['coverage'], r['wilson_lo'], r['wilson_hi'], r['claimed'], r['n']) for s, r in big.items())))
    for w in (1.02, 1.05, 1.10): print('  every arc widened by %.0f%%: under 90 deg %d, 175 or more %d, largest offset over its own arc %.2f' % (100 * w - 100, (arc * w < 90).sum(), (arc * w >= 175).sum(), max(abs(off(r)) / (r[5] * w) for r in ear if r[5] * w < 90)))
    z = {k: v['A']['zmax'] for k, v in json.load(open(H + '/h2/xphase_read.json')).items()}; order = sorted(z, key=z.get, reverse=True); W = {}
    for l in open(H + '/h2/xphase_report_out.txt'):
        m = re.match(r'(GW\S+)\s+(?:open|held)\s+(heard|faint)\s+\| flip\s+([-+ ]?[\d.]+) \+-\s*[\d.]+ ms.*?\| free\s+([-+ ]?[\d.]+) \+-\s*([\d.]+) ms', l)
        if m and m[1] not in W and m[2] == 'heard': W[m[1]] = abs(float(m[4]) - float(m[3])) / float(m[5])
    out = sorted((order.index(l.split()[0]) + 1, l.split()[0]) for l in open(H + '/h2/xphase_read_out.txt') if re.match(r'GW', l) and 'FLIP DT OUTSIDE' in l and ' heard ' in l)
    print('delays that left the FIRST bracket: %s, by loudness rank of %d | with the calibrated bracket: %d of %d leave it, the largest move is %.2f of its half-width' % (', '.join('%s (%d)' % (k, r) for r, k in out), len(order), sum(v > 1 for v in W.values()), len(W), max(W.values())))

def gx339():
    g = load(H + '/ah33.py'); use, X, Y, O = g['use'], g['X'], g['Y'], g['O']; P = np.array([r['ph'] for r in use]); b = g['jack'](X, Y, O)[0][0]; res = Y - b * X; res -= np.median(res)
    up, dn = P == 'rise', P == 'decay'; lo, hi = max(X[up].min(), X[dn].min()), min(X[up].max(), X[dn].max())
    print('slope %.3f | X-ray range shared by rise and fall: %.3f to %.1f' % (b, 10 ** lo, 10 ** hi))
    for i in np.where(up & (X >= lo) & (X < hi))[0]: print('  rise day %-13s %-9s X-ray %.3f, radio x%.2f of the track%s' % (use[i]['date'], O[i], 10 ** X[i], 10 ** res[i], '   <- sets the lower edge, dropped by the strict cut' if X[i] == lo else ''))
    for u in dict.fromkeys(O[up & (X > lo) & (X < hi)]):
        a, c = (res[(O == u) & s & (X > lo) & (X < hi)] for s in (up, dn)); print('  inside %-9s rise x%.2f (%d days), fall %s' % (u, 10 ** np.median(a), len(a), 'x%.2f (%d days)' % (10 ** np.median(c), len(c)) if len(c) else 'none'))
    U = [u for u in np.unique(O) if (O == u).sum() > 2]; spread = lambda r: np.std([r[..., O == u].mean(-1) for u in U], axis=0, ddof=1); s0 = float(spread(res)); r = np.random.default_rng(1)
    print('spread of the outburst offsets (3+ days each, %d outbursts): %.3f in the log' % (len(U), s0)); n = 5000; sh = np.array([r.permutation(res) for _ in range(n)]); print('  days shuffled across outbursts reach it %d times in %d' % ((spread(sh) >= s0).sum(), n))
    nxt = np.array([i for i in range(1, len(O)) if O[i] == O[i - 1]])
    def lag(v): c = v - np.stack([v[..., O == u].mean(-1) for u in np.unique(O)], -1)[..., np.searchsorted(np.unique(O), O)]; return (c[..., nxt] * c[..., nxt - 1]).sum(-1) / (c ** 2).sum(-1) * len(O) / len(nxt)
    print('  but neighboring days inside an outburst go together: correlation %.2f after its own mean is taken out' % lag(res))
    def drift(rho, seed, N=4000):
        q = np.random.default_rng([seed, int(100 * rho)]); e = np.empty((N, len(X))); sd = np.std(res)
        for i in range(len(X)): z = q.normal(size=N); e[:, i] = sd * z if i == 0 or O[i] != O[i - 1] else rho * e[:, i - 1] + sd * np.sqrt(1 - rho ** 2) * z
        y = b * X + e; f = y - g['ols'](X, y)[0][:, None] * X; return f - np.median(f, axis=1, keepdims=True)
    for rho in (.57, .7, .8, .9):
        A, B = drift(rho, 1), drift(rho, 2); print('  slow drift %.2f and no offset at all: reaches the spread %.3f and %.3f of the time (seeds 1, 2); its neighbor correlation reads %.2f [%.2f, %.2f]' % (rho, np.mean(spread(A) >= s0), np.mean(spread(B) >= s0), *np.percentile(lag(A), [50, 2.5, 97.5])))

def papers():
    L = {}
    for f in sorted(glob.glob(H + '/triangle_read/labels/*')):
        for l in open(f):
            if l.strip().startswith('{'): d = json.loads(l); L[d['id']] = dict(d, batch=int(re.search(r'(\d+)\.jsonl', f)[1]))
    with contextlib.redirect_stdout(io.StringIO()): T = load(H + '/triangle_read/time_tag/check_time_tag.py')
    rows, batch = T['rows'], T['batch']; first = next(iter(rows.values())); print('labels %d, time-tag rows %d' % (len(L), len(rows)))
    get = (lambda r, k: r[k]) if isinstance(first, dict) else (lambda r, k: getattr(r, k))
    def cut(name, ids, printed, mass):
        ids = list(ids); m = [i for i in ids if mass(i)]; o = [i for i in ids if not mass(i)]; a, c = sum(map(printed, m)), sum(map(printed, o))
        print('%-64s mass papers %s | the rest %s | Fisher p %.3f' % (name, share(a, len(m)), share(c, len(o)), fisher_exact([[a, len(m) - a], [c, len(o) - c]])[1]))
    sky = [i for i, r in rows.items() if get(r, 'rec') == 'CLOCK' and int(get(r, 'sky')) and batch[i] >= 4]; mass = lambda i: 'mass' in get(rows[i], 'out') if i in rows else False
    cut('papers reading a sky clock, a time value printed (strict)', sky, lambda i: bool(L[i]['time_printed']), mass)
    cut('same papers, tagged TIME (counts every ring-down paper)', sky, lambda i: 'TIME' in get(rows[i], 'rep'), mass)
    own = [i for i, d in L.items() if d.get('clock_in') == 'own' and i in rows]
    cut('papers with a clock of their own, all batches', own, lambda i: bool(L[i]['time_printed']), mass)
    cut('papers with a clock of their own, batches 4 to 19', [i for i in own if batch[i] >= 4], lambda i: bool(L[i]['time_printed']), mass)

def plants():
    C, every = registry(); R = [r for r in every if not r['cell'].startswith('plan')]; was, now = collections.Counter(r['verdict'] for r in R), collections.Counter(C['judged'](r) for r in R); G = {}
    print('measured rows %d | as stored: PASS %d, FAIL %d, CANNOT_TELL %d | judged today from their own counts: PASS %d, FAIL %d, CANNOT_TELL %d' % (len(R), *(c[k] for c in (was, now) for k in ('PASS', 'FAIL', 'CANNOT_TELL'))))
    for r in every: G.setdefault((r['reader'], r['sha']), []).append(r)
    print('every planned cell in, two seeds, no FAIL, and still not proven because of cells with too few plants:')
    for (name, s), v in G.items():
        d = [r for r in v if not r['cell'].startswith('plan')]; short = C['thin'](d)
        if C['judge'](v)[1].endswith('too few plants') and len({r['seed'] for r in d if r['cell'] == 'whole'}) > 1:
            w = min((r for r in d if (r['range'], r['seed'], r['claimed'], r['cell']) in short and C['judged'](r) == 'CANNOT_TELL'), key=lambda r: float(r['coverage'])); print('  %-20s %s  %2d of %2d cells | lowest of them: %s held on %s plants, stored as %s' % (name, s[:8], len(short), len({(r['range'], r['seed'], r['cell']) for r in d}), w['coverage'], w['n'], w['verdict']))
    for c in (.95, .90): print('  a cell that measures its claimed %.2f exactly needs %d plants before its own Wilson lower end reaches the claim minus 0.05' % (c, next(k for k in range(2, 2000) if wilson(c * k, k)[0] >= c - .05)))

def center():
    CAL = load(H + '/h2/calibrate.py'); T = CAL['Table'](); blk = open(H + '/h2/ah30v2_read_out.txt').read().split('===== start 4 ms')[1].split('===== start 7 ms')[0]
    line = [(float(m[2]), float(m[3]), float(m[4])) for m in re.finditer(r'(?m)^GW\S+\s+(open|held)\s+fit\s+([\d.]+) \| pitch\s+([\d.]+) Hz.*?\| f x tau\s+([\d.]+)', blk)]; print('line mergers at the 4 ms start: %d, center printed by the run: %s' % (len(line), re.search(r'f x tau = ([\d.]+)', blk)[1]))
    P = {}
    for name in ('ver', 'ver2'):
        R = CAL['bank'](name); R = R[R[:, 0].astype(int) != ord('C')]; t, o, c1, c2, keep = CAL['columns'](R, 'cycles', 1); t, o, c1, c2 = t[keep], o[keep], c1[keep], c2[keep]; P[name] = t, c1, c2, T.interval('cycles', 1, o, c1, c2)[2]
    for X in (.5, .7, .85, 1., 1.2, 1.5, 2., 2.5, 3.):
        out = []
        for name, (t, c1, c2, mid) in P.items():
            g = np.random.default_rng(1); pool = [np.argpartition(((c1 - np.log(q)) / .15) ** 2 + ((c2 - np.log(f)) / .35) ** 2 + ((t - np.log(X)) / .12) ** 2, 25)[:25] for q, f, _ in line]
            c = [np.median([mid[g.choice(p)] for p in pool]) for _ in range(1500)]; out.append(np.exp(np.percentile(c, [50, 2.5, 97.5])))
        print('  planted cycles per fade %.2f, same fit sizes and pitches: center reads %s' % (X, ' | '.join('%.2f [%.2f, %.2f]%s' % (*v, ' holds 0.94' if v[1] <= .94 <= v[2] else '') for v in out)))

def box():
    import zipfile, h5py
    z = zipfile.ZipFile(H + '/raw/gwtc3/rin_v2.zip'); names = [l.split('\t')[0] for l in open(H + '/HELDOUT_EVENTS.txt') if not l.startswith('#')]; W = {'flat in fade, as released': 0, 'log': 1, 'flat in rate': 2}; got = {k: [] for k in W}; edge = []; size = {k: [] for k in W}
    for e in names:
        with h5py.File(io.BytesIO(z.read('rin/rin_%s_pyring_DS_1mode_10M.h5' % e)), 'r') as f: run = [k for k in f if k not in ('history', 'version')][0]; d = f[run]['posterior_samples']; fr, t = np.asarray(d['f_t_0'], float), np.asarray(d['tau_t_0'], float)
        t = t * (1e-3 if np.median(t) > .5 else 1.); x = fr * t; o = np.argsort(x); edge.append((t > .04).mean())
        for k, p in W.items(): w = t[o] ** -p; c = np.cumsum(w) / w.sum(); got[k].append(x[o][np.searchsorted(c, .5)]); size[k].append(w.sum() ** 2 / (w ** 2).sum())
    from scipy.stats import binom
    n = len(names); r = next(i for i in range(n, 0, -1) if 1 - 2 * binom.cdf(i - 1, n, .5) >= .95); print('released ring fits, %d mergers, fits start 10M after the peak (M is a relativity fit: relativity measuring itself); events with over a tenth of their samples past 40 ms: %d' % (n, sum(v > .1 for v in edge)))
    for k, v in got.items(): v = np.sort(v); print('  fade prior %-26s median cycles per fade %.2f [%.2f, %.2f] (exact interval on the median, level at least %.3f) | fewest effective samples in a merger %d' % (k, np.median(v), v[r - 1], v[n - r], 1 - 2 * binom.cdf(r - 1, n, .5), min(size[k])))

def dial():
    B = [(m[1], float(m[2]), float(m[3])) for l in open(H + '/h2/exact_f501_f504_out.txt') for m in [re.match(r'F504 (\w+ .*?)\s+n\s+\d+ \| dial .*?exact \[([-\d.]+), ([-\d.]+)\]', l)] if m]; d = lambda v: 1 / (2 * np.pi * v)
    for name, x, lo, hi in (('released fits, flat in fade (the 2.13)', 2.13, 1.44, 4.14), ('released fits, log', 1.26, .95, 1.58), ('released fits, flat in rate', .59, .49, .96), ('raw strain line center; PLANTED range, not an interval', .94, .7, 1.2), ('raw strain, the second reader, center alone (no proven interval)', 1.47, 1.47, 1.47)):
        print('%-54s cycles per fade %.2f [%.2f, %.2f] = %.1f radians a fade (equal parts is 1) | dial %.3f [%.3f, %.3f] | chip jobs wholly below it: %d of %d' % (name, x, lo, hi, 2 * np.pi * x, d(x), d(hi), d(lo), sum(b[2] < d(hi) for b in B), len(B)))

def reach():
    A = {}; pos = collections.defaultdict(list); chip = None
    for l in open(H + '/ah33_chip_reach_out.txt'):
        if l.startswith('====='): chip = l.split()[1]; A[chip] = {}
        m = re.match(r'\s+one light, (adjacent|3-4 sites away)\s+(\d+) clocks \|(.*)', l)
        if m: A[chip][m[1]] = int(m[2]), {int(a): float(b) for a, b in re.findall(r'(\d+):\s+([-+][\d.]+)', m[3])}
        m = re.match(r'\s+clock (\d+) \(light \[(\d+)\]\):\s+(.*?)\|', l)
        if m: pos[int(m[1]), int(m[2])].append((chip, float(m[3].split()[3])))
    both = {c: d for c, d in A.items() if len(d) == 2}; far = [c for c, d in both.items() if abs(d['3-4 sites away'][1][32]) > abs(d['adjacent'][1][32])]
    print('at 32 pulses the clocks 3 to 4 sites from their one light turn more than the adjacent ones on %d of %d chips: %s' % (len(far), len(both), ', '.join('%s %+.1f against %+.1f' % (c, both[c]['3-4 sites away'][1][32], both[c]['adjacent'][1][32]) for c in far)))
    print('the %d adjacent clocks are %d places on one layout, beside %d lights; turn at 16 pulses:' % (sum(map(len, pos.values())), len(pos), len({k[1] for k in pos})))
    for k, v in sorted(pos.items()): print('  clock %d beside light %d: %s' % (*k, ', '.join('%s %+.1f' % x for x in v)))

def libs():
    A = load(H + '/h2/ah30v2.py'); CAL = A['CAL']; E4, E1 = A['Errors'](), A['Errors'](); R = CAL['bank']('cal'); f, tau, fh, th, q = R[:, 1], R[:, 2], R[:, 5], R[:, 8], R[:, 11]; k = CAL['usable'](fh, th, q)
    E1.tx, E1.ty, E1.lq = np.log(f[k]), np.log(tau[k]), np.log(q[k]); E1.ex, E1.ey = np.log(fh[k]) - E1.tx, np.log(th[k]) - E1.ty
    R = np.concatenate([CAL['bank']('ver'), CAL['bank']('ver2')]); R = R[R[:, 0].astype(int) != ord('C')]
    return A, (('4 ms library, as run', E4), ('its own 1 ms library', E1)), R[CAL['usable'](R[:, 5], R[:, 8], R[:, 11]) & (R[:, 1] > 70) & (R[:, 1] < 350)]
def ranges(A, L, P, n, N, seed, true, what):
    g = np.random.default_rng(seed); hold, none = collections.Counter(), collections.Counter()
    for c in range(N):
        i = g.choice(len(P), n, replace=False)
        for name, E in L:
            b = A['Population'](E, np.log(P[i, 5]), np.log(P[i, 8]), P[i, 11], 50 + c).solve()['b']; hold[name] += b is not None and b[0] <= true + .051 and b[1] >= true - .051; none[name] += b is None
    for name, _ in L: print('1 ms start, %s, catalogs of %d, %-21s: the printed slope range holds the true slope in %d of %d; no world kept in %d' % (what, n, name, hold[name], N, none[name]))
def library():
    A, L, P = libs(); ranges(A, L, P[np.abs(np.log(P[:, 1] * P[:, 2])) < .15], 67, 12, 5, -1., 'planted rings on the line (true slope -1)')
def library13():
    A, L, P = libs(); print('planted pitch and fade are unrelated in this pool: slope of log fade on log pitch %+.2f over %d plants' % (np.polyfit(np.log(P[:, 1]), np.log(P[:, 2]), 1)[0], len(P)))
    ranges(A, L, P, 13, 40, 6, float(np.round(np.polyfit(np.log(P[:, 1]), np.log(P[:, 2]), 1)[0], 1)), 'planted pitch and fade unrelated')

def scale():
    for f in ('dark_rivals_out.txt', 'holes_call7_fit_out.txt', 'ah32/ah32_g0_out.txt'):
        for l in open(H + '/' + f):
            if re.search(r'g0 = |LAW  constant|g0 \(CALL 7 rule.*seed 1', l): print('%-26s %s' % (f, l.strip()[:190]))
    print('two fit rules on the same 117 galaxies: dark_rivals.py, rms over log pull, one galaxy one weight; CALL 7, median over galaxies of the median error in log speed (10^-10.02 = %.2e)' % 10 ** -10.02)

def shared():

    ns = load(H + '/ah33.py'); use = ns['use']; x = np.array([r['x'][0] for r in use], float); P = np.array([r['ph'] for r in use])
    got = {int(r['radio_row']) for r in csv.DictReader(open(H + '/raw/ah35/xte/pick.tsv'), delimiter='\t')}; I = np.array([i in got for i in range(len(use))])
    r, f = x[(P == 'rise') & I], x[(P == 'decay') & I]; inside = [use[i]['date'] for i in np.where((P == 'rise') & I)[0] if f.min() <= x[i] <= f.max()]
    print('days with a pointing within a day: %d rising, X-ray %.3g to %.3g (median %.3g) | %d falling, %.3g to %.3g (median %.3g)' % (len(r), r.min(), r.max(), np.median(r), len(f), f.min(), f.max(), np.median(f)))
    print('rising days brighter than every falling day: %d of %d | in the shared range: rising %s, falling %d' % ((r > f.max()).sum(), len(r), inside, ((f >= r.min()) & (f <= r.max())).sum()))

def echo():
    C, every = registry(); R = [r for r in every if r['reader'] == 'echo-limit' and r['cell'] == 'whole']; top = {}
    for r in R: k = r['range'], r['seed']; top[k] = max(top.get(k, r), r, key=lambda x: int(x['n']))
    print('echo-limit, claimed %s: %d cells; judged today: %s' % (R[0]['claimed'], len(top), dict(collections.Counter(C['judged'](r) for r in top.values())))); size = collections.defaultdict(list)
    for (rng, seed), r in top.items(): size[float(re.search(r'share ([\d.]+)', rng)[1])].append(r)
    for c, v in sorted(size.items()): k, n = sum(round(float(r['coverage']) * int(r['n'])) for r in v), sum(int(r['n']) for r in v); print('  planted copy %.2f of the ring, %d seeds together: %s | as one cell: %s' % (c, len(v), share(k, n), C['verdict'](k, n, float(v[0]['claimed']))))

def turnalone():

    import itertools, json, shutil, subprocess, tempfile
    R = os.path.normpath(H + '/../../checks/claims_stack/rescued_holes_code_20261222'); Q = "r['theta']/r['L']"; med = {}; out = {}
    zz = dict(boston=3.98, fez=6.39, kingston=4.57, marrakesh=4.21, phoenix=26.9, pittsburgh=4.30)
    for name in ('as filed, turn over loss', 'turn alone'):
        with tempfile.TemporaryDirectory() as d:
            for f in ('c13_rows.json', 'c13d_rows.json', 'c13e_rows.json', 'a2_stage2.json'): shutil.copy(R + '/' + f, d)
            for s in ('c13b', 'cl4', 'cl8'):
                t = open(R + '/%s.py' % s).read(); assert t.count(Q) == 1, s
                if name == 'turn alone': t = t.replace(Q, "r['theta']")
                if s == 'cl8' and name == 'turn alone': t, k = re.subn(r'(?m)^Cr=\{.*$', lambda m: 'Cr=' + repr({'ibm_' + c: round(v, 3) for c, v in med[name].items()}), t); assert k == 1
                open(d + '/%s.py' % s, 'w').write(t); r = subprocess.run([sys.executable, '-I', s + '.py'], cwd=d, capture_output=True, text=True); assert r.returncode == 0, r.stderr[-400:]; out[s] = r.stdout.split('\n')
                if s == 'c13b':
                    J = [x for x in json.load(open(d + '/c13_res.json')).values() if not x['flip']]; med[name] = {c[4:]: float(np.median([x['Cr'] for x in J if x['chip'] == c])) for c in sorted({x['chip'] for x in J})}
        m = med[name]; print('--- ' + name)
        for l in out['c13b']:
            if l.startswith('ALL jobs') or l.startswith('without flipbook32'): print('  F328 one rate for all chips:', re.sub(r' +', ' ', l.split('jobs', 1)[0] if l.startswith('without') else l[8:].split('jobs', 1)[0]).replace('without flipbook32', '').replace('C raw (deg per unit loss)', 'raw').replace('C per reader', 'per reader').strip() + ', jobs' + re.sub(r' +', ' ', l.split('jobs', 2 if l.startswith('ALL') else 1)[-1].split('| median')[0]))
        w = [float(re.search(r'chi2/dof +([\d.]+)', l)[1]) for l in out['c13b'] if l.startswith('  ibm_')]; print('  F328 inside each chip: chi2/dof %.1f to %.1f' % (min(w), max(w)))
        print('  F328 chip medians per reader:', {c: float('%.3g' % v) for c, v in m.items()}, 'largest over smallest %.1f' % (max(m.values()) / min(m.values())))
        c = [(l[1:17].strip(), int(re.search(r'chips (\d)', l)[1]), float(re.search(r'chi2/dof +([\d.]+)', l)[1]), float(re.search(r'max/min ([\d.]+)', l)[1])) for l in out['cl4'] if 'spread max/min' in l]
        print('  F331 matched layout cells: %d, chi2/dof %.1f to %.1f, under 2 in %d | spread in the %d seven-chip cells %.1f to %.1f' % (len(c), min(x[2] for x in c), max(x[2] for x in c), sum(x[2] < 2 for x in c), sum(x[1] == 7 for x in c), min(x[3] for x in c if x[1] == 7), max(x[3] for x in c if x[1] == 7)))
        print('  F331 pulse length: ' + ' | '.join(re.sub(r' \(carrier.*', '', l).replace('C', 'rate', 1) for l in out['cl4'] if l.startswith('C/tau') or l.startswith('C*tau')) + ' | without it ' + next(re.search(r'spread ([\d.]+)', l)[1] for l in out['cl4'] if l.startswith('raw C per chip')))
        print('  F335 chip level:', next(l.strip().split(' (two-sided)')[0] for l in out['cl8'] if 'Spearman' in l and 'exact' in l)); print('  F335 inside each chip:', '; '.join(re.sub(r' +', ' ', re.sub(r' s2\[.*?\]', '', l.split('(jobs')[0])).replace(' median rho', '').strip() for l in out['cl8'] if 'median rho' in l))
        s = lambda v: max(v) / min(v); k = list(zz); r0 = s([m[x] / zz[x] for x in k]); print('  F335 six-chip spread %.2f, divided by the chip zz %.2f, exact permutation P %.3f' % (s([m[x] for x in k]), r0, np.mean([s([m[x] / z for x, z in zip(k, p)]) <= r0 + 1e-12 for p in itertools.permutations([zz[x] for x in k])])))
        k = [x for x in zz if x != 'phoenix']; print('  F335 without phoenix (its zz is 4 to 7 times the others): five-chip spread %.2f, divided by the chip zz %.2f' % (s([m[x] for x in k]), s([m[x] / zz[x] for x in k])))

def ownclock():

    import itertools
    D = {k: [r for r in v if r[0] == 'OK'] for k, v in json.load(open(os.path.normpath(H + '/../../checks/claims_ours/TRIANGLE_SYSTEM_raw_claims.json'))).items()}; D = {k: v for k, v in D.items() if v}
    F = {'T/W, crossed': lambda r: r[4] / r[3], 'T/O, one state': lambda r: r[4] / r[2], 'W/O, one state': lambda r: r[3] / r[2]}; chip = lambda k: k.split()[0]; C = sorted({chip(k) for k in D}); hh = ('boston', 'pittsburgh', 'kingston', 'fez', 'marrakesh'); hi = ('boston', 'pittsburgh'); four = hi + ('aachen', 'phoenix')
    print('%d reads in %d sets, %d chips' % (sum(map(len, D.values())), len(D), len(C)))
    for k, v in D.items(): print('  %-20s runs %-12s' % (k, ' '.join(str(r[1]) for r in v)) + ' | '.join('%s %.3f' % (n.split(',')[0], np.mean([g(r) for r in v])) for n, g in F.items()))
    M = {n: {c: np.mean([np.mean([g(r) for r in v]) for k, v in D.items() if chip(k) == c]) for c in C} for n, g in F.items()}
    for n, g in F.items():
        x = M[n]; gap = lambda a, b: min(x[c] for c in C if c in b) - max(x[c] for c in a); R = [(chip(k), g(r)) for k, v in D.items() for r in v if chip(k) in hh]
        m = lambda p: np.mean([y for c, y in R if c not in p]) - np.mean([y for c, y in R if c in p]); obs = m(hi); low = tuple(c for c in hh if c not in hi)
        print('%s: chips' % n, {c: float('%.3f' % v) for c, v in x.items()})
        print('   F273, five heavy-hex chips: clean gap %+.3f | F286(b), by read (%d): mean gap %.3f, as large in %d of 10 ways to pick two chips, clean gap %+.3f | F396, seven chips: four against three, clean gap %+.3f' % (gap(hi, low), len(R), obs, sum(m(p) >= obs - 1e-12 for p in itertools.combinations(hh, 2)), min(y for c, y in R if c in low) - max(y for c, y in R if c in hi), gap(four, low)))
    a, b, c = ([M[n][q] for q in C] for n in F); print('chip ranks: T/W with T/O %+.2f, T/W with W/O %+.2f, T/O with W/O %+.2f | spread between chips, sd of ln: ' % (spearmanr(a, b)[0], spearmanr(a, c)[0], spearmanr(b, c)[0]) + ', '.join('%s %.3f' % (n.split(',')[0], np.std(np.log(list(M[n].values())), ddof=1)) for n in M))

def det(lat, lon, ax, ay):
    n = np.array([-np.sin(lat) * np.cos(lon), -np.sin(lat) * np.sin(lon), np.cos(lat)]); e = np.array([-np.sin(lon), np.cos(lon), 0.]); u = lambda a: np.cos(a) * n + np.sin(a) * e; x, y = u(ax), u(ay); return .5 * (np.outer(x, x) - np.outer(y, y))
ARMS = dict(H=(.81079526383, -2.08405676917, 5.65487724844, 4.08408092164), L=(.53342313506, -1.58430937078, 4.40317772346, 2.83238139666), V=(.76151183984, .18333805213, .33916285222, 5.05155183261))
def polar():

    A, B = det(*ARMS['H']), det(*ARMS['L']); print('known answer: overlap of the two detectors %.3f (published: about -0.89)' % (2 * (A * B).sum()))
    g = np.random.default_rng(1); N = 400000; ra = g.uniform(0, 2 * np.pi, N); sd = g.uniform(-1, 1, N); cd = np.sqrt(1 - sd ** 2); psi = g.uniform(0, np.pi, N); ci = g.uniform(-1, 1, N)
    E = np.stack([-np.sin(ra), np.cos(ra), 0 * ra], 1); U = np.stack([-sd * np.cos(ra), -sd * np.sin(ra), cd], 1); X, Y = (np.cos(psi)[:, None] * p + s * np.sin(psi)[:, None] * q for p, q, s in ((E, U, 1), (U, E, -1)))
    f = lambda D, p, q: np.einsum('ni,ij,nj->n', p, D, q)
    def Z(D, turn=1): return (f(D, X, X) - f(D, Y, Y)) * (1 + ci ** 2) / 2 + 1j * turn * 2 * f(D, X, Y) * ci
    ang = lambda a, b: np.degrees(np.angle(a * np.conj(b))); wrap = lambda d: (d + 180) % 360 - 180; za, zb = Z(A), Z(B); w = (abs(za) ** 2 + abs(zb) ** 2) ** 1.5
    def q(v, ps): o = np.argsort(v); c = np.cumsum(w[o]) / w.sum(); return [v[o][min(np.searchsorted(c, p), N - 1)] for p in ps]
    off = wrap(ang(za, zb) - 180); print('angle off the flip from place on the sky and tilt alone, weighted by the volume each is heard in: 5/25/50/75/95%% %s deg | within 30 deg %.2f, within 45 deg %.2f' % (' '.join('%+.0f' % v for v in q(off, (.05, .25, .5, .75, .95))), w[abs(off) <= 30].sum() / w.sum(), w[abs(off) <= 45].sum() / w.sum()))
    print('the wave turned over whole at the source moves the angle by at most %.0e deg' % abs(wrap(ang(-za, -zb) - ang(za, zb))).max())
    rev = abs(wrap(ang(Z(A, -1), Z(B, -1)) - ang(za, zb))); print("the wave's turn direction reversed at the source moves it by 25/50/75/95%% %s deg | by over 40 deg in %.2f" % (' '.join('%.0f' % v for v in q(rev, (.25, .5, .75, .95))), w[rev > 40].sum() / w.sum()))

def place():

    import warnings; warnings.filterwarnings('ignore')
    from astropy.coordinates import ITRS, SkyCoord
    from astropy.time import Time
    from astropy.utils import iers
    iers.conf.auto_download = False; iers.conf.iers_degraded_accuracy = 'ignore'; n = SkyCoord('13h09m48.085s', '-23d22m53.343s', frame='icrs').transform_to(ITRS(obstime=Time(1187008882.4, format='gps'))).cartesian.xyz.value; n = n / np.linalg.norm(n)
    S = dict(H=(-2.16141492636e6, -3.83469517889e6, 4.60035022664e6), L=(-7.42760447238e4, -5.49628371971e6, 3.22425701744e6), V=(4.54637409900e6, 8.42989697626e5, 4.37857696241e6)); late = lambda a, b: -(np.array(S[a]) - np.array(S[b])) @ n / 299792458. * 1e3
    print('Hanford after Livingston %+.4f ms | known answer: Livingston after Virgo %+.1f ms (published: about 22)' % (late('H', 'L'), late('L', 'V'))); e = np.array([-n[1], n[0], 0.]); e /= np.linalg.norm(e); q = np.cross(n, e)
    def Z(k, tilt, psi, turn): X, Y, M, c = np.cos(psi) * e + np.sin(psi) * q, -np.sin(psi) * e + np.cos(psi) * q, det(*ARMS[k]), turn * np.cos(np.radians(tilt)); return (X @ M @ X - Y @ M @ Y) * (1 + c * c) / 2 + 2j * (X @ M @ Y) * c
    print('how well each hears this place, 1 is the best place: ' + ', '.join('%s %.2f' % (k, abs(Z(k, 0, 0., 1))) for k in S))
    for lo, hi in ((19, 25), (14, 28), (70, 80)):
        v = {t: [(np.degrees(np.angle(Z('L', i, p, t) * np.conj(Z('H', i, p, t)))) - 180 + 180) % 360 - 180 for i in np.linspace(lo, hi, 13) for p in np.linspace(0, np.pi, 181)] for t in (1, -1)}
        print('tilt %d to %d deg%s: angle off the flip %+.1f to %+.1f for one turn direction, %+.1f to %+.1f for the other, over every polarization angle' % (lo, hi, ' (not this event, for comparison)' if lo == 70 else '', min(v[1]), max(v[1]), min(v[-1]), max(v[-1])))
    f = np.arange(30., 400.); print('holding the angle at the flip when it is 15 deg off moves the delay by %s ms, for weights flat, 1/f and 1/f^2 over 30 to 400 Hz' % ', '.join('%.2f' % (15 / 360 * (w * f).sum() / (w * f * f).sum() * 1e3) for w in (f ** 0, 1 / f, f ** -2.)))

def count():

    print('what it is                       pitch over width | beats before it fades | beats per energy fade | energy held over energy lost in one beat')
    for name, x in (('merger ring, raw center 0.94', .94), ('flicker, pitch over width 2', 2 / np.pi), ('flicker, pitch over width 10', 10 / np.pi)):
        held = 1 / (1 - np.exp(-2 / x)); print('%-32s %.2f | %.2f | %.2f | %.2f | the last two differ by x%.2f' % (name, np.pi * x, x, x / 2, held, held / (x / 2)))
    print('a lit qubit losing 0.05 a pulse: pulses before it fades %.1f, held over lost in one pulse %.1f' % (-1 / np.log(.95), 1 / .05)); T = open(os.path.join(H, 'h2/ah30_det_out.txt')).read()
    m = re.search(r'T2 median g: (\S+) \| one-ring 95% band \[(\S+), (\S+)\], 99% band \[(\S+), (\S+)\]', T); g, a, b, c, d = (float(v) for v in m.groups()); n = int(re.search(r'usable in both detectors: (\d+) of', T)[1])
    s = ((b - a) / 2 / 1.96 + (d - c) / 2 / 2.576) / 2; lo, hi = (float(v) for v in re.search(r'GW250114_082203.*?floor (\S+?)\.\.(\S+?)\)', T).groups())
    print('F520: middle gap, Livingston over Hanford x%.2f | loudest merger GW250114, one ring read twice: up to x%.2f one way and x%.2f the other' % (np.exp(-g), np.exp(-lo), np.exp(hi)))
    print('  mergers like those %d for a 1.5 split seen 80%% of the time: about %.0f past the 95%% band, %.0f past the 99%% band (from the printed bands, taken as normal)' % (n, *(n * (s * (z + .84) / np.log(1.5)) ** 2 for z in (1.96, 2.576))))

def readers():
    g = lambda p, tail: {m[1]: (float(m[2]), float(m[3])) for m in re.finditer(r'(GW\d+_\d+)[^\n]*?x H\s+([\d.]+) L\s+([\d.]+)\s+g' if tail else r'(GW\d+(?:_\d+)?)[^\n]*?x H\s+([\d.]+)\s+L\s+([\d.]+)\s+g', open(os.path.join(H, p)).read())}
    A, B = g('h2/ah30_det_out.txt', 0), g('h2/ah30_det_lamp_out.txt', 1); K = sorted(set(A) & set(B)); a = np.array([np.log(A[k][0] / A[k][1]) for k in K]); b = np.array([np.log(B[k][0] / B[k][1]) for k in K])
    rk = lambda v: np.argsort(np.argsort(v)).astype(float); r = np.corrcoef(rk(a), rk(b))[0, 1]; rng = np.random.default_rng(22); s = np.array([np.corrcoef(rk(a), rk(rng.permutation(b)))[0, 1] for _ in range(20000)])
    print('F520, two readers of the same mergers: first reader %d mergers in both detectors, second %d, in both lists %d' % (len(A), len(B), len(K)))
    print('  Hanford over Livingston, same direction in both readers: %d of %d | rank correlation %+.2f, shuffled at or above it %.2f | middle gap x%.2f with the first reader, x%.2f with the second (Hanford over Livingston, the same %d)' % ((a * b > 0).sum(), len(K), r, (s >= r - 1e-12).mean(), np.exp(np.median(a)), np.exp(np.median(b)), len(K)))
    for k in ('GW230914_111401', 'GW231226_101520'): print('  %s: first reader H %.2f L %.2f | second reader H %.2f L %.2f' % ((k,) + A[k] + B[k]))
    m = re.search(r'median check_l ([\d.]+), median ring2 ([\d.]+), median ln ratio \+([\d.]+), within 1.5 times ([\d.]+), n (\d+)', open(os.path.join(H, 'h2/ah30_det_lamp_out.txt')).read()); print('  the pair count itself, %s mergers: first reader %s, second %s, middle ratio x%.2f, within 1.5 times of each other in %s | on the dial 1/(2 pi x): %.3f and %.3f' % (m[5], m[2], m[1], np.exp(float(m[3])), m[4], 1 / (2 * np.pi * float(m[2])), 1 / (2 * np.pi * float(m[1]))))

    bank = lambda *n: np.concatenate([np.load(p)['rows'] for s in n for p in sorted(glob.glob(os.path.join(H, 'h2/ah30_det', s + '_[0-9].npz')))]); L, C = bank('lamp'), bank('cal', 'ver', 'ver2'); L = L[np.isfinite(L[:, 4])]; E = {'first': [], 'second': []}
    for f, t, p, e in ((4, 5, 7, 8), (9, 10, 12, 13)): s = (L[:, p] < .01) & (L[:, e] == 0); E['second'].append(np.c_[L[s, 2] * L[s, 3], L[s, f] * L[s, t], L[s, p - 1]])
    for f, t, q, tt in ((5, 6, 7, 3), (8, 9, 10, 4)): s = (C[:, q] >= 4.2) & (C[:, 2] >= 50) & (C[:, 2] <= 200) & (C[:, tt] >= .005) & (C[:, tt] <= .035); E['first'].append(np.c_[C[s, 2] * C[s, tt], C[s, f] * C[s, t], C[s, q]])
    o = {}
    for k, v in E.items():
        v = np.concatenate(v); s = (v[:, 0] >= .6) & (v[:, 0] < 2.2); e = np.log(v[s, 1] / v[s, 0]); q = v[s, 2]; o[k] = e[q <= np.median(q)]; print('  planted rings of 0.6 to 2.2 cycles, one detector, %s reader: read over true, middle x%.2f, two thirds of them x%.2f to x%.2f (n %d)' % (k, *np.exp(np.percentile(e, (50, 16, 84))), len(e)))
    n, want = int(m[5]), float(m[3]); d = np.array([np.median(rng.choice(o['second'], n) - rng.choice(o['first'], n)) for _ in range(20000)]); print('  middle ratio of %d independent planted pairs, quieter half of each bank: 95 in 100 between x%.2f and x%.2f; at or above the x%.2f seen: %d of 20000' % (n, *np.exp(np.percentile(d, (2.5, 97.5))), np.exp(want), (d >= want).sum()))
    P = np.array([[float(a), float(b)] for a, b in re.findall(r'\| pair\s+([\d.]+), ring2 pair\s+([\d.]+) \|', open(os.path.join(H, 'h2/ah30_det_lamp_out.txt')).read())]); print('  mergers printed one by one: the second reader counts more on %d of %d' % ((P[:, 0] > P[:, 1]).sum(), len(P)))

def carried():
    P = os.path.join(H, '../../checks/reads_seat/three_seats/'); L = open(P + 'own_t1_llr_out.txt').read(); L = L[L.index('== TEST B again'):]
    R = [(int(m[1]), int(m[2]), float(m[3]), float(m[4])) for m in re.finditer(r'\n q(\d+)\s+\|\s+(\d+) \|\s+(\d+),\s+\d+ \|\s+([\d.]+) \|', L)]; r = np.array([c / t for _, _, t, c in R]); s = int((r < 1).sum()); n = len(R)
    from math import comb
    print("marrakesh, the carried 1's best clock against that qubit's own T1 (28 Sep record): shorter on %d of %d, a fair coin gives that many or more in %.4f | middle ratio %.2f" % (s, n, sum(comb(n, k) for k in range(s, n + 1)) / 2 ** n, np.median(r)))
    big = np.array([e for _, e, _, _ in R]) >= 40; print('  only the %d with 40 or more carried events: shorter on %d, middle ratio %.2f' % (big.sum(), (r[big] < 1).sum(), np.median(r[big])))
    C = [(int(m[1]), int(m[2]), *(float(m[k]) for k in range(3, 8))) for m in re.finditer(r'\n q(\d+)\s+\|\s+(\d+) \|\s+([-\d.]+),\s+([-\d.]+) \|\s+([-\d.na]+),\s+([-\d.]+),\s+([-\d.]+)', open(P + 'own_t1_cloud_out.txt').read())]
    apart = [c for c in C if c[3] >= .95 and c[2] <= c[3] - .05]; print('  first pulse, qubits whose FRESH 1 lands at the |1> place (0.95 or more) while the carried one lands at least 0.05 short of it: %d of %d: %s' % (len(apart), sum(c[3] >= .95 for c in C), ', '.join('q%d %.2f against %.2f (%d events)' % (c[0], c[2], c[3], c[1]) for c in apart)))

DIPS = {'RXTE': '1526 1333 >1800 562 554 542 767 >515 766 >410 1000 >440 884 >1430 1411 >1400 756 >400 >1830 1125 1009 >540 1076 948 >530 955 >740 1470 >700 1828 >1400 925 1140 >815 >1800 >1400 140 72 82 1975 857 >1400 >1000 >200 794 >700 827', 'INTEGRAL': '1826 1727 130 180 600 420 460'}
def dips():
    R = [(k, v) for k, s in DIPS.items() for v in s.split()]; full = [(k, float(v)) for k, v in R if v[0] != '>']; L = [v for _, v in full]
    print('dips with radio beside them %d | full length %d, of those RXTE %d | cut short %d | full lengths %.0f to %.0f s, under 200 s: %d' % (len(R), len(full), sum(k == 'RXTE' for k, _ in full), len(R) - len(full), min(L), max(L), sum(v < 200 for v in L)))

def lit12():

    B = os.path.dirname(os.path.dirname(H)) + '/arxiv_one_readout/'; rng = np.random.default_rng(1); runs = []
    R = [('fez', 'length_run/results_fez.text'), ('fez r2', 'length_repeat/r2/fez/results_fez_r2.text'), ('kingston', 'length_run/results_kingston.text'), ('kingston rep', 'length_repeat/results_kingston_repeat.text'), ('kingston r2', 'length_repeat/r2/kingston/results_kingston_r2.text'), ('marrakesh', 'length_run/results_marrakesh.text')]
    def draws(x, lo, hi, n=200000): z = rng.standard_normal(n); return np.log(x) + np.where(z < 0, z * (np.log(x) - np.log(lo)) / 1.96, z * (np.log(hi) - np.log(x)) / 1.96)
    print('stretch: 1 keeps its own count, 0 keeps our microseconds')
    for name, path in R:
        t = open(B + path).read(); a, b = map(float, re.search(r'L1 ([\d.]+) us\s+L2 ([\d.]+) us', t).groups()); k = np.log(b / a); cells = []
        for N in (4, 8):
            D = {L: tuple(map(float, m)) for L, *m in re.findall(r'R4 measured qubit, P\(1\) idle minus readout, N=%d (L[12]): \+([\d.]+) \[\+([\d.]+), \+([\d.]+)\]' % N, t)}
            d = 1 - (draws(*D['L2']) - draws(*D['L1'])) / k; cells.append(d); lo, hi = np.percentile(d, [2.5, 97.5])
            print('  %-13s N=%d readout cut to x%.3f of its length | stretch %+.2f [%+.2f, %+.2f] interval not proven | leaves out 1: %s, leaves out 0: %s' % (name, N, b / a, 1 - np.log(D['L2'][0] / D['L1'][0]) / k, lo, hi, hi < 1, lo > 0))
        runs.append((name, *(lambda m: (np.median(m), m.std()))((cells[0] + cells[1]) / 2)))
    w = np.array([1 / s ** 2 for _, _, s in runs]); x = np.array([m for _, m, _ in runs]); mean = (w * x).sum() / w.sum()
    print('six runs, weighted by their widths: %+.2f +- %.2f, chi2/dof about it %.2f | by processor: %s (1.96 widths, intervals not proven)' % (mean, 1.96 / np.sqrt(w.sum()), ((x - mean) ** 2 * w).sum() / 5, ', '.join('%s %+.2f +- %.2f' % (c, (w[i] * x[i]).sum() / w[i].sum(), 1.96 / np.sqrt(w[i].sum())) for c in ('fez', 'kingston', 'marrakesh') for i in [[j for j, r in enumerate(runs) if r[0].startswith(c)]])))

def ringnull():

    Q = load(H + '/ring_reread.py'); J = json.load(open(H + '/ring_reread.json')); A = Q['names'](); T = Q['table'](J, A); gaps, near, WIN, K = Q['gaps'], Q['near'], Q['WIN'], Q['K']; N = 20000
    assert not [e for v in A.values() for e in v if e in Q['R'].HELD]
    def matched(g, w, k, without=()):
        ev, a, b = gaps(T, g, w, 2.); _, _, F, S, _ = T['control', w]; _, _, f, s, _ = T[g, w]; d = np.array([np.argsort(np.hypot((F - q) / F.std(), (S - r) / S.std()))[:k] for q, r in zip(f, s)]); G = np.random.default_rng(1)
        keep = np.array([x not in without for x in ev]); a, d = a[keep], d[keep]; n = b[:, 0][d[np.arange(len(d))[None], G.integers(0, k, (N, len(d)))]].mean(1); o = a[:, 0].mean()
        return 'n %d x%.2f, %d below, matched groups as low %.4f, as high %.4f' % (len(a), np.exp(o), (a[:, 0] < 0).sum(), (n <= o).mean(), (n >= o).mean()), (n <= o).mean()
    print('second mergers, cycles per fade over like controls, against groups matched in pitch and strength')
    for w in WIN: print('  %-9s nearest 20: %s | nearest 40: %s' % (w, matched('second', w, 20)[0], matched('second', w, 40)[0].split('below, ')[1]))
    ev = list(gaps(T, 'second', 'before5')[0]); one = [(matched('second', 'before5', 20, [e])[1], e) for e in ev]; old = ['GW190412', 'GW190521', 'GW191109_010717', 'GW170809']; low = ['GW190521', 'GW191109_010717', 'GW231123_135430', 'GW190519_153544']
    print('  before5, leaving one out: as low %.4f (without %s) to %.4f (without %s)' % (*min(one), *max(one)))
    for nm, out in (("the nine the sealed read did not use", old), ("the sealed read's four", [e for e in ev if e not in old]), ('without the four lowest-pitched', low)): print('  before5, %s: %s' % (nm, matched('second', 'before5', 20, out)[0]))
    base = {w: gaps(T, 'second', w)[2][:, 0] for w in WIN}; obs = [gaps(T, 'second', w)[1][:, 0].mean() for w in WIN]; ab = {}
    for off in ('0', '5', '10'):
        def f(g): x, y = T[g, 'after' + off], T[g, 'before' + off]; return x[1] - y[1], y[2], (x[3] + y[3]) / 2
        X0, F, S = f('control'); ab[off] = np.array([X0[i, 0] - np.median(X0[near(F[i], S[i], F, S, i)][:, 0]) for i in range(len(F))]); X, q, r = f('second'); obs.append(np.mean([x[0] - np.median(X0[near(a, b, F, S)][:, 0]) for x, a, b in zip(X, q, r)]))
    G = np.random.default_rng(1); M = np.array([[base[w][i].mean() for w in WIN] + [ab[o][i].mean() for o in ab] for i in (G.choice(len(ab['0']), len(ev), replace=False) for _ in range(N))]); c, sd = M.mean(0), M.std(0)
    print('  all nine readings of the group (six windows, three after over before): %s | a random control group has one as far out as the farthest %.2f of the time' % (', '.join('%s x%.2f' % (n, np.exp(o)) for n, o in zip(list(WIN) + ['5ms'.replace('5ms', 'after/before ' + o) for o in ab], obs)), (np.abs((M - c) / sd).max(1) >= np.abs((np.array(obs) - c) / sd).max()).mean()))

def arms():

    old = sys.argv; K = load(H + '/ah35_known2.py'); P = K['P']; span = collections.defaultdict(lambda: collections.defaultdict(list)); rows = []
    for r in csv.DictReader(open(H + '/raw/ah35/pitch.tsv'), delimiter='\t'): span[r['outburst']][r['phase']].append(float(r['radio_mjd']))
    def arm(t):
        for d in span.values():
            if 'rise' in d and 'decay' in d:
                if min(d['rise']) - 60 <= t <= max(d['rise']) + 15 and t < min(d['decay']): return 'rising'
                if min(d['decay']) - 15 <= t <= max(d['decay']) + 60 and t > max(d['rise']): return 'falling'
        return 'neither'
    for q in K['T']['marcel']():
        if q[3].startswith('C') and q[0] in P['META']:
            m, ok = P['real'](q[0], K['W'])[:2]
            if ok: rows.append((np.log10(float(re.search(r'[\d.]+', q[2])[0])), m[0][0], arm(float(q[1])), q[0]))
    x, y, a, o = (np.array(v) for v in zip(*rows)); ratio = y - (K['HEIGHT'] + K['SLOPE'] * x); held = np.isin(o, [r[1] for r in K['rows'](False)]); k = (x >= np.log10(.05)) & (x <= np.log10(1.5))
    print("half-power pitch over the first check's sealed line, published pitches 0.05 to 1.5 Hz: " + ' | '.join('%s x%.2f (%d pointings)' % (s, 10 ** np.median(ratio[k & (a == s)]), (k & (a == s)).sum()) for s in ('rising', 'neither', 'falling')))
    print('  held-out half behind the second gate: ' + ', '.join('%d %s' % ((k & held & (a == s)).sum(), s) for s in ('rising', 'neither', 'falling')))
    k &= a != 'neither'; f = (a[k] == 'falling').astype(float); step = lambda i: np.linalg.lstsq(np.column_stack([np.ones(len(i)), x[k][i], f[i]]), y[k][i], rcond=None)[0][2]; al = np.arange(k.sum()); s0 = step(al); one = [step(np.delete(al, j)) for j in np.where(f > 0)[0]]
    print('  at the same published pitch the falling pointings read x%.2f of the rising ones; x%.2f to x%.2f with any one of the falling left out (interval not proven)' % (10 ** s0, 10 ** min(one), 10 ** max(one)))
    sys.argv = ['x', 'read']; A = {'__file__': H + '/ah35.py', '__name__': 'x'}
    try: exec(compile(open(H + '/ah35.py').read(), 'ah35.py', 'exec'), A)
    finally: sys.argv = old
    L, Q, V = A['LIGHT'], A['PITCH'][:, 0], A['radio'](); up, dn = A['ARM'] < 0, A['ARM'] > 0
    def gap(Q, v): i = (up | dn) & (Q >= max(Q[up].min(), Q[dn].min())) & (Q <= min(Q[up].max(), Q[dn].max())); return np.linalg.lstsq(np.column_stack([np.ones(i.sum()), Q[i], dn[i]]), v[i], rcond=None)[0][2], (i & up).sum(), (i & dn).sum()
    for nm, z in (('as filed', Q), ('falling days moved up by that step', Q - s0 * dn)): r, n1, n2 = gap(z, V); print('radio at the same pitch, plain lines, falling over rising, %s: x%.2f (%d rising, %d falling days share the range) | radio goes with the pitch %.2f, with the light %.2f' % (nm, 10 ** r, n1, n2, np.corrcoef(z, V)[0, 1], np.corrcoef(L, V)[0, 1]))
    g = gap(Q, L)[0]; m = gap(Q, V)[0]; b = load(H + '/ah33.py'); X3, Y3, up3 = b['X'], b['Y'], np.array([r['ph'] == 'rise' for r in b['use']]); O3, O5 = np.array(b['O']), np.array(A['OB']); fit = lambda x, y: np.polyfit(x, y, 1)[0]
    print('light at the same pitch, falling over rising: x%.3f. What that light alone makes of the radio, by where the slope comes from (seen: x%.2f by plain lines, x0.36 by the first check):' % (10 ** g, 10 ** m))
    for nm, X, Y, O in (("AH33's 84 days, rise and fall together (as filed)", X3, Y3, None), ("AH33's 30 rising days", X3[up3], Y3[up3], O3[up3]), ('the 26 rising days read here', L[up], V[up], O5[up])):
        s = fit(X, Y); lo = [] if O is None else [fit(X[O != u], Y[O != u]) for u in np.unique(O)]; print('  %-50s slope %.3f -> x%.2f%s, seen over that x%.1f' % (nm, s, 10 ** (g * s), ' (x%.2f to x%.2f with any one outburst left out)' % (10 ** (g * max(lo)), 10 ** (g * min(lo))) if lo else '', 10 ** (m - g * s)))
    c = np.polyfit(L[up], V[up], 1); r = V[dn] - np.polyval(c, L[dn]); print("falling days against the 26 rising days' own light line carried down: middle x%.2f, %d of %d above it; falling days inside the rising days' light: %d of %d" % (10 ** np.median(r), (r > 0).sum(), dn.sum(), (L[dn] >= L[up].min()).sum(), dn.sum()))

def dipdata():
    ""
    G = load(H + '/grs1915_dips.py'); R, T = G['data'](); return G, R, T
def f522():
    ""
    import itertools
    from scipy.stats import rankdata
    G, R, T = dipdata(); rank, shuffled, partial, days, SETS, COLS = (G[k] for k in ('rank', 'shuffled', 'partial', 'days', 'SETS', 'COLS')); full = SETS[0][1]; g = np.random.default_rng(1); vote = lambda v, by: np.array([np.mean(v[by == u]) for u in sorted(set(by))])
    Q = [r for r in R.values() if full(r) and np.isfinite(r['height'])]; day = np.array([r['day'] for r in Q]); U = np.array(sorted(set(day))); lp, th = (np.log([r[k] for r in Q]) for k in ('low_pitch', 'height')); ix = np.array([int(r['index']) for r in Q]); x, y, di = vote(lp, day), vote(th, day), vote(ix.astype(float), day); lo = U != 52171
    sea = np.cumsum(np.r_[0, np.diff(U) > 100]); s = sea[np.searchsorted(U, day)]; a, b = vote(lp, s), vote(th, s); one = [rank(lp[p], th[p]) for p in ([g.choice(np.flatnonzero(day == u)) for u in U] for _ in range(4000))]; big = day[np.isin(s, np.bincount(sea).argmax())]; w = np.isin(day, big)
    print('THE VOTE: a day %+.2f (%.3f, %d days) | a dip %+.2f (%d dips) | one dip drawn a day %+.2f, %+.2f to %+.2f | a season, a gap over 100 days starting a new one, %+.2f (%.3f, %d seasons), without the short-dip season %+.2f | without the biggest season (%d days, MJD %d to %d) %+.2f (%.3f), inside it %+.2f' % (rank(x, y), shuffled(x, y), len(U), rank(lp, th), len(Q), np.median(one), *np.percentile(one, [2.5, 97.5]), rank(a, b), shuffled(a, b), len(a), rank(*(np.delete(v, sea[np.searchsorted(U, 52171)]) for v in (a, b))), len(set(big)), big.min(), big.max(), rank(vote(lp[~w], day[~w]), vote(th[~w], day[~w])), shuffled(vote(lp[~w], day[~w]), vote(th[~w], day[~w])), rank(vote(lp[w], day[w]), vote(th[w], day[w]))))
    Z = Q + [R[n] for n in (34, 45)]; up = dn = 0; o = []
    for d in sorted({r['day'] for r in Z}):
        v = [r for r in Z if r['day'] == d]; P = [(p, q) for p, q in itertools.combinations(v, 2) if abs(p['height'] - q['height']) > .01]; k = sum((p['low_pitch'] - q['low_pitch']) * (p['height'] - q['height']) < 0 for p, q in P); up += k; dn += len(P) - k
        if P: o.append('%d %s' % (d, ', '.join('%.2f threw %.0f' % (r['low_pitch'], r['height']) for r in sorted(v, key=lambda r: r['low_pitch']))))
    print('INSIDE ONE DAY, dips over 200 s: the deeper dip threw more in %d pairs, less in %d | ' % (up, dn) + ' | '.join(o))
    for i in (1, 2, 3): m = (ix == i) & (day != 52171); print("THE RADIO UNDER THE FLARE, the paper's index %d: %d dips over 200 s on %d days, bottom %.2f a second, throw %.0f mJy" % (i, m.sum(), len(set(day[m])), np.exp(vote(lp[m], day[m]).mean()), np.exp(vote(th[m], day[m]).mean())))
    hi = di >= 2.5; strat = lambda yy: sum(np.corrcoef(rankdata(x[m]), rankdata(yy[m]))[0, 1] * m.sum() for m in (hi, ~hi)) / len(x); z0 = strat(y); n = []
    for _ in range(20000):
        yy = y.copy()
        for m in (hi, ~hi): yy[m] = g.permutation(yy[m])
        n.append(strat(yy))
    for tag, k in (('14 days', lo | True), ('without the short-dip day', lo)): print('   %s: throw against the index %+.2f (%.3f), index against the bottom %+.2f | the bottom with the index held fixed %+.2f (%.3f)' % (tag, rank(di[k], y[k]), shuffled(di[k], y[k]), rank(di[k], x[k]), *partial(x[k], y[k], di[k])))
    print('   days of index 3 (%d) and the rest (%d) ranked apart: %+.2f and %+.2f, together %+.2f, shuffled inside each as strong %.3f' % (hi.sum(), (~hi).sum(), rank(x[hi], y[hi]), rank(x[~hi], y[~hi]), z0, np.mean(np.abs(n) >= abs(z0) - 1e-9)))
    n = [rank(x, vote(th + g.normal(size=len(th)) * np.array((.1, .2, .5))[ix - 1], day)) for _ in range(4000)]; print('NOISE ON THE THROWS, 10, 20 and 50%% by index: %+.2f in the middle, %+.2f to %+.2f' % (np.median(n), *np.percentile(n, [2.5, 97.5])))
    for tag, pick in (('14 days', full), ('without the short-dip day', lambda r: full(r) and r['day'] != 52171)):
        D0, a0, b0, _ = days(R, 'low_pitch', 'height', pick); o = ['date %+.2f (%.3f)' % partial(a0, b0, np.array(D0, float))]
        for t, k in (('light outside the dips', 'level_outside'), ('lowest light', 'low_light'), ('light before the spike', 'end_light'), ('height of the spike', 'spike'), ('top band over bottom band', 'hard'), ('seconds', 'printed')): D, c, _, _ = days(R, k, 'height', pick); o.append('%s %+.2f (%.3f)' % (t, *partial(a0, b0, c)) if D == D0 else t + ' missing days')
        print('A THIRD THING HELD FIXED, what the bottom keeps, %s: ' % tag + ' | '.join(o))
    trk = {r['row']: np.array(r['_nu']) for r in json.load(open(G['X'] + 'dips.json')) if r['row']}
    for n, r in R.items(): v, e = trk[n], r['end_pitch']; r['low_over_end'] = r['low_pitch'] / e; r['low_over_mean'] = r['low_pitch'] / float(v.mean()); r['end_less_low'] = e - r['low_pitch']; r['share_out'] = float(np.maximum(e - v, 0).sum() / (e * len(v))); r['beats_out'] = float(np.maximum(5.5 - v, 0).sum())
    own = (('lowest over end pitch', 'low_over_end'), ('lowest over mean pitch', 'low_over_mean'), ('end less lowest', 'end_less_low'), ('share of its beats left out', 'share_out'), ('beats left out below 5.5 a second', 'beats_out')); clean = SETS[2][1]
    for tag, pick in (('14 days', full), ('without the short-dip day', lambda r: full(r) and r['day'] != 52171), ('index 1 and 2', clean), ('index 1 and 2, without the short-dip day', lambda r: clean(r) and r['day'] != 52171)): print('IN ITS OWN TERMS, against the throw, %s: ' % tag + ' | '.join('%s %+.2f (%.3f)' % (t, rank(*(q := days(R, k, 'height', pick))[1:3]), shuffled(*q[1:3])) for t, k in own))
    A = json.load(open(G['X'] + 'dips.json')); k15 = lambda v: np.convolve(np.pad(v, 7, mode='edge'), np.ones(15) / 15, 'valid'); lon = [r for r in A if r['cut'] not in ('start', 'both') and r['sec'] > 200]
    for r in sorted((q for q in A if q['row'] in (37, 38, 39)), key=lambda q: q['sec']): v = np.array([k15(np.array(q['_nu']))[:r['sec']].min() for q in lon]); print('CAN A SHORT DIP SINK LOW? dip %d ended after %d s at %.2f a second; %d long dips had sunk to %.2f by then, middle half %.2f to %.2f' % (r['row'], r['sec'], r['low_pitch'], len(lon), np.median(v), *np.percentile(v, [25, 75])))
    v = [r['low_at'] for r in lon]; print('   the long dips reached their own bottom %d s after the start in the middle, %d s at the soonest' % (np.median(v), min(v)))
    B = Z + [R[38], R[39]]; X = np.array([r['low_pitch'] for r in B]); Y = np.array([r['height'] if np.isfinite(r['height']) else 0. for r in B]); d = np.array([r['day'] for r in B]); none = np.array([r['row'] in (38, 39) for r in B]); sh = d == 52171; I = np.array([r['index'] for r in B])
    wd = np.array([1 / (d == u).sum() for u in d])
    def line(k, whole=False): w = wd[k] if whole else np.array([1 / (d[k] == u).sum() for u in d[k]]); M = np.c_[np.ones(len(d[k])), X[k]]; return np.linalg.solve(M.T @ (w[:, None] * M), M.T @ (w * Y[k]))
    for tag, k in (('all 26, the two with no throw put in at zero', none | True), ('without those two', ~none), ('without that whole day', ~sh), ('that day out, index 1 and 2', ~sh & (I != '3')), ('that day out, index 3', ~sh & (I == '3'))): c = line(k); print('THE ZERO, %s: %.0f %+.1f x pitch, zero at %.2f; it says %.0f, %.0f, %.0f mJy for that day\'s bottoms 4.76, 5.47, 5.66 (seen 9, under 3, under 3)' % (tag, *c, -c[0] / c[1], *(c[0] + c[1] * v for v in (4.76, 5.47, 5.66))))
    L = sorted(set(d[~sh])); c = np.array([line(np.concatenate([np.flatnonzero(d == u) for u in g.choice(L, len(L))]), True) for _ in range(4000)]); v = c[:, 0] + 5.5 * c[:, 1]; print('   the long dips alone at 5.5 a second, days redrawn: %.0f mJy, %.0f to %.0f (interval not proven) | the paper\'s form in seconds, mJy at 72, 82, 140 s: %s' % (np.median(v), *np.percentile(v, [2.5, 97.5]), ' | '.join('%s (zero %.0f s, rise %.0f s) %s' % (n, z, r, ', '.join('%.1f' % g(q) for q in (72, 82, 140))) for n, (g, a_, z, r) in lengths().items())))
    M = np.c_[np.ones(len(U)), np.exp(x), di]; e = lambda C, k: np.sqrt(np.mean([(np.exp(y[k][i]) - C[k][i] @ np.linalg.lstsq(np.delete(C[k], i, 0), np.exp(np.delete(y[k], i)), rcond=None)[0]) ** 2 for i in range(k.sum())]))
    for tag, k in (('14 days', lo | True), ('without the short-dip day', lo)): print('A DAY NOT SEEN, one vote a day, straight lines, %s: missed by %.1f mJy with nothing, %.1f with the bottom, %.1f with the index, %.1f with both' % (tag, *(e(M[:, c], k) for c in ([0], [0, 1], [0, 2], [0, 1, 2]))))
def f522count():
    ""
    from scipy.stats import rankdata
    G, R, T = dipdata(); days, SETS, COLS = G['days'], G['SETS'], G['COLS']; N = 20000; z = lambda v: (rankdata(v) - rankdata(v).mean()) / rankdata(v).std(); D0 = days(R, 'low_pitch', 'height', SETS[0][1])[0]; P = np.argsort(np.random.default_rng(7).random((N, len(D0))), 1); own = 'beats phase mean_pitch low_at climb_s climb_beats low_pitch low_pitch60 pitch_at_dark bottom_s early_pitch early_fall end_pitch'.split(); ks = [k for k, _ in COLS]
    def pv(c, t, pick):
        D, a, b, _ = days(R, c, t, pick)
        if len(D) < 6: return None
        m = np.abs(z(b)[np.argsort(np.argsort(P[:, [D0.index(u) for u in D]], 1), 1)] @ z(a)) / len(D); return (N - np.searchsorted(np.sort(m), m - 1e-9)) / N, (m >= abs(z(a) @ z(b)) / len(D) - 1e-9).mean()
    p0 = pv('low_pitch', 'height', SETS[0][1])[1]; print('lowest pitch against throw height, every full dip: %.4f' % p0)
    for tag, cs, ts, ss in (("the watch's own columns", [k for k in ks if k in own], ('height',), SETS[:1]), ('every column', ks, ('height',), SETS[:1]), ('every column, three measures of the throw', ks, ('height', 'fluence', 'width'), SETS[:1]), ('every column, three measures, four sets of dips', ks, ('height', 'fluence', 'width'), SETS)): v = [(q, c, s[0]) for s in ss for t in ts for c in cs if (q := pv(c, t, s[1])) is not None]; M = np.min([q[0][0] for q in v], 0); print('   %-50s %3d readings: one that unlikely turns up in %.2f of shuffled days' % (tag, len(v), (M <= p0 + 1e-9).mean()))
def f522end():
    ""
    G, R, T = dipdata(); A = json.load(open(G['X'] + 'dips.json')); W = [r for r in A if not r['cut']]; grp = lambda r: r['obs'][:11]; ep = G['epoch']; U = sorted({grp(r) for r in W}); sp = lambda f, V: np.exp(np.std([np.mean([np.log(f(r)) for r in V if grp(r) == u]) for u in sorted({grp(r) for r in V})], ddof=1)); at = lambda r, i: np.median(np.array(r['_nu'])[i - 10:i + 10])
    M = np.concatenate([np.c_[np.log(np.array(r['_L'])[::5]), np.tile([float(ep(r['obs']) == u) for u in (3, 4, 5)], (len(r['_L'][::5]), 1))] for r in W]); p = np.linalg.lstsq(M, np.concatenate([np.log(np.array(r['_nu'])[::5]) for r in W]), rcond=None)[0][0]
    print('%d whole dips, %d pointing groups | just before the spike: pitch x%.2f, light x%.2f; the pitch goes as the light to the %.2f power across the dips, so that light is a pitch spread of x%.2f' % (len(W), len(U), sp(lambda r: r['end_pitch'], W), sp(lambda r: r['end_light'], W), p, sp(lambda r: r['end_light'], W) ** p))
    V = [r for r in W if r['sec'] > 200]; S = [r for r in A if r['cut'] not in ('start', 'both') and r['sec'] > 200]; print('   dips over 200 s, spread of the pitch at one distance from the spike: ' + ', '.join('%d s x%.2f' % (q, sp(lambda r: at(r, len(r['_nu']) - q), V)) for q in (15, 30, 60, 100, 150, 200)) + ' | from the start: ' + ', '.join('%d s x%.2f' % (q, sp(lambda r: at(r, q), S)) for q in (15, 30, 60, 100)))
    q = np.array([float(r['fluence_Jys']) / (float(r['height_mJy']) * float(r['width_s']) / 1000) for r in T.values() if r['height_mJy'] and r['fluence_Jys']]); v = np.linspace(1e-3, 60, 2000001); t = (v ** 3 * (1 - np.exp(-v ** -7.))).max(); fl = (v ** 3 * (1 - np.exp(-v ** -7.))).sum() * (v[1] - v[0]); print("THE SCALE: the paper's flare shape tops out at %.3f of the height it prints (S_max), so on a flare's own top the line is %.0f - %.1f x pitch and their 2 mJy limit is %.1f on the printed scale; its area is %.2f x S_max x t0, as their own areas say (middle %.2f, middle half %.2f to %.2f, all %d flares; %.2f if S_max were the top)" % (t, 174.7 * t, 31.88 * t, 2 / t, fl, np.median(q), *np.percentile(q, [25, 75]), len(q), fl / t))
    LR = lengths(); each = lambda F, P: F * P / (fl * 1160); low = lambda h: (174.7 - h) / 31.88
    print('CLASS THETA, MJD 50706 (astro-ph/0112044: dips 450 to 750 s, under 3 min apart, radio 5 to 30 mJy): one flare a dip, %d s apart, t0 1160 s, is %.0f to %.0f mJy each; the seconds form at 450 and 750 s says %s; the line needs bottoms at %.1f to %.1f a second' % (780, each(5, 780), each(30, 780), ' | '.join('%s %.0f and %.0f' % (n, g(450), g(750)) for n, (g, *_) in LR.items()), low(each(30, 780)), low(each(5, 780))))
    print("CLASS ALPHA, bottoms 2.7, 2.7, 3.1 a second (astro-ph/0510061, table 4): the line says %.0f to %.0f mJy printed scale, %.0f to %.0f at the flare's own top; in print: infrared about 30 mJy after each, against 60 to 200 after their group 1 beta dips at 2.2 to 2.4 and about 30 after one beta dip at 2.2 for 60 s; radio moving between 10 and 30, 10 and 50, 5 and 35 mJy on MJD 50576, 50596, 50597" % (174.7 - 31.88 * 3.1, 174.7 - 31.88 * 2.7, (174.7 - 31.88 * 3.1) * t, (174.7 - 31.88 * 2.7) * t))
DIPSET = {'as filed': {}, 'jumps of 1.5% a second': dict(sig=.015), 'jumps of 6%': dict(sig=.06), 'floor at 1.1 a second': dict(lo=1.1), 'windows of 8 s': dict(win=8), 'averaged over 31 s': dict(sm=31), 'averaged over 5 s': dict(sm=5)}
def dipone(a):
    ""
    G, (row, o, a, b, cut) = DIPG[0], a; F, s, x, ok, on = G['light'](o); W0 = G['WIN']; out = []
    for q in DIPSET.values():
        G['WIN'] = q.get('win', W0); S, f = G['spectra'](x, ok); G['WIN'] = W0; nu, sc = G['ridge'](S, f, a, b, sig=q.get('sig', .03), lo=q.get('lo', 1.5)); nu = G['fill'](np.where(np.isfinite(F[a:b]) & np.isfinite(S[a:b]).all(1), nu, np.nan)); n = q.get('sm', 15); m = np.convolve(np.pad(nu, n // 2, mode='edge'), np.ones(n) / n, 'valid'); i = int(m.argmin()); out.append((float(m.min()), float(np.mean(sc[max(i - 15, 0):i + 15] > np.log(3)))))
    return row, out
DIPG = []
def f522read():
    ""
    import multiprocessing as mp
    from concurrent.futures import ProcessPoolExecutor
    G, R, T = dipdata(); DIPG.append(G); full = G['SETS'][0][1]; D = [d for d in G['DIPS'] if d[0] and ((full(R[d[0]]) and np.isfinite(R[d[0]]['height'])) or d[0] in (38, 39))]
    with ProcessPoolExecutor(8, mp_context=mp.get_context('fork')) as ex: O = dict(ex.map(dipone, D))
    keep = {r['row']: r for r in R.values() if full(r) and np.isfinite(r['height'])}
    for i, tag in enumerate(DIPSET):
        for n, r in keep.items(): r['alt'] = O[n][i][0]
        d, a, b, _ = G['days'](keep, 'alt', 'height', full); k = np.array(d) != 52171; q = np.array([r['alt'] / r['low_pitch'] for r in keep.values()]); print('%-24s bottoms x%.2f to x%.2f of the filed ones | rank %+.2f, without the short-dip day %+.2f | the two with no throw %.2f, %.2f' % (tag, q.min(), q.max(), G['rank'](a, b), G['rank'](a[k], b[k]), O[39][i][0], O[38][i][0]))
    v = [O[n][0][1] for n in O]; print('at the bottom the beat stands over its surroundings by 3 in %.0f%% to %.0f%% of the seconds, %d dips' % (100 * min(v), 100 * max(v), len(v)))

TB = {}
def t1base():
    ""
    import importlib.util, sqlite3
    sys.dont_write_bytecode = True; S = os.path.abspath(H + '/../../checks/reads_seat/three_seats') + '/'; sys.path.insert(0, S); spec = importlib.util.spec_from_file_location('own_t1_llr', S + 'own_t1_llr.py'); L = importlib.util.module_from_spec(spec); spec.loader.exec_module(L)
    O = L.O; ts = O.ts; GA = (20, 50, 100); bits, names, _, T1, dates, u0, tl0 = O.load(); P = {g: g + np.mean([ts.C_SHOT[(p, g)] for p in ('E0', 'E1')]) for g in GA}; ev = sum((v[1:] & v[:-1]).sum(0) for v in bits.values()); aside = [names.index(q) for q in (26, 126, 88) if q in names]
    con = sqlite3.connect('file:' + os.path.abspath(H + '/../../qubit_map/qmap.sqlite') + '?mode=ro', uri=True); rec = lambda q, a, b: next(iter(con.execute("select value, at from obs where chip='ibm_marrakesh' and unit=? and quantity='T1' and at>=? and at<? order by at", (str(q), a, b))), (np.nan, None))
    bef = np.array([float(rec(q, '2026-09-27 12', '2026-09-28 12')[0]) for q in names]); aft = [rec(q, '2026-09-29 00', '2026-09-29 12') for q in names]; when = sorted({str(a[1])[:16] for a in aft if a[1]}); aft = np.array([float(a[0]) for a in aft]); K = np.array([i for i in np.where(ev >= 10)[0] if i not in aside]); X = np.geomspace(.003, 3, 160); C = np.geomspace(5, 1500, 160); one = np.array([1.])
    RU = {'its own T1': (one, lambda v, T, g: 1 / T), 'half of T1': (one, lambda v, T, g: 2 / T), 'c x T1': (np.geomspace(.1, 10, 120), lambda v, T, g: 1 / (v * T)), 'one clock for all': (C, lambda v, T, g: 1 / v), 'T1 and one drain for all, by the microsecond': (C, lambda v, T, g: 1 / T + 1 / v), 'T1 and a loss at every shot': (X, lambda v, T, g: 1 / T + v / P[g]), 'a loss at every shot only': (X, lambda v, T, g: v / P[g])}
    TB.update(O=O, ts=ts, GA=GA, W=O.GAPS_FIT, P=P, names=names, K=K, by=sorted(K, key=lambda i: -ev[i]), RU=RU, bef=bef, when=when, tl={g: O.add(O.tallies(bits[('E0', g)]), O.tallies(bits[('E1', g)])) for g in GA}, u={g: (bits[('E0', g)].mean(0) + bits[('E1', g)].mean(0)) / 2 for g in GA}, S={'before the run (the page)': T1, 'after the run': aft, 'middle of the two': np.sqrt(T1 * aft)}); return TB
def t1cur(t, idx): return {g: TB['O'].profile([a[idx] for a in t[g]], TB['P'][g]) for g in TB['W']}
def t1score(cur, T):
    ""
    Z = TB['O'].TAUS; o = {}
    for r, (G, f) in TB['RU'].items(): z = np.array([sum(np.interp(np.log(np.clip(1 / f(v, T[q], g), Z[0], Z[-1])), np.log(Z), cur[g][q]) for g in TB['W'] for q in range(len(T))) for v in G]); o[r] = (z.max(), G[z.argmax()])
    return o
def t1gaps(t, idx, T): r = np.asarray(TB['ts'].fit_tau(np.stack([TB['O'].d1([a[idx] for a in t[g]]) for g in TB['GA']], axis=1)), float) / T; r = r[np.isfinite(r)]; return np.median(r), np.mean(r < 1), len(r)
def whicht1():
    ""
    B = t1base(); T0 = B['S']['before the run (the page)']; aft = B['S']['after the run']; names, K = B['names'], B['K']; r = np.log(aft / T0); ex = lambda i: names[i] in (22, 24)
    print('T1 after the run on file for %d of %d kept qubits, stamped %s; the page and the chip map agree on the record before (largest gap %.2f us)\none record to the next: x%.2f in the middle, middle half x%.2f to x%.2f, more than a factor 1.5 on %d' % (np.isfinite(aft).sum(), len(names), B['when'], np.nanmax(np.abs(B['bef'] - T0)), np.exp(np.nanmedian(r)), *np.exp(np.nanpercentile(r, [25, 75])), np.nansum(np.abs(r) > np.log(1.5))))
    clk = B['O'].TAUS[sum(t1cur(B['tl'], K)[g] for g in B['W']).argmax(1)]
    for q in (22, 24): i = list(K).index(names.index(q)); print('q%d: carry clock %.0f us | T1 %.0f before, %.0f after | clock over T1 %.2f, %.2f' % (q, clk[i], T0[K[i]], aft[K[i]], clk[i] / T0[K[i]], clk[i] / aft[K[i]]))
    for key, T in B['S'].items():
        x = clk / T[K]; x = x[np.isfinite(x)]; b = np.median(x[np.random.default_rng(39).integers(0, len(x), (4000, len(x)))], 1); k = K[np.isfinite(T[K])]; print('T1 %s: clock over T1 %.2f in the middle [%.2f, %.2f] (interval not proven), shorter on %d of %d | across gaps, blind to a loss at each shot: %.2f, share shorter %.2f, %d readable' % ((key, np.median(x), *np.percentile(b, [2.5, 97.5]), (x < 1).sum(), len(x)) + t1gaps(B['tl'], k, T[k])))
        cols = [(t, i[np.isfinite(T[i])]) for t, i in (('the %d' % len(K), K), ('without q22, q24', np.array([i for i in K if not ex(i)])), ('without the 5 busiest', np.array(sorted(B['by'][5:]))), ('all 72', np.arange(len(names))))]
        for t, i in cols: z = t1score(t1cur(B['tl'], i), T[i]); top = max(v[0] for v in z.values()); print('   below the best rule, %-22s (%d): ' % (t, len(i)) + ' | '.join('%s %.1f%s' % (r, v[0] - top, '' if len(B['RU'][r][0]) == 1 else ' at %.2f' % v[1] if r[0] == 'c' else ' at %.0f us' % v[1] if 'every shot' not in r else ' at %.2f' % (1 - np.exp(-v[1]))) for r, v in z.items()))
def t1testa(a): key, tag, idx, seed = a; T = TB['S'][key]; i = idx[np.isfinite(T[idx])]; return (key, tag, seed, len(i)) + tuple(TB['O'].test_a(sum(t1cur(TB['tl'], i)[g] for g in TB['W']), T[i], np.random.default_rng(seed), 2000))
def testa():
    ""
    import multiprocessing as mp
    from concurrent.futures import ProcessPoolExecutor
    B = t1base(); u = B['u']; ten = set(np.argsort(-(u[20] + u[50]))[:10]); al = np.arange(len(B['names'])); cuts = (('all kept', al), ('without the 10 that read 1 most', np.array([i for i in al if i not in ten])), ('the busiest %d' % len(B['K']), B['K']), ('those without q22, q24', np.array([i for i in B['K'] if B['names'][i] not in (22, 24)])))
    with ProcessPoolExecutor(8, mp_context=mp.get_context('fork')) as ex: R = list(ex.map(t1testa, [(k, t, i, s) for k in B['S'] for t, i in cuts for s in (20261222, 7)]))
    for a, b in zip(R[::2], R[1::2]): print('T1 %-26s %-32s n %2d | own clock %.2f of T1, one clock %.0f us, own less one %+6.1f | T1 shuffled across qubits does as well %.4f, second seed %.4f' % (a[0], a[1], a[3], *a[4:8], b[7]))
def t1world(a):
    r, v, s = a; O, P, K = TB['O'], TB['P'], TB['kk']; T = TB['S']['after the run'][K]; f = TB['RU'][r][1]; g_ = np.random.default_rng([s, len(r)]); w = {}; rate = {g: np.array([f(v, t, g) for t in T]) for g in TB['GA']}; A = np.mean([O.d1([x[K] for x in TB['tl'][g]]) * np.exp(P[g] * rate[g]) for g in TB['W']], axis=0)
    for g in TB['GA']: z = np.minimum(A, 1) * np.exp(-P[g] * rate[g]); one = lambda: O.tallies(O.simulate(1 / rate[g], TB['u'][g][K], z, P[g], 1500, g_)); w[g] = O.add(one(), one())
    z = t1score(t1cur(w, slice(None)), T); return [z[q][0] for q in TB['RU']] + list(t1gaps(w, slice(None), T)[:2])
def t1plants():
    ""
    import multiprocessing as mp
    from concurrent.futures import ProcessPoolExecutor
    B = t1base(); T = B['S']['after the run']; TB['kk'] = kk = np.array([i for i in B['K'] if np.isfinite(T[i])]); z = t1score(t1cur(B['tl'], kk), T[kk]); R = list(B['RU']); d = np.array([z[r][0] for r in R]); tr = [R[1], R[3], R[4], R[5]]
    with ProcessPoolExecutor(10, mp_context=mp.get_context('fork')) as ex: V = np.array(list(ex.map(t1world, [(t, z[t][1], s) for t in tr for s in range(150)], chunksize=5)))
    print('half of T1 less each rival, 150 worlds a truth, middle [middle 95%% of worlds]; data: %s' % ' | '.join('%s %.0f' % (R[j], d[1] - d[j]) for j in (3, 4, 5)))
    for i, t in enumerate(tr): v = V[i * 150:(i + 1) * 150]; print('   truth %-44s ' % t + ' | '.join('%s %.0f [%.0f, %.0f]' % (R[j], *np.percentile(v[:, 1] - v[:, j], [50, 2.5, 97.5])) for j in (3, 4, 5)) + ' | clock across gaps %.2f [%.2f, %.2f]' % tuple(np.percentile(v[:, 7], [50, 2.5, 97.5])))
def starts():
    ""
    from scipy.stats import theilslopes
    d = json.load(open(H + '/h2/sweep_pairs.json')); use = load(H + '/h2/calibrate.py')['usable']; E = {k: v for k, v in d.items() if v['row'] != 'written-off'}; g = np.random.default_rng(39)
    def mid(v): v = np.log(np.asarray(v, float)); b = np.median(v[g.integers(0, len(v), (4000, len(v)))], 1); return 'x%.2f [x%.2f, x%.2f]' % tuple(np.exp([np.median(v), *np.percentile(b, [2.5, 97.5])]))
    for a, b in (('1', '4'), ('1', '7'), ('4', '7')):
        k = [n for n, r in E.items() if use(*r['fit'][a]) and use(*r['fit'][b])]; f, t = (np.array([E[n]['fit'][b][i] / E[n]['fit'][a][i] for n in k]) for i in (0, 1)); x = np.abs(np.log(f * t)); print("Clock's reader, start moved from %s to %s ms after the loudest instant, %d mergers: pitch %s, up in %d | fade %s | count %s, by more than 1.5 either way in %d, by 2 in %d (intervals not proven)" % (a, b, len(k), mid(f), (f > 1).sum(), mid(t), mid(f * t), (x > np.log(1.5)).sum(), (x > np.log(2)).sum()))
    k = [n for n, r in E.items() if use(*r['fit']['1']) and use(*r['fit']['4'])]
    for s in ('1', '4'): lf, lt = (np.log([E[n]['fit'][s][i] for n in k]) for i in (0, 1)); print('   the same %d at %s ms: log fade on log pitch %.2f (Theil %.2f), count %.2f in the middle' % (len(k), s, np.polyfit(lf, lt, 1)[0], theilslopes(lt, lf)[0], np.exp(np.median(lf + lt))))
    c = .004 * np.array([E[n]['fit']['4'][0] for n in k]); print("   4 ms is %.2f to %.2f of a ring's own cycles, %.2f in the middle" % (c.min(), c.max(), np.median(c))); R = list(csv.DictReader(open(H + '/climb_ref.tsv'), delimiter='\t'))
    def ok(r, i):
        try: return float(r['p%d' % i]) < .01 and r['edge%d' % i] == '0' and r['edgec%d' % i] == '0'
        except (TypeError, ValueError, KeyError): return False
    for i, j, a, b in ((0, 1, 0, 5), (1, 2, 5, 10)): v = np.array([float(r['f1c%d' % j]) / float(r['f1c%d' % i]) for r in R if ok(r, i) and ok(r, j)]); print("check_l's reader, start moved from %d to %d ms, %d mergers: pitch %s (interval not proven), up by a tenth or more in %d, down in %d" % (a, b, len(v), mid(v), (v >= 1.1).sum(), (v <= 1 / 1.1).sum()))

def lengths():
    ""
    old = sys.argv; sys.argv = ['x', 'none', '']; S = load(H + '/grs1915_shape.py'); f, R = S['length_rules'](); sys.argv = old; short = ('zero free', 'zero 140 s or less', "the paper's cleanest"); out = {}
    for n, c in zip(short, R.values()):
        A, z, r = map(float, c); g = lambda s, c=c: f(np.asarray(s, float), *c); assert g(z - 1e-6) == 0 and abs(g(z + np.log(2) * r) / A - .5) < 1e-6, (n, c); out[n] = (g, A, z, r)
    return out
def f522days():
    ""
    from scipy.optimize import curve_fit
    old = sys.argv; sys.argv = ['x', 'none']; G = load(H + '/grs1915_days.py'); sys.argv = old; T = {r['day']: r for r in G['table']()}; W, rho, chance = G['W'], G['rho'], G['chance']; g1, R1, _ = dipdata(); trk = {r['row']: np.array(r['_nu']) for r in json.load(open(g1['X'] + 'dips.json')) if r['row']}; full = g1['SETS'][0][1]
    F5 = [r for r in R1.values() if (full(r) and np.isfinite(r['height'])) or r['row'] in (38, 39, 34, 45)]; out = lambda v, p0=5.5: float(np.maximum(p0 - np.asarray(v), 0).sum()); X = np.array([out(trk[r['row']]) for r in F5]); Y = np.array([r['height'] if np.isfinite(r['height']) else 0. for r in F5]); d = np.array([r['day'] for r in F5]); sat = lambda b, A, B: A * (1 - np.exp(-b / B)); (A, B), _ = curve_fit(sat, X, Y, p0=(90, 300), sigma=np.sqrt([(d == u).sum() for u in d]))
    P = {}; RD = {f: G['reader']('xte/' + f) for f in ('', 'more/', 'unseen/')}
    for f in RD:
        for q in json.load(open(W + f + ('dips.json' if f else 'dips_marks.json'))): P.setdefault(q['obs'], (f, []))[1].append(q)
    light = lambda o: RD[P[o][0]]['G']['light'](o)[0]; shape = lambda u: np.where(u > 1e-3, np.maximum(u, 1e-3) ** 3 * (1 - np.exp(-np.maximum(u, 1e-3) ** -7.)), 0.); line = lambda q: max(0., 174.7 - 31.88 * q['low_pitch'])
    LR = lengths(); RULE = {'lowest pitch': line, **{'seconds, ' + n: (lambda q, g=g: float(g(q['sec']))) for n, (g, *_) in LR.items()}, 'beats left out': lambda q: sat(out(q['_nu']), A, B), 'pitch, dips over 100 s': lambda q: line(q) * (q['sec'] > 100)}
    print('rules fixed on F522 (%d dips, %d days, one vote a day): pitch 174.7 - 31.88 x pitch | seconds, height x (1 - exp(-(s - zero) / rise)): %s | beats left out below 5.5 a second %.0f x (1 - exp(-b / %.0f)) | pitch with the 100 s floor of astro-ph/0112044' % (len(F5), len(set(d)), ', '.join('%s: height %.1f, zero %.1f s, rise %.1f s' % (n, a_, z, r) for n, (g, a_, z, r) in LR.items()), A, B))
    def dips(k): a, b = G['SEEN'].get(k, (0, 9e9)); return [(o, q) for o in T[k]['obs'] if o in P for q in P[o][1] if q['sec'] >= 50 and q['sure'] >= .6 and q['cut'] != 'both' and a <= q['day'] <= b - .008]
    def model(k, rule, t0=1160):
        c0 = 0; ev = []
        for o in [o for o in T[k]['obs'] if o in P]: c = np.cumsum(np.isfinite(light(o))); ev += [(c0 + c[min(q['b'], len(c) - 1)], rule(q)) for p, q in dips(k) if p == o]; c0 += int(c[-1])
        t = np.arange(0, c0, 20.); y = sum((s * shape((t - a + n * c0) / t0) * (t - a + n * c0 > 0) for a, s in ev for n in range(1 + int(np.ceil(12 * t0 / c0)))), np.zeros(len(t))); return np.ptp(y), y.mean()
    print('NOTE 31 Dec 2026: this day list was typed by hand and leaves out 50401 and 51306 with no reason found; all 19 days are in papers/findings/recount_8.10/nineteen_days.py')
    D = [k for k in (50371, 50381, 50576, 50596, 50698, 50706, 50707, 50751, 51027, 51342, 51352, 51379, 51388, 51394, 51399, 51476, 51484) if dips(k)]; M = {n: {k: model(k, f) for k in D} for n, f in RULE.items()}; y = {k: T[k]['swing'] for k in D}; Z = {}
    for k in D:
        lv, al = {}, []
        for o in [o for o in T[k]['obs'] if o in P]:
            F = light(o); m = np.isfinite(F)
            for q in P[o][1]: m[q['a']:q['b']] = False
            lv[o] = (F, np.median(F[m]) if m.sum() > 200 else np.nan); al.append(F[m])
        mid = np.median(np.concatenate(al)); Z[k] = []
        for o, q in dips(k): F, l = lv[o]; l = l if np.isfinite(l) else mid; v = F[q['a']:q['b']]; v = v[np.isfinite(v)]; Z[k].append((out(q['_nu']), float(np.maximum(1 - v / l, 0).sum()), q['low_pitch'], q['sec'], l))
    print('swing and level in mJy, the seen seconds laid end to end, one flare a dip at its real time (50371: only dips inside the radio hours)')
    for k in D: q = [q for _, q in dips(k)]; print('%d %-16s in print %-46s | ' % (k, T[k]['cls'].replace('$', '')[:16], T[k]['radio'].replace('$', '').replace('\\', '')[:46]) + ' | '.join('%s: swing %.0f level %.0f' % (n, *M[n][k]) for n in RULE) + ' | %d dips, %d to %d s, bottoms %.2f to %.2f, light outside %.0f' % (len(q), min(r['sec'] for r in q), max(r['sec'] for r in q), min(r['low_pitch'] for r in q), max(r['low_pitch'] for r in q), np.median([r[4] for r in Z[k]])))
    used = lambda k: any(os.path.exists(W + 'cache/' + o + '.npz') for o in T[k]['obs']); L = {k: max(r[3] for r in Z[k]) for k in D}; al = lambda k: 'alpha' in T[k]['cls']
    SS = (('all', D), ('days F522 never used', [k for k in D if not used(k)]), ('days that threw', [k for k in D if y[k] > 0]), ('longest dip 500 to 1,100 s', [k for k in D if 500 <= L[k] <= 1100]), ('days of short dips only', [k for k in D if L[k] < 160]), ('all but alpha', [k for k in D if not al(k)]))
    for t, S in SS: v = [y[k] for k in S]; print('FORWARD, %-27s %2d days | ' % (t, len(S)) + ' | '.join('%s %s, misses by %.0f mJy' % (n, 'rank %+.2f (%.4f)' % (rho([M[n][k][0] for k in S], v), chance([M[n][k][0] for k in S], v, 20000)) if max(v) else 'print flat', np.sqrt(np.mean([(M[n][k][0] - y[k]) ** 2 for k in S]))) for n in RULE))
    C = {'lowest pitch, turned': lambda k: -min(r[2] for r in Z[k]), 'longest dip, seconds': lambda k: L[k], 'most beats left out': lambda k: max(r[0] for r in Z[k]), 'most light left out, in seconds of its own outside light': lambda k: max(r[1] for r in Z[k])}
    for n, f in C.items(): print('ONE NUMBER A DAY, %-56s ' % n + ' | '.join('%s %+.2f (%.4f)' % (t, rho([f(k) for k in S], [y[k] for k in S]), chance([f(k) for k in S], [y[k] for k in S], 20000)) for t, S in SS if max(y[k] for k in S)))
    f1, f2 = list(C.values())[2:]; print('beats left out against light left out: ' + ' | '.join('%s %+.2f' % (t, rho([f1(k) for k in S], [f2(k) for k in S])) for t, S in SS))
    for k in (50706, 50707, 51484): v = [q for o in T[k]['obs'] if o in P for q in P[o][1] if q['sec'] >= 50]; a, b = [q for q in v if q['sure'] >= .6], [q for q in v if q['sure'] < .6]; s = lambda x, n: np.median([q[n] for q in x]); long_ = max(b, key=lambda q: q['sec']); print('THE BEAT GATE, theta %d: kept %d (top band over bottom %.3f, %d s in the middle), dropped %d (%.3f, %d s); longest dropped %d s, %.3f, beat on %.0f%%, reader %.2f a second, tallest peak round the bottom %.2f' % (k, len(a), s(a, 'hard'), s(a, 'sec'), len(b), s(b, 'hard'), s(b, 'sec'), long_['sec'], long_['hard'], 100 * long_['sure'], long_['low_pitch'], long_['summed_top']))
    q = [r for k in (50706, 50707, 51484) for _, r in dips(k)]; g = [r for r in q if abs(np.log(r['summed_top'] / r['low_pitch'])) < .1]; print('   of %d theta dips kept, reader and tallest single peak agree within a tenth on %d (bottoms %.2f to %.2f); on the other %d the tallest peak sits at %.2f to %.2f' % (len(q), len(g), min(r['low_pitch'] for r in g), max(r['low_pitch'] for r in g), len(q) - len(g), min(r['summed_top'] for r in q if r not in g), max(r['summed_top'] for r in q if r not in g)))
def twofades():
    ""
    from scipy.signal import lfilter
    FS, f, Q = 128, 6., 10.; tau = Q / np.pi / f; n = FS * 6000; t = np.arange(n) / FS; L = np.arange(int(.9 * FS)); fr = np.fft.fftfreq(n, 1 / FS); w = 2 * np.exp(-.5 * ((fr - f) / 1.5) ** 2) * (fr > 0)
    print('planted beat: %.0f a second, pitch over width %.0f, 4,000 counts a second, 12%% flicker, 6,000 s; keeps step for %.1f beats. With no fade at all that is a slip of %.2f of a beat each beat' % (f, Q, tau * f, np.sqrt(2 / np.pi / Q) / 2))
    for name, s in (('fades, kicked again at random (a ring)', 1.), ('half fade, half wander', .5), ('a quarter fade', .25), ('height never moves, step wanders', 0.)):
        got = []
        for seed in (1, 2, 3):
            r = np.random.default_rng(seed); z = np.exp(1j * (2 * np.pi * f * t + np.cumsum(np.sqrt(2 * (1 - s) / FS / tau) * r.standard_normal(n))))
            if s: a = np.exp(-s / FS / tau); k = lfilter([1], [1, -a], r.standard_normal(n) + 1j * r.standard_normal(n)); z = z * k / np.sqrt(np.mean(np.abs(k) ** 2))
            x = r.poisson(np.maximum(4000 / FS * (1 + .12 * np.sqrt(2) * z.real), 0)).astype(float); F = np.fft.fft(x - x.mean()); P = np.abs(F) ** 2; m = (np.abs(fr - f) < 6) & (fr > 1); N = P[(fr > 40) & (fr < 60)].mean(); top = P[m] - N; h = np.convolve(top, np.ones(601) / 601, 'same'); hump = (h > h.max() / 2).sum() / 6000
            y = np.fft.ifft(F * w); W = np.fft.ifft(w ** 2 * N / n)[:len(L)]; I = np.abs(y) ** 2; g = np.array([np.mean(np.conj(y[:n - l]) * y[l:]) for l in L]) - W; c = np.array([np.mean(I[:n - l] * I[l:]) for l in L]) - I.mean() ** 2 - np.abs(W) ** 2 - 2 * np.real(np.conj(W) * g); g, c = np.abs(g) / g[0].real, c / g[0].real ** 2
            i, j = int(.25 * FS), int(.6 * FS); got.append((hump, np.log(g[i] / g[j]) / (.6 - .25), c[i], c[j]))
        q = np.array(got); num = [np.log(u[2] / u[3]) / (.6 - .25) / 2 / u[1] if u[3] > .03 else 0. for u in got]
        print('%-40s hump %.2f to %.2f wide | keeps step %.2f to %.2f s | height variation left after 0.25 s %+.2f, after 0.6 s %+.2f | number %s (planted %.2f)' % (name, q[:, 0].min(), q[:, 0].max(), 1 / q[:, 1].max(), 1 / q[:, 1].min(), q[:, 2].mean(), q[:, 3].mean(), ', '.join('%.2f' % u for u in num), s))
    print('the chip in the same form, T2 / (2 T1), idle neighbors: 0.382 kingston, 0.274 marrakesh (F490); a merger ring, one damped mode: 1 by definition; a hole beat: not read yet, the 1/128 s light on GRS 1915+105 is on disk')
def stamp():
    ""
    print('second check.py sha256', hashlib.sha256(open(H + '/second check.py', 'rb').read()).hexdigest()[:16])
def fresh():
    ""
    t = open(H + '/second check_out.txt').read(); src = open(H + '/second check.py').read(); want = re.search(r'for p in (.+?); do', src)[1].split(); h = hashlib.sha256(src.encode()).hexdigest()[:16]; have = re.findall(r'^== (\w+)$', t, re.M); bad = [p for p in want if p not in have]
    print('RECEIPT %s: script %s, saved output %s, parts missing: %s, tracebacks: %d' % ('FRESH' if h in t and not bad and 'Traceback' not in t else 'STALE, rerun the REPRODUCE loop', h, (re.search(r'sha256 (\w+)', t) or [0, 'unstamped'])[1], ', '.join(bad) or 'none', t.count('Traceback')))

def tick():
    ""
    import contextlib, io, os
    from scipy.optimize import least_squares
    old = sys.argv; sys.argv = ['x', 'tick']; N = {'__file__': H + '/grs1915_fresh.py', '__name__': 'x'}
    with contextlib.redirect_stdout(io.StringIO()): exec(compile(open(H + '/grs1915_fresh.py').read(), 'fresh', 'exec'), N)
    sys.argv = old; T, Q, L, Y, big, W = (N[k] for k in ('T', 'Q', 'L', 'Y', 'big', 'W')); memo = {}
    def outside(obs):
        for o in obs:
            if o not in memo:
                f = next(x for x in ('', 'more/', 'unseen/') if os.path.exists(W + x + 'cache/' + o + '.npz')); R = Y['reader']('xte/' + f); F = np.asarray(R['G']['light'](o)[0], float); m = np.isfinite(F); runs = [r[:2] for r in R['runs'](o)[2]]
                for a, b in runs: m[a:b] = False
                memo[o] = F[m], F[np.isfinite(F)], [np.nanmedian(F[a - 60:a]) for a, b in runs if b - a >= 100 and a > 60 and np.isfinite(F[a - 60:a]).sum() > 10]
        a, w = (np.concatenate([memo[o][i] for o in obs]) for i in (0, 1)); pre = [v for o in obs for v in memo[o][2]]; return dict(q25=np.percentile(a, 25), q50=np.median(a), q75=np.percentile(a, 75), whole=np.median(w), pre=np.median(pre) if pre else np.nan, s=len(a), share=len(a) / len(w))
    def row(day, y, o, v, obs, pitch=None, cls=''):
        q = lambda f: float(np.median([f(d) for d in v])); l = lambda d: np.array(d['_L'], float); u = lambda d: np.array(d['_nu'], float)
        return dict(day=day, y=y, out=o, pitch=q(lambda d: d['low_pitch']) if pitch is None else pitch, low=q(lambda d: d['low_light']), mid=q(lambda d: np.nanmedian(np.maximum(o - l(d), 0))), sec=q(lambda d: d['sec']), gone=q(lambda d: np.nansum(np.maximum(o - l(d), 0))), beat=q(lambda d: np.nansum(l(d)) / np.nansum(u(d))), cls=cls.replace('$', '').replace('\\', ''), **outside(obs))
    P = N['P']; A = [row(int(r['day']), r['swing'], Y['outside'](r), big(r), r['obs'], cls=r['cls']) for r in T]; B = []
    for d, o, p, h, _ in N['C']: v = [r for r in Q if r['day'] == d]; B.append(row(int(d), h, o, v, sorted({r['obs'] for r in v}), p))
    I = []
    for n, o, p, h, _ in N['I']: v = [x['dip'] for x in P if x['night'] == 'infrared_%d' % n and x['dip']['cut'] == '' and not x['dip']['open']]; I.append(row(n, h, o, v, sorted({d['obs'] for d in v}), p))
    F = [row(x['night'][-5:], x['flare']['size'], L['light_out']([x['dip']['obs']]), [x['dip']], [x['dip']['obs']]) for x in P if x['night'].startswith('radio15')]
    night = [dict({c: float(np.median([k[c] for k in F if k['day'] == n])) for c in F[0] if c not in ('day', 'cls')}, day=n) for n in sorted({k['day'] for k in F})]; S = {'found, 17 days': A, 'those that threw, 11': [k for k in A if k['y'] > 0], 'asked, 10 days': B, 'infrared, 5 nights': I, '15 GHz, 17 flares': F, 'their 5 nights': night}
    rank = lambda x: np.array([((x < v).sum() + (x <= v).sum() - 1) / 2 for v in x]); rho = lambda x, y: float(np.corrcoef(rank(np.asarray(x, float)), rank(np.asarray(y, float)))[0, 1]); y = lambda V: [k['y'] for k in V]
    COL = {'light outside / lowest pitch': lambda k: k['out'] / k['pitch'], 'lowest pitch, turned': lambda k: -k['pitch'], 'light outside': lambda k: k['out'], 'fall of the light, to the bottom': lambda k: k['out'] - k['low'], 'fall of the light, to the dip\'s middle': lambda k: k['mid'], 'light outside x (7.3 - lowest pitch)': lambda k: k['out'] * max(7.3 - k['pitch'], 0), 'ONE MOMENT: light / pitch, at the bottom': lambda k: k['low'] / k['pitch'], 'ONE MOMENT: light / beats, whole dip': lambda k: k['beat']}
    print('RANK WITH THE THROW'.ljust(44) + ' | '.join(S))
    for n, f in COL.items(): print('   ' + n.ljust(41) + ' | '.join(('%+.2f' % rho([f(k) for k in V], y(V))).ljust(len(s)) for s, V in S.items()))
    print('light^a over pitch^(1-a): ' + ' | '.join('%s: ' % s + ' '.join('%.1f %+.2f' % (a, rho([a * np.log(k['out']) - (1 - a) * np.log(k['pitch']) for k in S[s]], y(S[s]))) for a in (.1, .2, .3, .4, .5, .6, .7, .8, .9)) for s in ('found, 17 days', 'asked, 10 days', '15 GHz, 17 flares')))
    def part(x, w, z, n=20000):
        X, V, Z = (rank(np.asarray(v, float)) for v in (x, w, z)); res = lambda a: (lambda r: r / np.linalg.norm(r))(a - np.polyval(np.polyfit(Z, a, 1), Z)); a, b = res(X), res(V); r = float(a @ b); g = np.random.default_rng(2); return r, (1 + sum(abs(g.permutation(a) @ b) >= abs(r) - 1e-9 for _ in range(n))) / (n + 1)
    for s in ('found, 17 days', 'asked, 10 days', '15 GHz, 17 flares'): V = S[s]; o, p = [k['out'] for k in V], [-k['pitch'] for k in V]; print('BOTH HALVES, %-18s light at one pitch %+.2f (shuffled as strong %.4f) | pitch at one light %+.2f (%.4f) | the two halves with each other %+.2f' % (s, *part(o, y(V), p), *part(p, y(V), o), rho(o, p)))
    ep = lambda k: 3 if k['day'] < 51259 else 4 if k['day'] < 51677 else 5; pt = COL['light outside / lowest pitch']; print('THE DETECTOR SETTING: found days %d in setting 3 (%+.2f), %d in setting 4 (%+.2f); asked days all in setting 5: %s | setting 4 light scaled by 0.6 to 1.5: %s' % (sum(ep(k) == 3 for k in A), rho([pt(k) for k in A if ep(k) == 3], [k['y'] for k in A if ep(k) == 3]), sum(ep(k) == 4 for k in A), rho([pt(k) for k in A if ep(k) == 4], [k['y'] for k in A if ep(k) == 4]), all(ep(k) == 5 for k in B), ' '.join('%.1f %+.2f' % (c, rho([pt(k) * (c if ep(k) == 4 else 1) for k in A], y(A))) for c in (.6, .8, 1, 1.2, 1.5))))
    print('LIGHT OUTSIDE TAKEN OTHERWISE, light per tick (days it can be taken): ' + ' | '.join(n + ' ' + ', '.join('%+.2f (%d)' % (rho([k[c] / k['pitch'] for k in V if np.isfinite(k[c])], [k['y'] for k in V if np.isfinite(k[c])]), sum(np.isfinite(k[c]) for k in V)) for V in (A, B, F)) for c, n in (('q50', 'middle, as filed'), ('q25', 'lower quarter'), ('q75', 'upper quarter'), ('whole', 'whole day, dips in'), ('pre', '60 s before each long dip'))) + '   (found, asked, single flares)')
    says = lambda x: max(.0627 * (x - 350), 0); print('HOW MANY SECONDS IT RESTS ON: ' + ' | '.join('%s %s: %d s (%.0f%% of the day), light %.0f, middle half %.0f to %.0f: the line says %.0f, %.0f to %.0f; threw %s' % (k['day'], k['cls'], k['s'], 100 * k['share'], k['out'], k['q25'], k['q75'], says(k['out'] / k['pitch']), says(k['q25'] / k['pitch']), says(k['q75'] / k['pitch']), '%.0f' % k['y']) for k in A + B + F if k['s'] < 300 or 'kappa' in k['cls']))
    print('ONLY WHERE LIGHT OUTSIDE IS SEEN FOR 300 s OR MORE: ' + ' | '.join('%s, %d left: light per tick %+.2f, pitch turned %+.2f, fall to the bottom %+.2f, fall to the middle %+.2f' % (s, len(V), *(rho([COL[n](k) for k in V], y(V)) for n in ('light outside / lowest pitch', 'lowest pitch, turned', 'fall of the light, to the bottom', 'fall of the light, to the dip\'s middle'))) for s, V in ((s, [k for k in S[s] if k['s'] >= 300]) for s in ('found, 17 days', 'asked, 10 days', '15 GHz, 17 flares'))))
    def fit(x, h):
        x, h = np.array(x, float), np.array(h, float); s = x.std(); c = min((least_squares(lambda c: np.maximum(c[1] * (x - c[0]) / s, 0) - h, (z, 30)) for z in np.percentile(x, [5, 20, 40, 60, 80])), key=lambda r: r.cost).x; return lambda q: np.maximum(c[1] * (np.array(q, float) - c[0]) / s, 0)
    print('LINES FIXED ON THE 17 DAYS, miss in mJy: on them | on the 10 asked days as it stands, with one free scale | on the 17 flares as it stands, with one free scale')
    for n in list(COL)[:6]:
        f = COL[n]; g = fit([f(k) for k in A], y(A)); o = []
        for V in (B, F): p, h = g([f(k) for k in V]), np.array(y(V)); c = (p * h).sum() / (p * p).sum(); o.append('%.1f, %.1f (x%.2f)' % (np.sqrt(np.mean((p - h) ** 2)), np.sqrt(np.mean((c * p - h) ** 2)), c))
        print('   ' + n.ljust(41) + '%.1f | ' % np.sqrt(np.mean((g([f(k) for k in A]) - np.array(y(A))) ** 2)) + ' | '.join(o))
if __name__ == '__main__':
    part = sys.argv[1]; print('== ' + part); {f.__name__: f for f in (angles, gx339, papers, plants, box, center, dial, reach, library, library13, scale, shared, echo, turnalone, ownclock, polar, place, count, readers, carried, dips, lit12, ringnull, arms, f522, f522count, f522end, f522read, whicht1, testa, t1plants, starts, f522days, twofades, tick, stamp, fresh)}[part](); print()
