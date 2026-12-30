# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

None
import collections, csv, hashlib, json, os, sys
import numpy as np
from scipy.stats import chi2, norm
sys.path.insert(0, os.path.expanduser('~/repo/checks/tools')); import qubit_columns as QC
H = os.path.dirname(os.path.abspath(__file__)) + '/'; R = os.path.expanduser('~/repo/arxiv_one_readout/'); CH = ('fez', 'kingston', 'marrakesh'); W = 25; BAR = 6.; NEAR = 4.5; LEAST = 2
JOBS = [('flipcheck_run', 'flipcheck_run/flipjob_ibm_%s.json', 'flipcheck_run/flipraw_ibm_%s.npz'), ('flipcheck_run2', 'flipcheck_run2/flipjob_ibm_%s.json', 'flipcheck_run2/flipraw_ibm_%s.npz'), ('control_run raw', 'control_run/iqjob_ibm_%s.json', 'control_run/iqraw_ibm_%s.npz'),
        ('control_run packed', 'control_run/job_ibm_%s.json', 'control_run/raw_ibm_%s.npz')] + [('%s pairs, copy %d' % (d, k), '%s/pairsjob_ibm_%%s_copy%d.json' % (d, k), '%s/pairsraw_ibm_%%s_copy%d.npz' % (d, k)) for d in ('control_run', 'pairs_repeat') for k in (0, 1)] + [('echo run', 'dd_run/job_dd_ibm_%s.json', 'dd_run/raw_dd_ibm_%s.npz'), ('length_run', 'length_run/job_ibm_%s.json', 'length_run/raw_ibm_%s.npz')] + [('deciding_runs %s' % r, 'deciding_runs/job_%s_ibm_%%s.json' % r, 'deciding_runs/raw_%s_ibm_%%s.npz' % r) for r in ('count', 'excitation', 'freshclock')]
JOBS = [x + (None,) for x in JOBS] + [('deciding_runs distance, %s' % l, 'deciding_runs/job_distance_ibm_%s.json', 'deciding_runs/raw_distance_ibm_%s.npz', l) for l in ('ball', 'spread')] + [('reach_run layout %s' % l, 'reach_run/job_reach_ibm_%s.json', 'reach_run/raw_reach_ibm_%s.npz', l) for l in (-1, 0, 1, 2)]
UNREAD = 'deciding_run (four-setting job), deciding_runs gates, order, neighbour and revival (other designs, no 117 neighbors half-way), and the ceiling, sweep, ladder, headline, length_repeat, dose_repeat and Hahn runs'
def plain(m):
    None
    m = dict(m); m.setdefault('setting', {'X': 'XX', 'Y': 'YY'}.get(m.get('basis')))
    if 'pre' in m: m['mode'] = 'D' if m['pre'] in ('D72', 'M0') and m['win'] == 'D' else 'M'; m['N'] = int(m['pre'][1:]) + 9
    return m
def series(job, jf, zf, c, only=None):
    None
    j = json.load(open(R + jf % c)); z = np.load(R + zf % c); M = [plain(m) for m in j['meta']]; S = [int(q) for q in (QC.names(j, dict(layout=only)) if only is not None else j.get('S') or j['info']['S'])]; QC.check(j, z); raw = any(np.iscomplexobj(z[k]) for k in z.files if k.startswith('fin_'))
    if raw: a0, a1, _, _ = QC.spots(j, z)
    for i, m in enumerate(M):
        if only is not None and m['layout'] != only: continue
        lab = ' '.join(str(m[k]) for k in ('arm', 'dd', 'state', 'length', 'pre', 'win', 'mode', 'N', 'K', 'e_init', 'setting', 'copy') if k in m); cal = m.get('arm') == 'CAL'
        for r in ('fin', 'c', 'c0', 'c1'):
            if '%s_%d' % (r, i) not in z.files: continue
            x = z['%s_%d' % (r, i)]; col = list(range(156)) if cal else QC.names(j, m); ix = [col.index(q) for q in S]
            if raw: x = x[:, ix]; b = (((x - a0[S]) * np.conj(a1[S] - a0[S])).real / np.abs(a1[S] - a0[S]) ** 2 > .5).astype(np.int8)
            else: b = np.unpackbits(x, axis=1)[:, ::-1][:, ix].astype(np.int8)
            kind = 'calibration' if cal else 'dark' if m['mode'][0] == 'D' else 'lit'; l = '%s%s [circuit %d]' % (lab, ' ' + r if r in ('c0', 'c1') else '', i); yield kind, l, ['q%d' % q for q in S], b, m
            if m.get('arm') == 'P': yield kind, l, ['q%d x q%d' % tuple(p) for p in j['pairs']], np.stack([b[:, S.index(u)] ^ b[:, S.index(v)] for u, v in j['pairs']], 1), m
def ll(k, n):
    p = np.clip(k / n, 1e-12, 1 - 1e-12); return k * np.log(p) + (n - k) * np.log1p(-p)
def scan(B):
    None
    m = B.shape[1]; C = np.concatenate([np.zeros((len(B), 1)), np.cumsum(B, 1)], 1); I, J = np.triu_indices(m + 1, LEAST); ok = (J - I) <= m - LEAST; I, J = I[ok], J[ok]
    if not len(I): return np.zeros(len(B)), np.zeros(len(B), int), np.zeros(len(B), int)
    n = (J - I) * W; k = C[:, J] - C[:, I]; T = C[:, -1:]; s = 2 * (ll(k, n) + ll(T - k, m * W - n) - ll(T, m * W)); b = s.argmax(1); return np.sqrt(np.maximum(s.max(1), 0)), I[b], J[b]
def dev(B):
    m = B.shape[1]; C = np.concatenate([np.zeros((len(B), 1)), np.cumsum(B, 1)], 1); I, J = np.triu_indices(m + 1, LEAST); ok = (J - I) <= m - LEAST; I, J = I[ok], J[ok]
    n = (J - I) * W; k = C[:, J] - C[:, I]; T = C[:, -1:]; return np.maximum(2 * (ll(k, n) + ll(T - k, m * W - n) - ll(T, m * W)), 0), I, J
def asz(x, k): return -norm.ppf(np.clip(chi2.sf(x, k), 1e-300, 1 - 1e-16))
def added(Bs, lo=0, depth=0):
    None
    s, I, J = dev(Bs); g = s.sum(0); b = g.argmax(); z = asz(g[b], len(Bs))
    if z < BAR or depth > 3: return []
    i, j = I[b], J[b]; out = [(float(z), lo + i, lo + j)]
    for a, e in ((0, i), (i, j), (j, Bs.shape[1])):
        if e - a >= 2 * LEAST: out += added(Bs[:, a:e], lo + a, depth + 1)
    return out
def on(v, i, j):
    None
    n = (j - i) * W; k = v[i:j].sum(); T = v.sum(); N = len(v) * W; return max(2 * (ll(k, n) + ll(T - k, N - n) - ll(T, N)), 0)
def crowd(B):
    None
    m = B.shape[1]; C = np.concatenate([np.zeros((len(B), 1)), np.cumsum(B, 1)], 1); I, J = np.triu_indices(m + 1, LEAST); ok = (J - I) <= m - LEAST; I, J = I[ok], J[ok]
    n = (J - I) * W; k = C[:, J] - C[:, I]; T = C[:, -1:]; s = 2 * (ll(k, n) + ll(T - k, m * W - n) - ll(T, m * W)); g = np.minimum(s, 9).sum(0); b = g.argmax(); return g[b], I[b], J[b], int((s[:, b] >= 6.25).sum())
def zeros(b, g, n=40):
    None
    a = [crowd(blocks(shuffled(b, g))) for _ in range(n)]; o = [crowd(blocks(b[g.permutation(len(b))])) for _ in range(n)]; return [np.array([x[0] for x in y]) for y in (a, o)], np.mean([x[3] for x in a + o])
def beats(v, Z): return all(v > z.max() and v > z.mean() + 5 * z.std() for z in Z)
def pieces(v, lo=0, depth=0):
    None
    s, i, j = [a[0] for a in scan(v[None])]
    if s < BAR or depth > 6: return []
    out = [(s, lo + i, lo + j)]
    for a, b in ((0, i), (i, j), (j, len(v))):
        if b - a >= 2 * LEAST: out += pieces(v[a:b], lo + a, depth + 1)
    return out
def shape(v, i, j):
    None
    m = len(v); p = np.clip(v.sum() / (m * W), 1 / (m * W), 1 - 1 / (m * W)); sd = np.sqrt(p * (1 - p) * W); inn = np.zeros(m, bool); inn[i:j] = True; x = np.linspace(-1, 1, m)
    d = ((v - np.polyval(np.polyfit(x, v, 2), x)) ** 2).sum() - ((v - np.where(inn, v[inn].mean(), v[~inn].mean())) ** 2).sum(); d /= sd ** 2; return d, 'STEP' if d > 9 else 'DRIFT' if d < -9 else 'STEP OR DRIFT'
def flick(B):
    m = B.shape[1]; p = np.clip(B.mean(1) / W, .5 / (m * W), 1 - .5 / (m * W)); c = ((B - p[:, None] * W) ** 2).sum(1) / (p * (1 - p) * W); kurt = (1 - 6 * p * (1 - p)) / (p * (1 - p) * W); return (c - (m - 1)) / np.sqrt(m * (2 + kurt))
blocks = lambda b: b[:len(b) // W * W].reshape(-1, W, b.shape[1]).sum(1).T.astype(float)
mean = lambda v: 1 - 2 * v.sum() / (len(v) * W)
def shuffled(b, g): return np.take_along_axis(b, g.random(b.shape).argsort(0), 0)
WORDS = {}
def every(kinds=None, fake=None):
    None
    for job, jf, zf, only in JOBS:
        for c in CH:
            for kind, lab, nm, b, m in series(job, jf, zf, c, only):
                if fake is not None:
                    b = shuffled(b, fake)
                    if (job, c) == ('flipcheck_run', 'marrakesh') and 'q112' in nm and kind == 'dark' and m['N'] and m['setting'] == 'YY': k = nm.index('q112'); a, e = int(.34 * len(b)), int(.8 * len(b)); b[a:e, k] = fake.random(e - a) < .4; b[:a, k] = fake.random(a) < .85; b[e:, k] = fake.random(len(b) - e) < .85
                if kinds is None or kind in kinds: WORDS[job, c, lab] = m; yield job, c, kind, lab, nm, b
def plants():
    g = np.random.default_rng(1224); false = collections.Counter(); tot = collections.Counter(); top = 0.; pool = []; fl = 0
    for job, c, kind, lab, nm, b in every():
        B = blocks(shuffled(b, g)); s, i, j = scan(B); false[kind] += int((s >= BAR).sum()); tot[kind] += len(s); top = max(top, s.max()); fl += int((flick(B) >= BAR).sum())
        if kind == 'dark' and b.shape[1] == 117 and len(b) >= 2000: pool += [(len(b), b[:, k].mean()) for k in g.choice(117, 4, replace=False)]
    print('NOTHING: every real reading, its shots shuffled. Passing the bar of %.0f:' % BAR, ', '.join('%s %d of %d' % (k, false[k], tot[k]) for k in tot), '| largest score %.2f | flicker %d' % (top, fl))
    good = sum(false.values()) <= sum(tot.values()) / 1000; print('\nSTEPS AND DRIFTS put into made readings with real dark means and lengths, 400 each. share caught | called STEP / STEP OR DRIFT / DRIFT | median miss of the edges, shots'); small = {}
    def tryit(size, length, drift=False):
        got, words, miss = 0, collections.Counter(), []
        for _ in range(400):
            n, p = pool[g.integers(len(pool))]; L = length or n // 2; L = min(L, n - 100); a = n - L if not length else int(g.integers(0, n - L)); up = -1 if p > .5 else 1; q = np.full(n, p); d = up * size / 2
            if drift: q = np.clip(p + d * (np.arange(n) / n - .5), 0, 1)
            else: q[a:a + L] = np.clip(p + d, 0, 1)
            v = blocks((g.random(n) < q)[:, None])[0]; s, i, j = [x[0] for x in scan(v[None])]
            if s >= BAR: got += 1; words[shape(v, i, j)[1]] += 1; miss.append(0 if drift else abs((j if i == 0 else i) * W - a) if not length else max(abs(i * W - a), abs(j * W - a - L)))
        return got / 400, '%d / %d / %d' % tuple(words[w] for w in ('STEP', 'STEP OR DRIFT', 'DRIFT')), np.median(miss) if miss else float('nan')
    for L in (100, 300, 1000, 0):
        for d in (.1, .2, .3, .5, .9):
            r = tryit(d, L); print('   step %.1f, %s: %.2f | %s | %.0f' % ((d, 'to the end' if not L else '%d shots' % L) + r))
            if r[0] >= .8: small.setdefault(L, d)
            if (L, d) == (300, .9): good &= r[0] >= .95
    for d in (.1, .3, .9): r = tryit(d, 0, True); print('   drift %.1f across the circuit: %.2f | %s' % (d, *r[:2]))
    print('SMALLEST STEP CAUGHT 8 IN 10:', ', '.join('%s %s' % ('to the end' if not L else '%d shots:' % L, small.get(L, 'none of these')) for L in (100, 300, 1000, 0))); print('GATE:', 'PASS' if good else 'FAIL'); return good
def crowdplants():
    g = np.random.default_rng(1225); C_ = [(b, zeros(b, g)[0]) for job, c, kind, lab, nm, b in every(['dark']) if b.shape[1] == 117 and len(b) >= 2000 and g.random() < .12]; fl = sum(beats(crowd(blocks(shuffled(b, g)))[0], Z) for b, Z in C_ for _ in range(20)); n = 20 * len(C_); print('\nCROWD, on %d real dark circuits with their shots shuffled. Nothing planted: %d of %d pass' % (len(C_), fl, n))
    for d in (.2, .3):
        for k in (5, 10, 20, 40):
            hit = 0
            for r in range(200):
                b, Z = C_[r % len(C_)]; x = shuffled(b, g); a = int(g.integers(0, len(x) - 200))
                for q in g.choice(117, k, replace=False):
                    up = g.random() < .5; y = x[a:a + 200, q]; p = (y == (0 if up else 1)).mean(); turn = (y == (0 if up else 1)) & (g.random(200) < min(1, d / 2 / max(p, 1e-3))); y[turn] = 1 if up else 0
                hit += beats(crowd(blocks(x))[0], Z)
            print('   %2d names stepping by %.1f over the same 200 shots: caught %.2f' % (k, d, hit / 200))
    ok = fl <= n / 100; print('CROWD GATE:', 'PASS' if ok else 'FAIL'); return ok
def addplants():
    g = np.random.default_rng(1227); D = collections.defaultdict(list); tot = false = 0; top = 0
    for job, c, kind, lab, nm, b in every():
        if ' x ' not in nm[0]: D[job, c, len(b)].append((kind, b))
    for k, v in D.items():
        for rows in ([b for q, b in v if q == 'dark'], [b for _, b in v]):
            if len(rows) < 2: continue
            for _ in range(2):
                s = 0
                for b in rows: s = s + dev(blocks(shuffled(b, g)))[0]
                z = asz(s.max(1), len(rows)); false += int((z >= BAR).sum()); tot += len(z); top = max(top, z.max())
    print('\nONE NAME, ITS CIRCUITS ADDED UP. Nothing: every name in every job, each circuit shuffled on its own: %d of %d pass, largest %.2f' % (false, tot, top)); pool = [(b[:, q].mean()) for k, v in D.items() for kd, b in v if kd == 'dark' for q in g.choice(117, 2)]
    for nc in (4, 12):
        for d, L in ((.1, 300), (.2, 300), (.1, 1000), (.2, 1000)):
            hit = 0
            for _ in range(200):
                a = int(g.integers(0, 4000 - L)); X = []
                for p in g.choice(pool, nc): q = np.full(4000, p); q[a:a + L] = np.clip(p + g.choice([-1, 1]) * d / 2, 0, 1); X.append(blocks((g.random(4000) < q)[:, None])[0])
                hit += bool(added(np.array(X)))
            print('   %2d circuits of 4,000 shots, a step of %.1f over the same %d shots in each: caught %.2f' % (nc, d, L, hit / 200))
    ok = false <= tot / 1000; print('ADDED GATE:', 'PASS' if ok else 'FAIL'); return ok
def real(h, fake=None, H=H):
    if fake is None: lock(h)
    print('script', sha(__file__), '| REHEARSAL, every circuit shuffled, one made step' if fake is not None else '')
    return look(fake, H)
def verdict(G):
    None
    z = {w: (float(asz(sum(v), len(v))), float(asz(sum(v) - max(v), len(v) - 1)) if len(v) > 1 else None, sum(x >= 6.25 for x in v)) for w, v in G.items()}; solid = lambda w: w in z and z[w][0] >= NEAR and z[w][1] is not None and z[w][1] >= NEAR
    if solid('calibration'): return 'READ-OUT', z
    if solid('no wait'): return 'THERE WITH NO WAIT' + ('' if 'calibration' in z else ', read-out not ruled out'), z
    if solid('dark with a wait'): return 'NEEDS A WAIT' if 'no wait' in z else "CAN'T TELL, no circuits without a wait", z
    if solid('lit'): return 'ONLY IN LIT CIRCUITS', z
    return 'ONE CIRCUIT ONLY' if any(x[0] >= NEAR for x in z.values()) else "CAN'T TELL", z
def lock(h):
    me = sha(__file__); assert sha(H + 'SHOT_JUMPS_PLAN.md') == h, 'the plan on disk is not the one passed'; assert me in open(H + 'SHOT_JUMPS_PLAN.md').read(), 'the plan names another version of this script'
    pl = open(H + 'shot_jumps_plants_out.txt').read(); assert me in pl and all(w in pl for w in ('\nGATE: PASS', 'CROWD GATE: PASS', 'ADDED GATE: PASS', 'WORD GATE: PASS')), 'plants first, on this version'
def look(fake, H):
    g = np.random.default_rng(1226); rows, clean, mob, tog = [], [], [], []; tally = collections.Counter(); names, D, NM = collections.defaultdict(set), collections.defaultdict(list), {}; st = collections.defaultdict(list)
    for job, c, kind, lab, nm, b in every(fake=fake):
        B = blocks(b); s, _, _ = scan(B); f = flick(B); tally[job, c, kind, 'read'] += len(nm); found = []; prod = ' x ' in nm[0]
        if not prod: D[job, c].append((kind, lab, B, WORDS[job, c, lab])); NM[job, c] = nm
        for k in np.flatnonzero(s >= BAR):
            for sc, i, j in pieces(B[k]):
                v = B[k]; part = lambda a, e: '%.3f' % mean(v[a:e]) if e > a else ''
                found.append((nm[k], i, j)); rows.append([job, c, kind, lab, nm[k], i * W, j * W, len(b), part(0, i), part(i, j), part(j, len(v)), '%.1f' % sc, shape(v, i, j)[1], 'ONE EDGE' if i == 0 or j == len(v) else 'TWO EDGES']); names[c, nm[k]].add((job, kind, lab)); tally[job, c, kind, 'jump'] += 1; st[job, c, nm[k]].append((i / len(v), j / len(v), len(v), 'one circuit')) if not prod else 0
                clean.append([job, c, lab, nm[k], i * W, j * W])
        for k in np.flatnonzero((s < BAR) & (f >= BAR)): rows.append([job, c, kind, lab, nm[k], 0, len(b), len(b), '', '%.3f' % mean(B[k]), '', '%.1f' % f[k], 'check_f', '']); clean.append([job, c, lab, nm[k], 0, len(b)]); names[c, nm[k]].add((job, kind, lab)); tally[job, c, kind, 'flicker'] += 1
        if not prod:
            for who, keep in (('own jumpers set aside', s < BAR), ('every name in, no vote', np.ones(len(nm), bool))):
                if who != 'own jumpers set aside' and (s < BAR).all(): continue
                v, i, j, k = crowd(B[keep]); Z, luck = zeros(b[:, keep], g, 10)
                if all(v > x.mean() + 3 * x.std() for x in Z): Z, luck = zeros(b[:, keep], g)
                else: Z = [np.r_[x, v] for x in Z]
                z = min((v - x.mean()) / x.std() for x in Z); tally[who] += 1
                if beats(v, Z): mob.append([job, c, kind, lab, who, i * W, j * W, k, '%.1f' % luck, '%.1f' % z])
        for n1, i, j in found:
            z = np.sqrt([on(v, i, j) for v in B])
            for q in np.flatnonzero(z >= NEAR):
                if nm[q] != n1: tog.append([job, c, kind, lab, n1, nm[q], i * W, j * W, '%.1f' % z[q], 'SAME EDGES' if any(x[0] == nm[q] and abs(x[1] - i) <= 2 and abs(x[2] - j) <= 2 for x in found) else 'partner on that stretch'])
    add, foll, arrow, moved = [], [], [], []
    for (job, c), v in D.items():
        nm = NM[job, c]
        for L in sorted({x[2].shape[1] for x in v}):
            for who, use in (('dark', [x for x in v if x[0] == 'dark' and x[2].shape[1] == L]), ('all', [x for x in v if x[2].shape[1] == L])):
                if len(use) < 2: continue
                T = np.stack([x[2] for x in use]); tally['added'] += len(nm)
                for k, q in enumerate(nm):
                    for z, i, j in added(T[:, k]): add.append([job, c, who, len(use), q, i * W, j * W, L * W, '%.1f' % z]); clean.append([job, c, 'over the %d %s circuits of %d shots' % (len(use), who, L * W), q, i * W, j * W]); names[c, q].add((job, who + ' added', '')); st[job, c, q].append((i / L, j / L, L, who + ' added'))
        for k, q in enumerate(nm):
            seen = []
            for a, e, L, how in sorted(st.get((job, c, q), []), key=lambda t: 'added' not in t[3]):
                if any(abs(a - x) * L <= 4 and abs(e - y) * L <= 4 for x, y in seen): continue
                seen.append((a, e)); G = collections.defaultdict(list); X = {}
                for kind, lab, B, m in v:
                    n = B.shape[1]; i, j = int(round(a * n)), int(round(e * n))
                    if j - i < 1 or j - i > n - 1: continue
                    cls = kind if kind != 'dark' else 'no wait' if m['N'] == 0 else 'dark with a wait'; o = np.r_[B[k, :i], B[k, j:]]; G[cls].append(on(B[k], i, j))
                    if m.get('arm') not in ('CAL', 'P') and m['setting'] in ('XX', 'YY'): X[(kind, ' '.join(str(m[w]) for w in ('arm', 'dd', 'length', 'pre', 'win', 'mode', 'K', 'e_init') if w in m), m['N'], m['copy']), m['setting']] = (mean(B[k, i:j]), (j - i) * W, mean(o), len(o) * W)
                word, z = verdict(G); foll.append([job, c, q, '%.3f' % a, '%.3f' % e, how, *['%.1f, loudest out %s, %d of %d' % (z[w][0], '-' if z[w][1] is None else '%.1f' % z[w][1], z[w][2], len(G[w])) if w in z else 'none' for w in ('calibration', 'no wait', 'dark with a wait', 'lit')], word])
                for key in sorted({x[0] for x in X}, key=str):
                    if (key, 'XX') in X and (key, 'YY') in X:
                        x, y = X[key, 'XX'], X[key, 'YY']; u, w = x[0] + 1j * y[0], x[2] + 1j * y[2]; er = lambda p, n1, n2: np.degrees(np.sqrt(max(1 - abs(p) ** 2 / 2, .1) / min(n1, n2))) / max(abs(p), .02); arrow.append([job, c, q, '%.3f' % a, '%.3f' % e, *key, '%.3f' % abs(w), '%.1f' % np.degrees(np.angle(w)), '%.3f' % abs(u), '%.1f' % np.degrees(np.angle(u)), '%.1f' % np.degrees(np.angle(u * np.conj(w))), '%.1f' % np.hypot(er(u, x[1], y[1]), er(w, x[3], y[3]))])
        cp = collections.defaultdict(dict)
        for kind, lab, B, m in v: cp[kind, tuple((a, str(b)) for a, b in m.items() if a != 'copy'), lab.split(' [')[0][-2:] in ('c0', 'c1') and lab.split(' [')[0][-2:]][m['copy']] = B
        for (kind, key, r), d in cp.items():
            if len(d) == 2:
                for k, q in enumerate(nm):
                    k0, n0, k1, n1 = d[0][k].sum(), d[0].shape[1] * W, d[1][k].sum(), d[1].shape[1] * W; z = np.sqrt(max(2 * (ll(k0, n0) + ll(k1, n1) - ll(k0 + k1, n0 + n1)), 0)); tally['copies'] += 1
                    if z >= BAR: moved.append([job, c, kind, ' '.join(str(b) for _, b in key), q, '%.3f' % (1 - 2 * k0 / n0), '%.3f' % (1 - 2 * k1 / n1), '%.1f' % z])
    dark_arrow = [r for r in arrow if r[5] == 'dark']
    for f, hd, r in (('rows', 'job chip kind circuit name shot_from shot_to shots mean_before mean_on mean_after score shape edges'.split(), rows), ('clean', 'job chip circuit name shot_from shot_to'.split(), clean), ('together', 'job chip kind circuit name partner shot_from shot_to partner_score how'.split(), tog), ('crowd', 'job chip kind circuit who shot_from shot_to names_at_2.5 by_luck spreads_above'.split(), mob), ('copies', 'job chip kind circuit name copy0 copy1 score'.split(), moved),
                     ('added', 'job chip which circuits name shot_from shot_to shots score'.split(), add), ('follow', 'job chip name from to found_in calibration no_wait dark_with_wait lit word'.split(), foll), ('arrow', 'job chip name from to kind circuit waits copy length_off angle_off length_on angle_on turn turn_error'.split(), arrow)):
        with open(H + 'shot_jumps_%s.tsv' % f, 'w', newline='') as o: w = csv.writer(o, delimiter='\t'); w.writerow(hd); w.writerows(r)
    WD = collections.defaultdict(collections.Counter); [WD[a[0], a[1]].update([a[-1]]) for a in foll]
    print('THE ORDER: these jobs saved shot order, the order the circuits were sent in, and the hour they were sent. No execution span and no clock time was saved, so the record DOES NOT SAY whether circuits were dealt in turn.\nThe nearest record on disk is four 11 Oct fez jobs of ours, sent the same way: one span covers all their circuits at once, with none for a circuit alone (arxiv_one_readout/history_rule/oct11_threebox/*.meta.json). That leans to dealt in turn. It is another day.\nFrom the readings themselves: a step at the same place in many circuits, sent in scrambled order, says dealt in turn; ONE CIRCUIT ONLY leans the other way. By job, stretches found: ' + '; '.join('%s %s: %s' % (*k, ', '.join('%s %d' % x for x in n.most_common())) for k, n in WD.items()))
    print('\nNOT READ HERE: ' + UNREAD)
    print('\nREAD, BY JOB: names x circuits read | jumped stretches | flicker'); [print('   %-28s %-10s %-12s %6d | %4d | %4d' % (*k[:3], tally[k], tally[(*k[:3], 'jump')], tally[(*k[:3], 'flicker')])) for k in list(tally) if isinstance(k, tuple) and k[3] == 'read']
    print('\nWHO, BY NAME'); [print('   %-10s %-14s %3d: %s' % (c, q, len(v), ', '.join('%s %s %d' % (j, k, n) for (j, k), n in collections.Counter((a, b) for a, b, _ in v).most_common()))) for (c, q), v in sorted(names.items(), key=lambda t: -len(t[1]))]
    print('\nCIRCUITS ADDED UP (%d names x groups read)' % tally['added']); [print('  ', *a) for a in add]
    print('\nEACH JUMP THROUGH ITS JOB: score on the same stretch, no search (circuits). job chip name from to found_in | calibration | no wait | dark with a wait | lit | word'); [print('  ', *a[:6], '|', ' | '.join(a[6:])) for a in foll]
    print('\nTHE DARK ARROW, off the stretch and on it. job chip name from to kind circuit waits copy | length, angle off | length, angle on | turn +- error, degrees (lit rows are in the file only)'); [print('  ', *a[:9], '|', *a[9:11], '|', *a[11:13], '|', *a[13:]) for a in dark_arrow if (a[1], a[2]) in {(x[1], x[4]) for x in add} | {(x[1], x[4]) for x in rows}]
    print('\nCROWD: circuits where names step together, more than either zero allows; %d read. A CROWD is a line with its own jumpers set aside: %d' % (tally['own jumpers set aside'], sum(m[4] == 'own jumpers set aside' for m in mob))); [print('  ', *m) for m in sorted(mob, key=lambda m: m[4] != 'own jumpers set aside')]
    print('\nTOGETHER: %d lines, in shot_jumps_together.tsv' % len(tog)); [print('  ', *t) for t in tog[:80]]; print('\nMOVED BETWEEN COPIES (6 sigma or more): %d of %d, in shot_jumps_copies.tsv' % (len(moved), tally['copies']))
def wordplants():
    g = np.random.default_rng(1229); n = 200; base = {'calibration': 4, 'no wait': 4, 'dark with a wait': 8, 'lit': 8}; want = {'one dark circuit': ('ONE CIRCUIT ONLY',), 'every circuit with a wait': ('NEEDS A WAIT',), 'every circuit but calibration': ('THERE WITH NO WAIT',), 'every circuit': ('READ-OUT',), 'nothing': ("CAN'T TELL",)}; ok = True; print('\nTHE WORD, on a stretch 1,000 long in circuits of 3,000 coin tosses, a step of 0.5')
    for k, w in want.items():
        c = collections.Counter()
        for _ in range(n):
            G = {}
            for cl, m in base.items():
                G[cl] = []
                for r in range(m):
                    hit = k == 'every circuit' or (k == 'every circuit but calibration' and cl != 'calibration') or (k == 'every circuit with a wait' and cl in ('dark with a wait', 'lit')) or (k == 'one dark circuit' and cl == 'dark with a wait' and r == 0); q = np.full(120, .5); q[40:80] += .25 * hit; G[cl].append(on(g.binomial(W, q).astype(float), 40, 80))
            c[verdict(G)[0]] += 1
        print('   step in %s: %s' % (k, ', '.join('%s %d' % x for x in c.most_common()))); ok &= sum(c[x] for x in w) >= .95 * n
    print('WORD GATE:', 'PASS' if ok else 'FAIL'); return ok
def allplants(): print('script', sha(__file__)); r = [wordplants(), plants(), crowdplants(), addplants()]; return all(r)
sha = lambda p: hashlib.sha256(open(p, 'rb').read()).hexdigest()[:16]
def rehearse():
    import tempfile
    with tempfile.TemporaryDirectory() as d: real(None, np.random.default_rng(1228), d + '/')
if __name__ == '__main__': m = sys.argv[1]; sys.exit(0 if (allplants() if m == 'plants' else ((rehearse() if m == 'rehearse' else real(sys.argv[2])) or True)) else 1)
