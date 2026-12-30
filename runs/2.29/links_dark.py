# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

None
import hashlib, json, os, sys
import numpy as np
from concurrent.futures import ProcessPoolExecutor
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H); R = os.path.expanduser('~/repo/arxiv_one_readout/dd_run/'); CH = ('fez', 'kingston', 'marrakesh'); NS = np.array([0, 2, 4, 8, 16]); SH = 4000
AG = np.r_[np.linspace(-.02, .1, 61), np.linspace(.105, .25, 30), np.linspace(.27, .8, 14)]; BG = np.array([0, .0001, .0002, .0004, .0007, .0011, .0016, .0024, .004, .007, .012]); KG = np.linspace(-1, 3, 21); FLOOR = .04
rank = lambda x: np.argsort(np.argsort(x, kind='stable'), kind='stable').astype(float); rho = lambda a, b: float(np.corrcoef(rank(a), rank(b))[0, 1])
def chip(c):
    p = json.load(open(R + 'props_dd_ibm_%s.json' % c)); j = json.load(open(R + 'job_dd_ibm_%s.json' % c)); S = list(j['info']['S']); us = j['info']['L_dt'] * j['info']['dt'] * 1e6; Z = {x['name'][3:]: x['value'] * 1e6 for x in p['general'] if x['name'].startswith('zz_')}; f = [[] for _ in S]; blank = [[] for _ in S]
    for a, b in sorted({tuple(sorted(x['qubits'])) for x in p['gates'] if len(x['qubits']) == 2}):
        if a in S and b in S:
            v = Z.get('%d%d' % (a, b), Z.get('%d%d' % (b, a), 0.))
            for u, w in ((a, b), (b, a)): (f if v else blank)[S.index(u)].append((w, v))
    T2 = np.array([next((y['value'] for y in p['qubits'][q] if y['name'] == 'T2'), np.nan) for q in S]); return dict(S=S, us=us, f=f, blank=blank, T2=T2, L=np.array([[np.prod([abs(np.cos(np.pi * v * 1e-3 * us * N)) for _, v in g]) if g else 1. for N in NS] for g in f]))
def table(y, L, w):
    None
    lg = 2 * np.log(np.maximum(L, 1e-3)); m = np.exp(-2 * AG[:, None] * NS)[None, :, None, None] * np.exp(-2 * BG[:, None] * NS ** 2)[None, None, :, None] * np.exp(np.clip(KG[None, :, None] * lg[:, None], -30, 8))[:, None, None]
    g = np.einsum('qn,qabkn->qabk', w * y, m, optimize=True); return ((w * y * y).sum(1)[:, None, None, None] - np.maximum(g, 0) ** 2 / np.einsum('qn,qabkn->qabk', w, m * m, optimize=True)).min(1)
def best(t):
    s = (3 * np.log1p(t / 3)).sum(0).min(0); i = int(np.clip(np.argmin(s), 1, len(KG) - 2)); d = s[i - 1] - 2 * s[i] + s[i + 1]; return KG[i] + (KG[1] - KG[0]) * np.clip(.5 * (s[i - 1] - s[i + 1]) / max(d, 1e-9), -1, 1)
def fit(y, L, g, boot=60, deals=30, nl=None):
    w = 1 / ((FLOOR * np.maximum(y, .01)) ** 2 + 2 * np.maximum(y, 0) / SH + 2 / SH ** 2); t = table(y, L, w); k = best(t); e = np.std([best(t[g.integers(0, len(y), len(y))]) for _ in range(boot)]); D = []
    for _ in range(deals):
        o = np.arange(len(y))
        for n in set(nl): i = np.flatnonzero(nl == n); o[i] = g.permutation(i)
        D.append(best(table(y, L[o], w)))
    return k, e, np.array(D), t
def word(ks, es, ds):
    None
    w = 1 / np.maximum(es, .05) ** 2; k = (w * ks).sum() / w.sum(); e = max(w.sum() ** -.5, np.std(ks, ddof=1) / len(ks) ** .5); d = (w[:, None] * ds).sum(0) / w.sum(); real = k - 2 * e > 0 and k > d.mean() + 2.5 * d.std()
    return ("AT THE CHIP'S OWN SIZE" if k - 2 * e < 1 < k + 2 * e and k - 2 * e > .3 else 'THERE, ANOTHER SIZE') if real else 'NOT THERE' if k + 2 * e < .5 else "CAN'T TELL", k, e, d
def lens2(y, axis): return (y ** 2 - (1 - y ** 2) / (SH - 1)).sum(axis)
def start(c):
    None
    return read(c, (0,))[:, :, 0]
def read(c, waits=tuple(NS)):
    j = json.load(open(R + 'job_dd_ibm_%s.json' % c)); z = np.load(R + 'raw_dd_ibm_%s.npz' % c); S = np.array(j['info']['S']); m = {(e['dd'], e['mode'], e['N'], e['setting'], e['copy']): i for i, e in enumerate(j['meta'])}; ex = lambda *k: 1 - 2 * np.unpackbits(z['fin_%d' % m[k]], axis=1)[:, ::-1][:, S].mean(0)
    return np.array([[lens2(np.array([[ex(d, 'D', N, s, i) for s in ('XX', 'YY')] for i in (0, 1)]), 1).mean(0) for N in waits] for d in ('off', 'on')]).transpose(0, 2, 1)
KINDS = dict([('as called: links at the printed size', (1., 1.)), ('no links at all', (0., 0.)), ('links there, but the echo undoes them', (1., 0.)), ('links a quarter as strong in fade', (.25, .25)), ('links at twice the fade', (2., 2.)), ('printed sizes off by a third, one by one', (1., 1.))])
def world(a):
    kind, i = a; g = np.random.default_rng([117, i, list(KINDS).index(kind)]); out = []
    for d in (0, 1):
        K = []
        for c in CH:
            q = chip(c); st = np.sqrt(np.maximum(BASE[c][d], .0025)); T2 = np.where(np.isfinite(q['T2']), q['T2'], np.nanmedian(q['T2'])); a_ = q['us'] / T2 * np.exp(.4 * g.normal(size=len(T2))); b = np.exp(.8 * g.normal(size=len(T2))) * (.0015 if d == 0 else .0002)
            L = q['L'] if 'off by' not in kind else np.array([[np.prod([abs(np.cos(np.pi * v * u * 1e-3 * q['us'] * N)) for (_, v), u in zip(gg, h)]) if gg else 1. for N in NS] for gg, h in ((gg, np.exp(.33 * g.normal(size=3))) for gg in q['f'])])
            t = st[:, None] * np.exp(-a_[:, None] * NS - b[:, None] * NS ** 2) * np.maximum(L, 1e-4) ** KINDS[kind][d]; th = g.uniform(0, 2 * np.pi, t.shape); r = np.stack([t * np.cos(th), t * np.sin(th)]); r = np.clip(r + g.normal(size=(2,) + r.shape) * np.sqrt(np.maximum(1 - r ** 2, 0) / SH), -1, 1); y = lens2(r, 1).mean(0)
            k, e, D, _ = fit(y, q['L'], g, 40, 20, np.array([len(v) for v in q['f']])); ln = 1 - np.sqrt(np.maximum(y, 0)) / np.sqrt(np.maximum(y[:, :1], 1e-4)); K.append((k, e, D, rho(1 - q['L'][:, 3], ln[:, 3]), rho(1 - q['L'][:, 4], ln[:, 4])))
        w = word(np.array([v[0] for v in K]), np.array([v[1] for v in K]), np.array([v[2] for v in K])); out.append((w[0], w[1], w[2], [v[3] for v in K], [v[4] for v in K]))
    return kind, out
BASE = {}
def setup():
    for c in CH: BASE[c] = start(c)
if __name__ == '__main__':
    import per_unit; mode = sys.argv[1]
    if mode == 'list':
        for c in CH:
            q = chip(c); S, L = q['S'], q['L']; F = -np.log(np.maximum(L, 1e-3)); nb = [len(x) for x in q['blank']]; print('\n%s: a wait is %.3f microseconds | links wired from one of the 117 to another: %d, printed blank %d (%s) | neighbors with a blank: %d, of them no figure at all: %d' % (c, q['us'], (sum(len(x) for x in q['f']) + sum(nb)) // 2, sum(nb) // 2, ', '.join(sorted({'q%d-q%d' % tuple(sorted((s, w))) for s, x in zip(S, q['blank']) for w, _ in x})) or 'none', sum(n > 0 for n in nb), sum(n > 0 and not g for n, g in zip(nb, q['f']))))
            print('   foretold fade in ln: at 8 waits middle %.3f, middle half %.3f to %.3f; at 16 waits middle %.3f, middle half %.3f to %.3f | match of the foretold list with the printed 1/T2: %+.2f on %d with a T2; no T2 printed: %s' % (*np.percentile(F[:, 3], [50, 25, 75]), *np.percentile(F[:, 4], [50, 25, 75]), rho(F[np.isfinite(q['T2']), 3], 1 / q['T2'][np.isfinite(q['T2'])]), np.isfinite(q['T2']).sum(), ', '.join('q%d' % s for s, t in zip(S, q['T2']) if not np.isfinite(t)) or 'none'))
            per_unit.beside(F[:, 3], None, '   foretold fade at 8 waits, ' + c, ids=['q%d' % s for s in S])
            for i in np.argsort(-F[:, 3]): print('   q%-4d length left at 2, 4, 8, 16 waits: %.3f %.3f %.3f %.3f | links %s%s' % (S[i], *L[i, 1:], ', '.join('q%d %.2f kHz' % x for x in q['f'][i]) or 'NO FIGURE', ' | blank: %s, so the real fade could be more' % ', '.join('q%d' % w for w, _ in q['blank'][i]) if nb[i] else ''))
        sys.exit()
    if mode == 'plants':
        NW = 40
        with ProcessPoolExecutor(6, initializer=setup) as ex: Q = list(ex.map(world, [(k, i) for k in KINDS for i in range(NW)], chunksize=2))
        print('%d made-up worlds each, three chips together. Order match = the foretold list against the made-up dark loss, own way' % NW)
        for k in KINDS:
            for d in (0, 1):
                v = [q[1][d] for q in Q if q[0] == k]; W = {}; [W.__setitem__(x[0], W.get(x[0], 0) + 1) for x in v]; print('  %-42s echo %-3s | %-60s | K %+.2f (spread %.2f, error given %.2f) | order match by chip, 8 waits %s, 16 waits %s' % (k, ('off', 'on')[d], ', '.join('%s %d' % u for u in sorted(W.items())), np.mean([x[1] for x in v]), np.std([x[1] for x in v]), np.mean([x[2] for x in v]), *[' '.join('%+.2f' % u for u in np.mean([x[n] for x in v], 0)) for n in (3, 4)]))
        sys.exit()
    pl = open(H + '/LINKS_DARK_PLAN_clock.md', 'rb').read() if os.path.exists(H + '/LINKS_DARK_PLAN_clock.md') else b''; me = hashlib.sha256(open(os.path.abspath(__file__), 'rb').read()).hexdigest()[:16]
    trial = mode == 'rehearse'
    if not trial and (mode != 'open' or len(sys.argv) < 3 or len(sys.argv[2]) < 16 or not hashlib.sha256(pl).hexdigest().startswith(sys.argv[2]) or me.encode() not in pl): sys.exit('SHUT: the plan on disk must have this hash and name this script\'s hash')
    g = np.random.default_rng(1224); res = {}; ln = lambda y: .5 * np.log(np.maximum(y[:, :1], 1e-4) / np.maximum(y, 1e-4)); own = lambda y: 1 - np.sqrt(np.maximum(y, 0) / np.maximum(y[:, :1], 1e-4))
    print('A MADE-UP WORLD, not the read' if trial else 'THE READ. Not blind: the dark list at 8 waits, echo off, was seen before the rule')
    for c in CH:
        q = chip(c); nl = np.array([len(v) for v in q['f']]); Y = read(c) if not trial else np.array([np.maximum(start(c)[d], .0025)[:, None] * np.exp(-2 * q['us'] / 120 * NS)[None] * np.maximum(q['L'], 1e-3) ** 2 + g.normal(size=q['L'].shape) * .003 for d in (0, 1)])
        for d in (0, 1): res[c, d] = fit(Y[d], q['L'], g, 400, 200, nl)
        res[c] = q, Y
    print('\nTHE WORDS, three chips together'); W = {}
    for d in (0, 1): W[d] = w, k, e, D = word(*[np.array([res[c, d][i] for c in CH]) for i in range(3)]); print('  echo %-3s: %s | K %+.2f +- %.2f | the same lists dealt to other neighbors: %+.2f, spread %.2f' % (('off', 'on')[d], w, k, e, D.mean(), D.std()))
    for d in (0, 1):
        k3, e3, d3 = [np.array([res[c, d][i] for c in CH]) for i in range(3)]; one = lambda i, k: word(np.where(np.arange(3) == i, k, k3), e3, d3)[0]; fl = []
        for i, c in enumerate(CH):
            q, t = res[c][0], res[c, d][3]; big = np.argsort(-(1 - q['L'][:, 3]))[:6]; fl += ['%s without %s q%d' % (w, c, q['S'][n]) for n in range(len(t)) for w in [one(i, best(np.delete(t, n, 0)))] if w != W[d][0]]; o = np.arange(3) != i; w2 = word(k3[o], e3[o], d3[o]); print('  echo %-3s without %s: %s, K %+.2f +- %.2f' % (('off', 'on')[d], c, *w2[:3]))
        b6 = np.array([best(np.delete(res[c, d][3], np.argsort(-(1 - res[c][0]['L'][:, 3]))[:6], 0)) for c in CH]); w6 = word(b6, e3, d3); print('  echo %-3s without the six biggest links on each chip: %s, K %+.2f +- %.2f | one neighbor left out at a time: %s' % (('off', 'on')[d], *w6[:3], '; '.join(fl) or 'the word holds for all'))
    dk, de = W[1][1] - W[0][1], np.hypot(W[0][2], W[1][2]); there = [W[d][0] in ("AT THE CHIP'S OWN SIZE", 'THERE, ANOTHER SIZE') for d in (0, 1)]
    print('  WITH THE ECHO: %s | K on less K off %+.2f +- %.2f' % ('OUTLASTS THE ECHO' if all(there) and abs(dk) < max(2 * de, .25) else 'THE ECHO UNDOES IT' if there[0] and W[1][0] == 'NOT THERE' else "CAN'T TELL", dk, de))
    print('\nCHIP BY CHIP')
    for c in CH:
        q, Y = res[c]; S = q['S']; F = -np.log(np.maximum(q['L'], 1e-3)); ok = np.isfinite(q['T2']); it = np.where(ok, 1 / q['T2'], np.nanmedian(1 / q['T2']))
        for d in (0, 1):
            k, e, D, t = res[c, d]; y = Y[d]; out = [best(np.delete(t, i, 0)) for i in range(len(S))]; big = np.argsort(-F[:, 3])[:6]; m = np.argsort([abs(v - k) for v in out])[::-1][:3]
            print('  %-9s echo %-3s: K %+.2f +- %.2f, dealt %+.2f spread %.2f | one left out: %+.2f to %+.2f, most moved by %s | without the six biggest links: %+.2f | without those with a blank link: %+.2f' % (c, ('off', 'on')[d], k, e, D.mean(), D.std(), min(out), max(out), ', '.join('q%d (%+.2f)' % (S[i], out[i]) for i in m), best(np.delete(t, big, 0)), best(t[np.array([not b for b in q['blank']])])))
            for i, N in ((3, 8), (4, 16)):
                a, b = 1 - q['L'][:, i], own(y)[:, i]; r0 = [rho(g.permutation(a), b) for _ in range(1000)]; s0 = np.sqrt(np.maximum(y[:, 0], .0025)); full = np.mean([rho(a, 1 - np.hypot(s0 * q['L'][:, i] + g.normal(size=len(a)) / SH ** .5, g.normal(size=len(a)) / SH ** .5) / s0) for _ in range(200)]); R = np.array([rank(a), rank(b), rank(it)]); C = np.corrcoef(R); pr = (C[0, 1] - C[0, 2] * C[1, 2]) / np.sqrt((1 - C[0, 2] ** 2) * (1 - C[1, 2] ** 2)); s, f = ln(y)[:, i], F[:, i]
                print('      %2d waits, order match %+.2f (dealt at random %+.2f to %+.2f, a full match %+.2f), with the printed T2 taken out %+.2f; dark loss with 1/T2 %+.2f, foretold with 1/T2 %+.2f | foretold is %.0f in 100 of all the dark loss in ln; middle neighbor %.0f in 100' % (N, rho(a, b), *np.percentile(r0, [2.5, 97.5]), full, pr, C[1, 2], C[0, 2], 100 * f.sum() / s.sum(), 100 * np.median(f / np.maximum(s, .01))))
    print('\nEVERY NEIGHBOR, biggest foretold fade first. ln lost, foretold / seen echo off / seen echo on, at 8 and 16 waits (a length too short to see is held at 0.01). LEANS = which K its own five readings fit better, 1 or 0, echo on, and by how much')
    for c in CH:
        q, Y = res[c]; F = -np.log(np.maximum(q['L'], 1e-3)); a, b = ln(Y[0]), ln(Y[1]); i0, i1 = [int(np.argmin(abs(KG - v))) for v in (0, 1)]; sb = [int(np.argmin((3 * np.log1p(res[c, 1][3][:, :, i] / 3)).sum(0))) for i in (i0, i1)]; dl = res[c, 1][3][:, sb[0], i0] - res[c, 1][3][:, sb[1], i1]; print('\n%s: leans to 1: %d, to 0: %d, under 1 either way: %d' % (c, (dl >= 1).sum(), (dl <= -1).sum(), (abs(dl) < 1).sum()))
        for i in np.argsort(-F[:, 3]): print('   q%-4d 8: %.3f / %+.2f / %+.2f   16: %.3f / %+.2f / %+.2f   leans to %s by %.1f%s' % (q['S'][i], F[i, 3], a[i, 3], b[i, 3], F[i, 4], a[i, 4], b[i, 4], '1' if dl[i] > 0 else '0', abs(dl[i]), ' | has a blank link' if q['blank'][i] else ''))
