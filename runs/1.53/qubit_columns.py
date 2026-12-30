# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

None
import hashlib, json, os
import numpy as np
def tested():
    None
    me = os.path.abspath(__file__); name = os.path.basename(me)
    if me != os.path.expanduser('~/repo/checks/tools/') + name: return
    with open(me, 'rb') as f: h = hashlib.sha256(f.read()).hexdigest()
    try:
        with open(os.path.join(os.path.dirname(me), 'columns_tested.tsv')) as f: ok = [name, h] in [l.split('\t')[:2] for l in f]
    except OSError: ok = False
    if not ok: raise SystemExit('REFUSED: %s was changed without its test. Put the draft through checks/tools/save_columns.py' % name)
if __name__ != '__main__': tested()
def tied(j, m):
    None
    return bool(j.get('pairs')) and m.get('arm', 'P') == 'P'
def names(j, m):
    if 'info' in j:
        i = j['info']
        if 'layouts' in i: return list(i['layouts'][m['layout']]['S']) if m['layout'] >= 0 else list(range(j['n_qubits']))
        if 'S_ball' in i: return list(i['S_' + m['layout']])
        return list(range(j['n_qubits'])) if j.get('run') == 'dd' else list(i['S'])
    return [q for p in j['pairs'] for q in p] + list(j.get('singles', [])) if tied(j, m) else list(j['S'])
def spots(j, z):
    None
    out = []
    for s in '01': v = np.concatenate([z['c_%d' % i] for i, m in enumerate(j['meta']) if m.get('arm') == 'CAL' and m.get('state') == s]); c = np.median(v.real, 0) + 1j * np.median(v.imag, 0); out += [c, np.median(np.abs(v - c), 0) / 1.1774]
    return out[0], out[2], out[1], out[3]
def near(j, z, i, q):
    a, b, sa, sb = spots(j, z); x = z['fin_%d' % i]; q = np.array(q); return float(((np.abs(x - a[q]) < 3 * sa[q]) | (np.abs(x - b[q]) < 3 * sb[q])).mean())
def alike(j, z, i, q):
    None
    v = 1. - 2 * np.unpackbits(z['fin_%d' % i], axis=1)[:, ::-1][:, :len(q)]; at = {n: k for k, n in enumerate(q)}
    return float(np.median([abs((v[:, at[a]] * v[:, at[b]]).mean() - v[:, at[a]].mean() * v[:, at[b]].mean()) for a, b in j['pairs']]))
def check(j, z, order=names):
    k = [i for i in range(len(j['meta'])) if 'fin_%d' % i in z.files and j['meta'][i].get('arm') != 'CAL']
    if not np.iscomplexobj(z['fin_%d' % k[0]]):
        for i in k:
            if z['fin_%d' % i].shape[1] != -(-len(order(j, j['meta'][i])) // 8): raise SystemExit('REFUSED: %d bytes a shot for %d names' % (z['fin_%d' % i].shape[1], len(order(j, j['meta'][i]))))
        t = [i for i in k if tied(j, j['meta'][i])]
        if not t: return None
        d = [i for i in t if j['meta'][i].get('setting') == 'ZZ' and j['meta'][i].get('mode') == 'D']
        if not d: raise SystemExit("REFUSED: a pair job with no dark ZZ circuit, so nothing shows which columns are tied")
        i = min(d, key=lambda i: j['meta'][i]['N']); q = order(j, j['meta'][i])
        if len(set(q)) != len(q) or not {n for p in j['pairs'] for n in p} <= set(q): raise SystemExit('REFUSED: a name is there twice, or a paired name is missing')
        s = alike(j, z, i, q)
        if s < .5: raise SystemExit("REFUSED: the two names of a pair read alike only %.2f in the dark, so the columns carry the wrong names" % s)
        return s
    s = min(near(j, z, i, order(j, j['meta'][i])) for i in k[::max(1, len(k) // 6)])
    if s < .9: raise SystemExit('REFUSED: only %.2f of the points land near their own name\'s spot, so the columns carry the wrong names' % s)
    return s
if __name__ == '__main__':
    import glob, sys
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import pair_order
    R = os.path.expanduser('~/repo/arxiv_one_readout/'); bad = 0; flat = lambda j, m: list(j['S']); turn = lambda j, m: list(j['S'])[1:] + list(j['S'])[:1]
    for f in sorted(glob.glob(R + '*/*job*_ibm_*.json')):
        g = os.path.join(os.path.dirname(f), os.path.basename(f).replace('job', 'raw')[:-5] + '.npz')
        if not os.path.exists(g): continue
        j = json.load(open(f))
        if 'info' in j or not j.get('S') or not j.get('meta'): continue
        z = np.load(g)
        if not any(k.startswith('fin_') for k in z.files): continue
        t = [m for m in j['meta'] if tied(j, m)]
        if t and names(j, t[0]) != pair_order.order(j): print('NOT THE SAME as pair_order.py', f); bad = 1
        s = check(j, z)
        if s is None: print('%-46s packed, no pairs: the width fits, the order rests on the build code' % f[len(R):]); continue
        try: check(j, z, flat if t else turn); w = 'NOT CAUGHT'; bad = 1
        except SystemExit as e: w = str(e)[:88]
        print('%-46s right order %.3f | wrong order %s' % (f[len(R):], s, w))
    import re, subprocess
    B = os.path.expanduser('~/repo/'); fs = subprocess.run(['grep', '-rlE', '--include=*.py', 'qubit_columns', B + 'checks', B + 'DISCO'], capture_output=True, text=True).stdout.split()
    for f in sorted(fs):
        for n, l in enumerate(open(f, encoding='utf-8', errors='replace'), 1):
            if os.path.abspath(f) != os.path.abspath(__file__) and re.search(r'\bcheck\([^()#;]*\)\s*(is\b|==|!=)', l): print('READS A SCORE AS "HAS RAW POINTS": %s:%d' % (f, n)); bad = 1
    print('%d scripts use this tool; %s' % (len(fs), 'see above' if bad else 'none reads a score as raw points')); raise SystemExit(bad)
