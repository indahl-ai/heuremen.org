# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

""
import hashlib, os, re, sys, urllib.parse, urllib.request
from concurrent.futures import ThreadPoolExecutor
H = os.path.dirname(os.path.abspath(__file__)); D = H + '/raw/grs1915/'; U = D + 'xte/more/'; S3 = 'https://nasa-heasarc.s3.amazonaws.com/'
G = {'__file__': H + '/grs1915_fetch.py', '__name__': 'x'}; exec(open(H + '/grs1915_fetch.py').read(), G); page = G['page']
CODE = dict(I='10408-01', J='10258-01', K='20402-01', L='20187-02', M='20186-03', N='30402-01', O='30703-01', P='40703-01', Q='40403-01', R='40115-01')
def table():
    ""
    t = open(D + 'papers/n0112044/src_x/re_submittedversion_radiopaper.tex', encoding='latin-1').read(); out = []
    for l in t.split('\n'):
        c = [re.sub(r'\\textbf\{([^}]*)\}|\\\\|\\hline|~', lambda m: m[1] or ' ', x).strip() for x in l.split('&')]
        if len(c) == 7 and re.fullmatch(r'5\d{4}', c[0]):
            o = c[1].replace('\\', ''); k = CODE[o[0]]; p = o[2:].split('/'); s = p[0].split('-')[0]; out.append(dict(day=int(c[0]), obs=[k + '-' + s + '-' + (x.split('-')[1] if '-' in x else x) for x in p], cls=re.sub(r'[\\$^{}a-f]*\^\{?.*$', '', c[3]).strip() if '^' in c[3] else c[3].strip(), overlap=int(c[2]), radio=c[4], long=c[5], short=c[6]))
    return out
def pointings(): return G['pointings']()
def groups():
    T = table(); P = pointings(); day = lambda a, b: [p[0] for p in P if p[2] > a and p[1] < b and p[3] > 300 and not re.search(r'[AZ]$', p[0])]; g = {}
    g['cycles'] = [o for r in T if not re.fullmatch(r'\$\\chi(_\d)?\$', r['cls']) for o in r['obs']]; g['steady'] = [o for r in T if re.fullmatch(r'\$\\chi(_\d)?\$', r['cls']) for o in r['obs']]
    g['infrared'] = day(50672.9, 50676.2) + day(52481.9, 52484.2) + day(51004.0, 51005.0); g['radio'] = day(50699.7, 50701.2) + day(51317.8, 51320.2); g['may97'] = day(50583.2, 50584.) + day(50597.2, 50597.3); return g
if __name__ == '__main__':
    P = {p[0]: p for p in pointings()}; g = groups(); have = set(os.listdir(D + 'xte/obs')) | set(os.listdir(D + 'xte/unseen/obs'))
    for k, v in g.items(): v = list(dict.fromkeys(v)); g[k] = [o for o in v if o not in have]; print('%s: %d pointings, %d already read; not on the list by that name: %s' % (k, len(v), len(v) - len(g[k]), [o for o in v if o not in P] or 'none'))
    for k in ('infrared', 'radio', 'may97'): print(k, ', '.join('%s %.3f-%.3f %ds' % P[o] for o in g[k]))
    if sys.argv[1] == 'get':
        obs = [o for k in sys.argv[2:] for o in g[k]]
        with ThreadPoolExecutor(8) as p:
            ao = re.findall(r'<Prefix>(xte/data/archive/AO\d+/)</Prefix>', page(prefix='xte/data/archive/AO', delimiter='/')); AO = {}
            for a, x in zip(ao, p.map(lambda a: page(prefix=a, delimiter='/'), ao)):
                for m in re.findall(r'/P(\d{5})/</Prefix>', x): AO.setdefault(m, []).append(a + 'P' + m + '/')
            G['AO'] = AO; F = dict(zip(obs, p.map(G['files'], obs))); print('%d pointings, %d files, %.0f MB; empty: %s' % (len(obs), sum(map(len, F.values())), sum(n for v in F.values() for _, n in v) / 1e6, [o for o in obs if not F[o]] or 'none'))
            def get(a):
                o, k, n = a; d = U + 'obs/' + o + '/'; os.makedirs(d, exist_ok=True); f = d + k.split('/')[-1]
                if not os.path.exists(f) or os.path.getsize(f) != n: open(f, 'wb').write(urllib.request.urlopen(S3 + urllib.parse.quote(k), timeout=300).read())
                assert os.path.getsize(f) == n, f; return hashlib.sha256(open(f, 'rb').read()).hexdigest(), f[len(U):]
            old = dict(reversed(l.split('  ')) for l in open(U + 'SHA256SUMS').read().splitlines()) if os.path.exists(U + 'SHA256SUMS') else {}; old.update({f: h for h, f in p.map(get, sorted((o, k, n) for o, v in F.items() for k, n in v))}); open(U + 'SHA256SUMS', 'w').write(''.join('%s  %s\n' % (old[f], f) for f in sorted(old))); print('downloaded and hashed; %d files on the list' % len(old))
