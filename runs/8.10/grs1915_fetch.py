# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

""
import collections, hashlib, os, re, sys, urllib.parse, urllib.request
from concurrent.futures import ThreadPoolExecutor
import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); D = H + '/raw/grs1915/'; X = D + 'xte/'; S3 = 'https://nasa-heasarc.s3.amazonaws.com/'
L = {'__file__': H + '/ah35_list.py', '__name__': 'x'}; exec(open(H + '/ah35_list.py').read(), L); page = L['page']
def dips():
    ""
    s = open(D + 'papers/src1005/article.tex', encoding='latin-1').read(); s = s[s.index('Confidence}\\\\'):]; s = s[s.index('\\startdata'):s.index('\\enddata')]; out, day = [], None
    for l in s.split('\n'):
        c = [re.sub(r'\\phn|\\\\', '', x).strip() for x in l.split('&')]
        if len(c) < 5: continue
        day = float(c[0]) if c[0] else day; lim = '>' in c[3]; v = re.findall(r'[\d.]+', c[3])
        out.append(dict(n=len(out) + 1, day=day, cls={'nu': 'nu', 'beta': 'beta', 'lambda': 'lambda', 'alpha': 'alpha'}[re.search(r'\\(\w+)', c[1])[1]], inst=c[2], sec=float(v[0]), err=float(v[1]) if len(v) > 1 else None, limit=lim, index=None if '--' in c[4] else int(c[4])))
    return out
def pointings():
    from astropy.io import fits
    t = fits.open(X + 'GRS1915+105.fits.gz')[1]; z = t.header['MJDREFI'] + t.header['MJDREFF']; return [(str(r['OBSID']).strip(), float(r['T_START_OBS']) + z, float(r['T_STOP_OBS']) + z, int(r['EXPOSURE'])) for r in t.data]
def match():
    P = pointings(); M = collections.OrderedDict()
    for d in dips():
        if d['inst'] == 'PCA': M.setdefault(d['day'], [p for p in P if p[1] - .012 <= d['day'] <= p[2] + .012])
    return M
def files(o):
    a = next((a for a in AO.get(o[:5], []) if o in page(prefix=a + o + '/', delimiter='/')), None)
    return [] if a is None else [(k, int(n)) for k, n in re.findall(r'<Key>(.*?)</Key>.*?<Size>(\d+)</Size>', page(prefix=a + o + '/')) if '/pca/FS' in k or '.xfl' in k]
if __name__ == '__main__':
    T = dips(); M = match(); print('dips in the table %d: PCA %d, JEM-X %d | full length %d, of them PCA %d | lower limits %d' % (len(T), sum(d['inst'] == 'PCA' for d in T), sum(d['inst'] != 'PCA' for d in T), sum(not d['limit'] for d in T), sum(not d['limit'] and d['inst'] == 'PCA' for d in T), sum(d['limit'] for d in T)))
    with ThreadPoolExecutor(8) as p:
        ao = re.findall(r'<Prefix>(xte/data/archive/AO\d+/)</Prefix>', page(prefix='xte/data/archive/AO', delimiter='/')); AO = {}
        for a, x in zip(ao, p.map(lambda a: page(prefix=a, delimiter='/'), ao)):
            for m in re.findall(r'/P(\d{5})/</Prefix>', x): AO.setdefault(m, []).append(a + 'P' + m + '/')
        obs = list(dict.fromkeys(q[0] for v in M.values() for q in v)); F = dict(zip(obs, p.map(files, obs)))
        for day, v in M.items():
            print('%.3f  dips %d (%s) -> %s' % (day, sum(d['day'] == day for d in T), ', '.join(('>' if d['limit'] else '') + '%.0f' % d['sec'] for d in T if d['day'] == day), '; '.join('%s %.3f to %.3f, %d s on source, %d files %.0f MB' % (*q, len(F[q[0]]), sum(n for _, n in F[q[0]]) / 1e6) for q in v) or 'NO POINTING FOUND'))
        print('pointings %d, files %d, %.0f MB' % (len(obs), sum(map(len, F.values())), sum(n for v in F.values() for _, n in v) / 1e6))
        if sys.argv[1] == 'get':
            def get(a):
                o, k, n = a; d = X + 'obs/' + o + '/'; os.makedirs(d, exist_ok=True); f = d + k.split('/')[-1]
                if not os.path.exists(f) or os.path.getsize(f) != n: open(f, 'wb').write(urllib.request.urlopen(S3 + urllib.parse.quote(k), timeout=300).read())
                assert os.path.getsize(f) == n, f; return '%s  %s' % (hashlib.sha256(open(f, 'rb').read()).hexdigest(), f[len(D):])
            h = list(p.map(get, sorted((o, k, n) for o, v in F.items() for k, n in v))); open(D + 'SHA256SUMS', 'w').write('\n'.join(h) + '\n'); print('downloaded and hashed %d files' % len(h))
