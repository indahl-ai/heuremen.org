# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

""
import collections, os, re, urllib.parse, urllib.request
from concurrent.futures import ThreadPoolExecutor
H = os.path.dirname(os.path.abspath(__file__)); D = H + '/raw/ah35/xte/'; B = 'https://nasa-heasarc.s3.amazonaws.com/?list-type=2&'
def page(**k):
    out, tok = [], None
    while True:
        q = dict(k); q.update({'continuation-token': tok} if tok else {}); x = urllib.request.urlopen(B + urllib.parse.urlencode(q), timeout=40).read().decode()
        out.append(x); m = re.search(r'<NextContinuationToken>(.*?)<', x); tok = m and m[1]
        if not tok: return ''.join(out)
if __name__ == '__main__':
    with ThreadPoolExecutor(8) as p:
        ao = re.findall(r'<Prefix>(xte/data/archive/AO\d+/)</Prefix>', page(prefix='xte/data/archive/AO', delimiter='/')); where = {}
        for a, x in zip(ao, p.map(lambda a: page(prefix=a, delimiter='/'), ao)): where.update({m: a + 'P' + m + '/' for m in re.findall(r'/P(\d{5})/</Prefix>', x)})
        obs = sorted({l.split('\t')[4] for l in open(D + 'pick.tsv').read().split('\n')[1:] if l}); miss = [o for o in obs if o[:5] not in where]; print(len(obs), 'pointings;', len(ao), 'cycles; proposals not in the archive:', sorted({o[:5] for o in miss}) or 'none')
        got = dict(zip(obs, p.map(lambda o: re.findall(r'<Key>(.*?)</Key>.*?<Size>(\d+)</Size>', page(prefix=where[o[:5]] + o + '/')) if o not in miss else [], obs)))
    open(D + 'files.tsv', 'w').write(''.join('%s\t%s\t%s\n' % (o, k, n) for o in obs for k, n in got[o]))
    kind = collections.Counter(); size = collections.Counter(); have = collections.defaultdict(set)
    for o in obs:
        for k, n in got[o]: f = k.split('/'); g = '/'.join(f[6:-1]) + '/' + re.sub(r'\d', '#', re.sub(r'_[0-9a-f]+(-[0-9a-f]+)*', '_*', f[-1])); kind[g] += 1; size[g] += int(n); have[g].add(o)
    for g, n in sorted(kind.items(), key=lambda z: -len(have[z[0]]))[:60]: print('%4d files in %3d pointings %8.1f MB  %s' % (n, len(have[g]), size[g] / 1e6, g))
