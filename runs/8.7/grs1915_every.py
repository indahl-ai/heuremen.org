# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

None
import collections, functools, os, sys, warnings; warnings.filterwarnings('ignore')
os.environ.setdefault('OMP_NUM_THREADS', '1')
import numpy as np
from numpy.lib.stride_tricks import sliding_window_view as wins
H = os.path.dirname(os.path.abspath(__file__)); mode = sys.argv[1] if __name__ == '__main__' and len(sys.argv) > 1 else ''
def lib(f): a = sys.argv; sys.argv = ['x', 'none', '']; N = {'__file__': H + '/' + f, '__name__': 'x'}; exec(compile(open(H + '/' + f).read(), f, 'exec'), N); sys.argv = a; return N
@functools.lru_cache(None)
def LI(): return lib('grs1915_line.py')
ledger = lib('nodrop.py')['ledger']
STANDS, DEEP, LEAST, LIGHT = .6, 5.5, 60, 2600.; GAIN = (50163, 50188, 51259, 51677)
def quiet(F):
    None
    n = len(F); m = np.nanmedian(wins(np.pad(np.log(np.maximum(F, 1e-9)), 1, constant_values=np.nan), 3), 1); q = wins(np.pad(m, 5, constant_values=np.nan), 10); k = (np.nanmax(q, 1)[:n] - np.nanmin(q, 1)[:n]) < .45; e = np.flatnonzero(np.diff(np.r_[0, k.astype(int), 0])); return [(int(a), int(b - 1), float(np.exp(m[a:b].min()))) for a, b in zip(e[::2], e[1::2]) if b - 1 - a >= 50]
def one(q, a, j, least, A):
    None
    at, n = q['at'], q['b'] - q['a']; F = A['F'][at:at + n].astype(float); e = j + int(np.argmax(F[j:j + 25])) if j + 25 < n else j; nu, sc = A['nu'][at + a:at + e].astype(float), A['sc'][at + a:at + e]; m = np.convolve(np.pad(nu, 7, mode='edge'), np.ones(15) / 15, 'valid'); low_at = int(m.argmin())
    lo, hi = max(a + low_at + 20, e - 250), min(e + 30, n - 1); z = [F[i] / np.median(F[i - 10:i - 2]) if i >= 10 else 0 for i in range(lo, hi)] if hi > lo + 5 else [0]; i = int(np.argmax(z)); jump = float(z[i]); s = lo + i if jump >= 1.5 else e
    after = F[e + 1:e + 61]; start, end = a >= 8, j + 20 < n and (after > 500).sum() >= 30; sure = float(np.mean(sc > np.log(3))); pitch = float(m.min()); length = s - a
    beat = sure >= STANDS
    deep = beat and pitch < DEEP
    return dict(t0=q['a'] + a, t1=q['a'] + (s if end else e), start=start, end=end, beat=beat, deep=deep, pitch=pitch, length=length, fired=bool(end and beat and length >= 100), bright=least > LIGHT, row=dict(sure=sure, low_pitch=pitch, low_at=low_at, end_pitch=float(np.median(nu[-25:-5])), jump=jump, sec=e - a, a=q['a'] + a, b=q['a'] + e, spike_s=q['a'] + s, least=least), track=(at + a, at + e))
@functools.lru_cache(None)
def every():
    None
    P, A, _ = LI()['whole'](); W = {}; new = 0; out = []
    for q in LI()['runs'](): W.setdefault(q['obs'], []).append(q)
    for q in LI()['runs']():
        S = [dict(s, bright=False) for s in q['stretch']]; F = A['F'][q['at']:q['at'] + q['b'] - q['a']].astype(float); on_file = [(s['row']['a'], s['row']['b']) for r in W[q['obs']] for s in r['stretch']]
        for a, j, least in quiet(F) if len(F) >= 60 else []:
            if least > LIGHT and not any(min(j + q['a'], y) - max(a + q['a'], x) > .5 * (j - a) for x, y in on_file): S.append(one(q, a, j, least, A)); new += 1
        S.sort(key=lambda s: s['t1']); out.append(dict(q, stretch=S))
    return out
def why(s): return ('bright, ' if s['bright'] else '') + ('silent' if not s['beat'] else 'standing') + (', cut' if not (s['end'] and s['start']) else ', short' if s['length'] < LEAST else '')
def named(E): return [('%s@%d%s' % (q['obs'], s['t0'], 'b' if s['bright'] else ''), q, s) for q in E for s in q['stretch']]
reads = lambda s: '%d s%s, beat share %.2f, tracked %.1f a second' % (s['length'], '' if s['end'] and s['start'] else ' or more', s['row']['sure'], s['pitch'])
def rows(sets='file', say=print):
    None
    let = {'file': [], 'all': ['short', 'silent', 'bright']}.get(sets, sets.split('+')); O, used, apart, N = [], [], {}, named(every())
    for i, q, s in N:
        out = 'an end not seen' if not (s['end'] and s['start']) else "on the tracker's lowest rung" if s['pitch'] <= 1.55 else next((k for k, m in (('bright', s['bright']), ('silent', not s['beat']), ('short', s['length'] < LEAST)) if m and k not in let), None)
        if out: apart.setdefault(out, {})[i] = reads(s); continue
        deep = s['pitch'] < DEEP; used.append(i); O.append((q['day'], float(s['length']), float(s['pitch']), float(deep and s['length'] >= 100), float(deep), float(q['fold'] == 'all/'), s['row']['sure'], float(s['bright'])))
    ledger("GRS 1915+105 quiet stretches, door '%s'" % sets, [i for i, _, _ in N], used, apart, say=say, show=False); return np.array(O, float)
if mode == 'known':
    P, A, _ = LI()['whole'](); D = []; miss = 0; tot = 0
    for q in LI()['runs']():
        F = A['F'][q['at']:q['at'] + q['b'] - q['a']].astype(float); mine = [one(q, a, j, l, A) for a, j, l in (quiet(F) if len(F) >= 60 else [])]
        for s in q['stretch']:
            tot += 1; m = [o for o in mine if abs(o['row']['a'] - s['row']['a']) <= 3 and abs(o['row']['b'] - s['row']['b']) <= 3]
            if m: o = m[0]; D.append((o['pitch'], s['pitch'], o['row']['sure'], s['row']['sure'], o['length'], s['length'], o['end'] == s['end'], o['start'] == s['start'], o['beat'] == s['beat'], o['row']['jump'], s['row']['jump'], o['row']['end_pitch'], s['row']['end_pitch']))
            else: miss += 1
    D = np.array(D, float); st = D[:, 3] >= STANDS; r = lambda a, b, k=slice(None): 'x%.3f in the middle, 90 of 100 within x%.3f' % (np.exp(np.median(np.log(D[k, a] / D[k, b]))), np.exp(np.quantile(np.abs(np.log(D[k, a] / D[k, b])), .9)))
    print('THE SAME STRETCH READ TWICE: %d of the %d on file are found again to 3 s from the light alone (%d are not: the file\'s rule may bridge a hole of up to 60 s, this one never does)' % (len(D), tot, miss)); print('   beat share, this less the file\'s: %+.3f in the middle, 90 of 100 within %.3f; standing or silent the same on %d of %d' % (np.median(D[:, 2] - D[:, 3]), np.quantile(np.abs(D[:, 2] - D[:, 3]), .9), D[:, 8].sum(), len(D))); print('   lowest beat, this over the file\'s: standing %s; silent %s' % (r(0, 1, st), r(0, 1, ~st))); print('   release beat: standing %s' % r(11, 12, st)); print('   length: %s | closing jump: %s | end seen the same on %d, start on %d' % (r(4, 5), r(9, 10, (D[:, 9] > 0) & (D[:, 10] > 0)), D[:, 6].sum(), D[:, 7].sum())); print('\nthings looked at: 7')
if mode == 'ledger':
    E = every(); N = named(E); T = [(q, s) for _, q, s in N]; apart = {}; [apart.setdefault(why(s), {}).__setitem__(i, reads(s)) for i, q, s in N if why(s) != 'standing']
    ledger('GRS 1915+105, every quiet stretch', [i for i, _, _ in N], [i for i, q, s in N if why(s) == 'standing'], apart, show=False); sec = lambda S: sum(s['t1'] - s['t0'] for _, s in S); tot = sum(q['b'] - q['a'] for q in E); print('   seconds of the %d watched: ' % tot + ', '.join('%s %.1f of 100' % (k, 100 * sec([x for x in T if (why(x[1]).split(', cut')[0].split(', short')[0]) == k]) / tot) for k in ('standing', 'silent', 'bright, standing', 'bright, silent')))
    Y = LI()['YEAR']; yr = sorted({int(Y(q['day'])) for q in E}); days = lambda f: len({q['day'] for q, s in T if f(s)}); print('   days with a stretch: %d; with one on the old file: %d; that only the bright ones fill: %d' % (days(lambda s: True), days(lambda s: not s['bright']), days(lambda s: True) - days(lambda s: not s['bright'])))
    for nm, k in (('first pointings and neighbors', False), ('new pointings', True)): c = collections.Counter(why(s) for q, s in T if (q['fold'] == 'all/') == k); print('   %-30s %s' % (nm, ', '.join('%s %d' % x for x in c.most_common())))
    print('   bright ones by year: ' + ', '.join('%d: %d' % (y, sum(s['bright'] and int(Y(q['day'])) == y for q, s in T)) for y in yr))
    with open(H + '/grs1915_every.tsv', 'w') as f:
        f.write('# GRS 1915+105: every quiet stretch, 1996 to 2012, by grs1915_every.py ledger. length runs from the first quiet second to the closing jump; cut ones are at least that long\n' + '\t'.join(('pointing', 'day', 'from_s', 'seconds', 'start_seen', 'end_seen', 'beat_share', 'lowest_beat', 'release_beat', 'closing_jump', 'kind')) + '\n')
        for q, s in T: f.write('\t'.join(map(str, (q['obs'], q['day'], s['t0'], '%d' % s['length'], int(s['start']), int(s['end']), '%.2f' % s['row']['sure'], '%.2f' % s['pitch'], '%.2f' % s['row']['end_pitch'], '%.2f' % s['row']['jump'], why(s)))) + '\n')
    print('written: grs1915_every.tsv, %d rows' % len(T))
