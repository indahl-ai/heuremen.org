# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

None
import json, os, sys, warnings; warnings.filterwarnings('ignore')
import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); D = H + '/raw/grs1915/'
def watch():
    a = sys.argv; sys.argv = ['x', 'none']; N = {'__file__': H + '/grs1915_watch.py', '__name__': 'x'}; exec(open(H + '/grs1915_watch.py').read(), N); sys.argv = a; return N
def center(tt):
    None
    from astropy import units as u; from astropy.coordinates import EarthLocation, SkyCoord; from astropy.io import fits; from astropy.time import Time; from astropy.utils import iers; iers.conf.auto_download = False
    m = fits.open(D + 'xte/GRS1915+105.fits.gz')[1].data; p = [float(np.nanmedian(np.array(m[k], float))) for k in ('RA', 'DEC')]; assert abs(p[0] - 288.8) < .2 and abs(p[1] - 10.95) < .2, p; c = SkyCoord(p[0] * u.deg, p[1] * u.deg); t = Time(np.asarray(tt, float), format='mjd', scale='tt', location=EarthLocation.from_geocentric(0, 0, 0, unit=u.m)); x = (t.tdb + t.light_travel_time(c, 'barycentric', ephemeris='builtin')).mjd; assert np.isfinite(x).all(), 'a time came back empty'; return x
def spans(k, hole=2):
    None
    i = np.flatnonzero(k); return [] if not len(i) else [(int(q[0]), int(q[-1]) + 1) for q in np.split(i, np.flatnonzero(np.diff(i) > hole + 1) + 1)]
HEAD = 'pointing start end length_s start_seen fired why_not beat_share lowest_pitch under_7.3 release_pitch bottom_after_s closing_jump light_low light_middle light_outside outside_rests_on_s fall_of_light line_mJy smax15_mJy smax_index flare15_mJy flareK_mJy day_swing_mJy class_kw class_1005.3304 f522_dip radio_words'.split()
if __name__ == '__main__' and sys.argv[1] == 'clock':
    t = np.arange(50180, 55930, 7.3); n = t - 51544.5; g = np.radians(357.528 + .9856003 * n); lam = np.radians(280.46 + .9856474 * n + 1.915 * np.sin(g) + .02 * np.sin(2 * g)); R = 1.00014 - .01671 * np.cos(g) - .00014 * np.cos(2 * g); e = np.radians(23.4393); a, d = np.radians(288.798), np.radians(10.946); star = np.array([np.cos(d) * np.cos(a), np.cos(d) * np.sin(a), np.sin(d)]); sun = R * np.array([np.cos(lam), np.cos(e) * np.sin(lam), np.sin(e) * np.sin(lam)]); hand = -499.004784 * star @ sun; got = (center(t) - t) * 86400; w = got - hand; print('%d dates, 1996 to 2012: the correction runs %.0f to %.0f s; against the hand formula it differs by %.1f to %.1f s' % (len(t), got.min(), got.max(), w.min(), w.max())); assert abs(w).max() < 6
if __name__ == '__main__' and sys.argv[1] == 'table':
    N = watch(); K = N['kw'](); Y = N['lib']('grs1915_days.py'); sw = {o: (r['swing'], r['kind']) for r in Y['table']() for o in r['obs']}; R = [r for r in N['dips']() if r['len'] >= 100]; T = {int(l.split('\t')[0]): l.rstrip('\n').split('\t') for l in open(H + '/grs1915_throws.tsv') if l[0].isdigit()}; F5 = json.load(open(D + 'xte/dips.json')); P = json.load(open(D + 'curves/pairs.json')); out = {}
    def outside(d):
        None
        v = []
        for f, M in N['readers']().items():
            for o in M['OBS']:
                if abs(M['day'](o, 0) - d) < .6 and o in day_of.get(int(d), ()): L = M['G']['light'](o)[0]; m = np.isfinite(L); [m.__setitem__(slice(a, b), False) for a, b, *_ in M['runs'](o)[2]]; v.append(L[m])
        v = np.concatenate(v) if v else np.array([]); return (float(np.median(v)) if len(v) > 10 else np.nan), len(v)
    day_of = {}; [day_of.setdefault(int(M['day'](o, 0) + 1e-6), set()).add(o) for f, M in N['readers']().items() for o in M['OBS']]; rows = []
    for r in R:
        d = int(N["readers"]()[r["fold"]]["day"](r["obs"], 0) + 1e-6)
        if d not in out: out[d] = outside(d + .5)
        lo, ns = out[d]; L = np.array(r['_L'], float)[:r['len']]; mid = float(np.nanmedian(L)); f = next((q for q in F5 if q['obs'] == r['obs'] and q['row'] and min(q['b'], r['b']) - max(q['a'], r['a']) > .6 * r['sec']), None); t = T.get(f['row']) if f else None
        own = [c for c in P if c['owner'] and c['flare'] and c['dip']['obs'] == r['obs'] and c['dip']['a'] == r['a']]; g = lambda s: next((c['flare']['size'] for c in own if c['night'].startswith(s)), np.nan); c = K.get(r['obs'], ('', '')); s = sw.get(r['obs'], (np.nan, ''))
        why = '; '.join(w for w, k in (('beat not standing', r['sure'] < .6), ('end not seen', r['cut'] in ('end', 'both') or r['open'])) if k); nu = np.array(r['_nu']); m = r['len']
        rows.append(dict(zip(HEAD, [r['obs'], r['a'], r['spike_s'], m, int(r['cut'] not in ('start', 'both')), int(not why), why, r['sure'], r['low_pitch'], 7.3 - r['low_pitch'], float(np.median(nu[max(m - 25, 0):max(m - 5, 1)])) if len(nu) > 10 else np.nan, r['low_at'], r['jump'], r['low_light'], mid, lo, ns, lo - mid, r['line'], float(t[8]) if t and t[8] not in ('', 'nan') else np.nan, t[7] if t else '', g('radio15'), g('infrared'), s[0] if s[1] in ('throws', 'range', 'none') else np.nan, c[0], t[2] if t else '', t[0] if t else '', c[1]])) | {'fold': r['fold']})
    M = lambda q, k: N['readers']()[q['fold']]['day'](q['pointing'], q[k]); a, b = center([M(q, 'start') for q in rows]), center([M(q, 'end') for q in rows])
    for q, x, y in zip(rows, a, b): q['start'], q['end'] = '%.6f' % x, '%.6f' % y
    rows.sort(key=lambda q: float(q['end'])); fm = lambda v: v if isinstance(v, str) else '' if isinstance(v, float) and not np.isfinite(v) else '%d' % v if isinstance(v, (int, np.integer)) else ('%.0f' if abs(v) >= 300 else '%.2f') % v
    with open(H + '/grs1915_fired.tsv', 'w') as o: o.write('# GRS 1915+105, every quiet stretch of 100 s or more in the RXTE pointings on disk, by grs1915_fired.py; start and end in MJD (TDB, Solar System center); light in counts/s per detector; pitch in turns a second; start_seen 0 = the length is at least\n# smax15: arXiv 1005.3304 table and figures; flare15, flareK (dereddened): own tops off the drawn curves of the papers in grs1915_curves.py; day_swing, class_kw, radio_words: astro-ph/0112044\n' + '\t'.join(HEAD) + '\n' + '\n'.join('\t'.join(fm(q[h]) for h in HEAD) for q in rows) + '\n')
    S = []
    for f, G in N['readers']().items():
        for o in G['OBS']:
            F = G['G']['light'](o)[0]; V = spans(np.isfinite(F)); x = center([G['day'](o, s) for v in V for s in v]).reshape(-1, 2) if V else []; n = sum(q['pointing'] == o and q['fired'] for q in rows); S += [(o, '%.6f' % p, '%.6f' % e, v[1] - v[0], n) for v, (p, e) in zip(V, x)] or [(o, '', '', 0, 0)]
    S.sort(key=lambda s: s[1]); open(H + '/grs1915_seen.tsv', 'w').write('# every unbroken stretch of seconds on the hole (holes of 2 s or less bridged) in the RXTE pointings on disk, pointings with no fired tick included; MJD, TDB, Solar System center\npointing\tstart\tstop\tseconds\tfired_ticks_in_the_pointing\n' + '\n'.join('\t'.join(map(str, s)) for s in S) + '\n')
    Fd = [q for q in rows if q['fired']]; print('%d pointings, %d unbroken stretches, %.0f s on the hole; %d pointings with no fired tick' % (len({s[0] for s in S}), len(S), sum(s[3] for s in S), len({s[0] for s in S if s[4] == 0}))); print('quiet stretches of 100 s or more: %d | FIRED %d on %d days | not counted as fired: %s' % (len(rows), len(Fd), len({int(float(q['end'])) for q in Fd}), ', '.join('%s %d' % (w, sum(q['why_not'] == w for q in rows)) for w in sorted({q['why_not'] for q in rows if q['why_not']}))))
    deep = [q for q in Fd if q['lowest_pitch'] < 5.5]; print('of the fired: sank under 5.5 a second %d on %d days, stayed above %d on %d days | start seen %d, length is at least %d | with a throw of their own measured: 15 GHz S_max %d, 15 GHz own top %d, infrared %d' % (len(deep), len({int(float(q['end'])) for q in deep}), len(Fd) - len(deep), len({int(float(q['end'])) for q in Fd if q not in deep}), sum(q['start_seen'] for q in Fd), sum(not q['start_seen'] for q in Fd), *(sum(np.isfinite(q[k]) for q in Fd) for k in ('smax15_mJy', 'flare15_mJy', 'flareK_mJy'))))
    print('\nTHE FIRED TICKS\n%-16s %-17s %-17s %7s %6s %6s %7s %6s %7s %7s %6s | %6s %6s %6s | %s' % ('pointing', 'start', 'end', 'length', 'lowest', 'under', 'release', 'jump', 'outside', 'rests on', 'fall', 'S_max', '15 GHz', 'infra', 'class'))
    for q in Fd: print('%-16s %-17s %-17s %6s%s %6.2f %6.2f %7.1f %6.2f %7.0f %7ds %6.0f | %6s %6s %6s | %s' % (q['pointing'], q['start'], q['end'], q['length_s'], ' ' if q['start_seen'] else '+', q['lowest_pitch'], q['under_7.3'], q['release_pitch'], q['closing_jump'], q['light_outside'], q['outside_rests_on_s'], q['fall_of_light'], *(('%.0f' % q[k] if np.isfinite(q[k]) else '') for k in ('smax15_mJy', 'flare15_mJy', 'flareK_mJy')), ' / '.join(x for x in (q['class_kw'], q['class_1005.3304']) if x)))
