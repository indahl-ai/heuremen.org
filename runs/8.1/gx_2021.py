# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import csv, re, sys, datetime, numpy as np, pymupdf
sec, X, R, M = None, [], [], []
for l in open(sys.argv[1]):
    l = l.strip()
    if l.startswith('## '): sec = l[3:]
    if not l or l[0] == '#': continue
    c = next(csv.reader([l]))
    if sec == 'XRAY_DATA' and c[5].strip() and not c[8].strip(): X.append((float(c[1]), float(c[5]))); M.append((float(c[1]), c[9]))
    if sec == 'RADIO_DATA' and c[6].strip(): R.append((float(c[2]), float(c[6]), c[5]))
X.sort(); R.sort(); T, F = np.array(X).T; fx = lambda t: np.interp(t, T, np.log10(F)); up = sorted((fx(t), np.log10(f)) for t, f, s in R if 58664 <= t <= 58833 and s == 'HS'); a, b = np.array(up).T
print('way up in 2019: %d hard-state nights, X-ray %.1e to %.1e erg per s per cm2' % (len(up), 10 ** a[0], 10 ** a[-1]))
day = lambda t: (datetime.date(1858, 11, 17) + datetime.timedelta(int(t))).strftime('%-d %B %Y')
for d in (0, 8.7):
    print('home in 2021, radio over the way up at the same X-ray level' + (', X-rays read %.1f days earlier' % d if d else ''))
    for t, f, s in R:
        if 59476 <= t <= 59520: x = fx(t - d); print('  %s, MJD %.1f, %s, %.2f mJy: ' % (day(t), t, s, f) + ('%.2f' % (f / 10 ** np.interp(x, a, b)) if a[0] <= x <= a[-1] else 'outside the way up'))
P = pymupdf.open(sys.argv[2])
for p, q in ((11, r'We also omit the few data points in the IMS, as radio emission dur-'), (12, r'MJDs in the range 58956.59080 and 59496.59505'), (12, r'the core emission may again have been contaminated by ejecta components'), (33, r'Around MJD 59480, the source began to transition back to the HS via the IMS'), (33, r'accompanied by renewed core radio emission from the reactivated compact jet')): m = re.search(q, re.sub(r'\s+', ' ', P[p - 1].get_text())); print('arXiv:2605.14003 page %d: "%s"' % (p, m.group(0) if m else 'NOT FOUND'))
print('MJD 59496 to 59505 is %s to %s' % (day(59496), day(59505)))
print('4 October (MJD 59491.6) is in between (IMS), so by their cuts the first night left is 23 October, %d days after the hard state came back on 9 October (first hard X-ray visit MJD 59496.0)' % (59510.5 - 59496.0))
k = [m for m, q in sorted(M) if 59475 <= m <= 59520 and 'diskbb' in q]; print('last home X-ray fit with the disk glow in it: MJD %.1f, %s' % (k[-1], day(k[-1])))
print('turn begins MJD 59480, %s; radio dark on MJD 59484.5, %.1f days in; near its way-up level on MJD 59491.6, %.1f days in' % (day(59480), 59484.5 - 59480, 59491.6 - 59480))
