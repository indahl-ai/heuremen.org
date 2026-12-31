# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import re, sys, datetime, numpy as np, pymupdf
P = pymupdf.open(sys.argv[1]); L = [l.strip() for l in P[2].get_text().split('\n')]; day = lambda t: (datetime.date(1858, 11, 17) + datetime.timedelta(int(t))).strftime('%-d %B')
st = [i for i, l in enumerate(L) if re.fullmatch(r'57\d{3}\.\d\d', l) and i + 1 < len(L) and re.match(r'<?\d?\.?\d+\.\d+\+', L[i + 1] + '')] ; N = []
for i, a in enumerate(st):
    b = L[a:(st[i + 1] if i + 1 < len(st) else a + 24)]; x = [(m, j) for j, q in enumerate(b) for m in [re.match(r'([\d.]+)\+([\d.]+)', q)] if m]
    f = next((float(m.group(1)) * 10 ** -int(re.search(r'10.(\d+)', b[j + 1]).group(1)) for m, j in x if j + 1 < len(b) and '× 10' in b[j + 1]), None)
    s = next((q for q in b if q.startswith(('Hard', 'Soft', 'Inter', 'Quie'))), '?'); N.append((float(b[0]), float(x[0][0].group(1)), float(x[1][0].group(1)), f, s))
for n in N: print('MJD %.2f %-12s 5 GHz %.2f 7 GHz %.2f mJy, X-ray %s, %s' % (n[0], day(n[0]), n[1], n[2], '%.2e' % n[3] if n[3] else 'none', n[4]))
up = sorted((n[3], n[1], n[2]) for n in N if 57222 <= n[0] <= 57243 and n[4] == 'Hard' and n[3]); X = np.log10([u[0] for u in up])
print('way up: %d nights, X-ray %.2e to %.2e' % (len(up), up[0][0], up[-1][0]))
for nm, lo, hi in (('first return', 57209, 57219), ('second return', 57273, 57285)):
    for n in N:
        if lo <= n[0] <= hi and n[4] == 'Hard' and n[3]:
            x = np.log10(n[3]); ok = X[0] <= x <= X[-1]; g = [10 ** np.interp(x, X, np.log10([u[k] for u in up])) for k in (1, 2)]; near = 10 ** np.abs(X - x).min()
            print('%s, %s: ' % (nm, day(n[0])) + ('5 GHz %.2f, 7 GHz %.2f of the way up; nearest way-up night off by %.2f times in X-ray' % (n[1] / g[0], n[2] / g[1], near) if ok else 'outside the climb in X-ray (%.2e)' % n[3]))
for p, q in ((8, r'there is no clear difference in the RX correlation among these two phases'),): m = re.search(q, re.sub(r'\s+', ' ', P[p - 1].get_text())); print('page %d: "%s"' % (p, m.group(0) if m else 'NOT FOUND'))
