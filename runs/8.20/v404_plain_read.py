# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import sys
import pypdf
import numpy as np
pdf = sys.argv[1] if len(sys.argv) > 1 else '1811.06391.pdf'
page = pypdf.PdfReader(pdf).pages[11]
text = page['/Resources']['/XObject']['/Im9'].get_object().get_data().decode('latin1')
paths, cur, color = [], [], None
for line in text.split('\n'):
    a = line.split()
    if not a: continue
    if a[-1] == 'm': cur = [(float(a[0]), float(a[1]))]
    elif a[-1] == 'l': cur.append((float(a[0]), float(a[1])))
    elif a[-1] in ('S', 's'): paths.append((color, cur)); cur = []
    elif a[-1] == 'RG': color = line
def panel(first, y0, y1, scale):
    ""
    H, V = [], []
    for c, p in paths[first:]:
        if c != '0 0 0 RG' or len(p) != 2: continue
        (a, b), (e, f) = p; lo, hi = min(b, f), max(b, f)
        if b == f and 30 < abs(e-a) < 140 and y0 < b < y1 and min(a, e) > 600 and max(a, e) < 4790: H.append((min(a, e), max(a, e), b))
        if a == e and lo >= y0-1 and hi < y1 and hi-lo > 10 and 600 < a < 4790: V.append((a, lo, hi))
    out = []
    for v in V:
        h = [q for q in H if q[0] <= v[0] <= q[1]]
        out.append((round(X(v[0]), 3), round((h[0][2]-y0)*scale, 2) if h else None, round((v[2]-y0)*scale, 2)))
    return sorted(set(out), key=lambda r: r[0]), H
X = lambda x: 2+(50+(x-1169)/16.36)/24
high, _ = panel(325, 1519, 2241, 10/(1876-1519))
low, bins = panel(0, 2719, 3440, 5/(3275-2719))
keep = lambda r, top: r[2] < top and not (r[1] is not None and r[2] <= r[1]+.01)
rows = [[t, v, hi, 'drawn' if v is not None else 'top only'] for t, v, hi in high if keep((t, v, hi), 20)]
days = [r[0] for r in rows]

for t in sorted(set([r[0] for r in low if keep(r, 6.2)]+[(X(a)+X(b))/2 for a, b, _ in bins])):
    if abs((t-2)*24/10-round((t-2)*24/10)) < .004: continue
    if min(abs(t-q) for q in days) > .06: rows.append([t, None, 0, 'nothing']); days.append(t)
rows.sort(key=lambda r: r[0]); err = np.median([r[2]-r[1] for r in rows if r[1] is not None])
print('middle error %.2f' % err)
print('  day  height  error  how it was drawn')
for t, v, hi, kind in rows:
    est = v if v is not None else hi-err
    print('%6.2f %6.2f %6s  %s' % (t, est, '%.2f' % (hi-v) if v is not None else '-', kind))
