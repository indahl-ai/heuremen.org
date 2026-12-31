# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import sys, re, datetime, numpy as np, pymupdf
d = pymupdf.open(sys.argv[1]); p = pymupdf.Pixmap(d, d[3].get_images()[0][0]); A = np.frombuffer(p.samples, np.uint8).reshape(p.height, p.width, p.n)[:, :, :3].astype(int)
dark = A.sum(2) < 150; r = np.where(dark.mean(1) > .6)[0]; c = np.where(dark.mean(0) > .6)[0]; g = lambda v: [x.mean() for x in np.split(v, np.where(np.diff(v) > 5)[0] + 1)]; R, C = g(r), g(c); L, Z = C[0], C[-1]
mjd = lambda x: 58200 + (x - L) / (Z - L) * 230; name = lambda m: (datetime.date(1858, 11, 17) + datetime.timedelta(int(m))).strftime('%-d %B')
xray = lambda y: 10 ** (2 - (y - R[0]) / ((R[1] - R[0]) / 5))
def ticks():
    b = A[int(R[2]) + 40:int(R[3]) - 40, int(L) + 8:int(L) + 38].sum(2) < 200; y = np.where(b.mean(1) > .9)[0] + int(R[2]) + 40; return g(y)
t = ticks(); radio = lambda y: 10 ** (0 - (y - t[0]) / (t[1] - t[0]))
def marks(rgb, lo, hi, size):
    m = np.abs(A - np.array(rgb)).max(2) < 45; m[:int(lo)] = 0; m[int(hi):] = 0; out = []; seen = np.zeros_like(m)
    for y, x in zip(*np.where(m)):
        if seen[y, x]: continue
        st = [(y, x)]; seen[y, x] = 1; P = []
        while st:
            a, b = st.pop(); P.append((a, b))
            for i, j in ((a + 1, b), (a - 1, b), (a, b + 1), (a, b - 1)):
                if 0 <= i < m.shape[0] and 0 <= j < m.shape[1] and m[i, j] and not seen[i, j]: seen[i, j] = 1; st.append((i, j))
        P = np.array(P)
        if len(P) > 300: out.append(((P[:, 1].min() + P[:, 1].max()) / 2, P[:, 0].min(), P[:, 0].max(), P[:, 1].min(), P[:, 1].max()))
    return sorted(out)
print('frame', [round(v) for v in (L, Z)], [round(v) for v in R], 'radio ticks', [round(v) for v in t])
print('X-ray counts a second, first panel'); green = [(mjd(x), xray((a + b) / 2)) for x, a, b, _, _ in marks((45, 205, 0), R[0], R[1], 42)]; blue = [(mjd(x), xray((a + b) / 2)) for x, a, b, _, _ in marks((0, 150, 255), R[0], R[1], 54)]
for m, v in sorted(green + blue):
    if m < 58290: print('  %.1f %s: %.2f %s' % (m, name(m), v, 'soft' if (m, v) in blue else 'hard'))
print('radio at 9 GHz, mJy, third panel (a marker 54 wide; where two touch, each is read from its own outer edge)')
S = []
for x, a, b, l, h in marks((200, 0, 45), R[2] + 60, R[3], 54):
    if h - l < 47 or x < L + 300: continue
    if h - l > 60: S += [(l + 26.5, (b if x < 1700 else a) - (26.5 if x < 1700 else -26.5)), (h - 26.5, (a if x < 1700 else b) + (26.5 if x < 1700 else -26.5))]
    else: S.append((x, (a + b) / 2))
V = [(mjd(x), radio(y)) for x, y in sorted(S) if mjd(x) < 58290]
for m, v in V: print('  %.1f %s: %.2f' % (m, name(m), v))
top = sorted(V, key=lambda q: -q[1])[:2]; print('two brightest nights: ' + ', '.join('%s %.2f' % (name(m), v) for m, v in top))
w = A[int(R[0]) + 20:int(R[1]) - 20, int(L):int(Z)]; gray = ((np.abs(w - 128).max(2) < 40).mean(0) > .25); lines = [mjd(v + int(L)) for v in g(np.where(gray)[0])]; print('dotted lines, where the authors roughly put the turns: ' + ', '.join('MJD %.1f, %s' % (m, name(round(m))) for m in lines if m < 58290))
h = [q for q in V if q[0] < 58254][0]; print('X-rays %.2f on 14 May going up and %.2f on 12 June coming home; radio at 9 GHz %.2f going up. On 12 June the 5.5 and 9 GHz markers sit under the 17 GHz one' % (dict((name(m), v) for m, v in green)['14 May'], dict((name(m), v) for m, v in green)['12 June'], h[1]))
