# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import sys, math, pymupdf
page = pymupdf.open(sys.argv[1])[18]
black, purple = (.09, .20, .22), (.46, .44, .70)
near = lambda c, k: c and all(abs(a - b) < .02 for a, b in zip(c, k))
box = pymupdf.Rect(300, 290, 575, 410)
D = [d for d in page.get_drawings() if box.contains(d['rect'])]
ty = sorted({round(d['rect'].y0, 2) for d in D if d['rect'].height < .1 and 2.4 < d['rect'].width < 2.6})
tx = sorted({round(d['rect'].x0, 2) for d in D if d['rect'].width < .1 and 2.5 < d['rect'].height < 2.54 and near(d.get('color'), black)})
print('ticks: 0, -0.2, -0.4 and -0.6 radians at', ty, '; 1, 2 and 3 microseconds at', tx)
time = lambda x: 1 + 2 * (x - tx[0]) / (tx[-1] - tx[0])
deg = lambda y: math.degrees(-.6 * (y - ty[0]) / (ty[-1] - ty[0]))
bar = [(d['rect'], d['color']) for d in D if d['rect'].width < .1 and 1.5 < d['rect'].height < 3 and d.get('color')]
def lines(c):
    out = {}
    for d in D:
        it = [i for i in d['items'] if i[0] == 'l']
        if near(d.get('color'), c) and len(it) == 2 and len(d['items']) == 2 and d['rect'].width > 100:
            pts = [it[0][1], it[0][2], it[1][2]]; key = 'short' if pts[0].x < 400 else 'long'
            half = [min((abs((r.y0 + r.y1) / 2 - p.y), r.height / 2) for r, k in bar if near(k, c) and abs(r.x0 - p.x) < .2)[1] for p in pts]
            out[key] = [(time(p.x), deg(p.y), deg(ty[0] + h)) for p, h in zip(pts, half)]
    return out
w, p = lines(black), lines(purple); up = n = 0
print('arXiv:2610.23840, figure 18b, page 19: turn in degrees, average of four neighbors')
for key, name in (('long', 'long readout, 1.94 microseconds'), ('short', 'short readout, 1.14 microseconds')):
    g = [a[1] - b[1] for a, b in zip(w[key], p[key])]; h = [math.hypot(a[2], b[2]) for a, b in zip(w[key], p[key])]
    for a, b, x in zip(w[key], p[key], g): print('  %s, at %.2f: wait %.2f, pulse %.2f, the pulse adds %.2f' % (name, a[0], a[1], b[1], x))
    m = sum(g) / 3; H = math.sqrt(sum(x * x for x in h)) / 3; s = (w[key][0][1] - w[key][2][1]) / (w[key][2][0] - w[key][0][0])
    print('  %s: %.1f degrees added on average (%.2f; 95%% range %.2f to %.2f)' % (name, m, m, m - H, m + H))
    print('    a pulse running %.2f microseconds longer than stated would look the same' % (m / s)); up += sum(x > 0 for x in g); n += 3
print('the pulse adds turn at %d of %d points' % (up, n))
print('no pulse, pages 4 and 18: 0.119 with the qubit in 0 and 0.199 with it in 1, a gap of 0.079 radians a microsecond, or %.1f degrees (%.1f to %.1f)' % tuple(math.degrees(x) for x in (.079, .071, .087)))
