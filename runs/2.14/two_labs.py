# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import re, sys, statistics as st, pymupdf
s, d = pymupdf.open(sys.argv[1]), pymupdf.open(sys.argv[2])
print('Sydney silicon, arXiv:2512.12648, page 3:'); t = re.sub(r'\s+', ' ', s[2].get_text()).replace('- ', '')
print('   "%s"' % re.search(r'the coherence time of D1 during readout matches.{0,40}', t).group(0))
p = s[1]; G = p.get_drawings()
def near(c, k): return c and len(c) == 3 and all(abs(a - b) < .02 for a, b in zip(c, k))
fr = [g['rect'] for g in G if abs(g['rect'].width - 175.9) < .2 and g['rect'].height < .1 and near(g.get('color'), (0, 0, 0))]
x0 = fr[0].x0; ys = sorted(r.y0 for r in fr); top, bot = ys[0], ys[-1]
gx = sorted({round(g['rect'].x0, 2) for g in G if near(g.get('color'), (.69,) * 3) and g['rect'].width < .1 and abs(g['rect'].height - 108.5) < .2})
print('  figure 1(d): plot top %.1f bottom %.1f, grid lines for 0 to 50 microseconds at' % (top, bot), gx)
X = lambda x: (x - gx[0]) / (gx[-1] - gx[0]) * 50; Y = lambda y: (bot - y) / (bot - top)
W = []
for g in G:
    if near(g.get('color'), (.5,) * 3) and g['rect'].x0 > x0 - 1 and g['rect'].y0 > top - 1 and g['rect'].width > 100:
        for it in g['items']:
            for q in it[1:]:
                if hasattr(q, 'x'): W.append((X(q.x), Y(q.y)))
W = sorted(set(W)); print('  points on the drawn wait curve:', len(W))
def wait(t):
    a = [q for q in W if q[0] <= t + 1e-6]; b = [q for q in W if q[0] > t]
    if not a or not b: return float('nan')
    a, b = a[-1], b[0]; return a[1] + (b[1] - a[1]) * (t - a[0]) / (b[0] - a[0])
for n, k in (('turn left in', (.12, .56, 1)), ('turn corrected after', (0, .81, .82)), ('echoed', (0, 0, .8))):
    q = sorted((X((g['rect'].x0 + g['rect'].x1) / 2), Y((g['rect'].y0 + g['rect'].y1) / 2)) for g in G if near(g.get('fill'), k) and abs(g['rect'].width - 1.7) < .1 and abs(g['rect'].height - 1.7) < .1)
    q = [v for v in q if v[0] > 4 or v[1] > .5]
    print('  ' + n + ', time: readout / wait: ' + ', '.join('%.0f: %.2f / %.2f' % (a, b, wait(a)) for a, b in q))
print('IBM peekskill, arXiv:2207.04836, pages 27 and 28: 1 minus twice the printed error, readouts over waits, to the ninth power')
R = []
for pg in (26, 27):
    t = re.sub(r'\s+', ' ', d[pg].get_text()); blocks = [b for b in re.split(r'(?=A\d+ \d)', t)[1:]]
    for i in range(0, len(blocks), 3):
        f = lambda b: {m[0]: (float(m[1]), float(m[2])) for m in re.findall(r'C(\d+) (\d\.\de[+-]\d+)\((\d\.\de[+-]\d+)\)', b)}
        r, w = f(blocks[i]), f(blocks[i + 1]); who = re.match(r'A(\d+)', blocks[i]).group(1)
        for c in r: R.append((((1 - 2 * r[c][0]) / (1 - 2 * w[c][0])) ** 9, who, c, r[c][0], w[c][0], (r[c][0] - w[c][0]) / (r[c][1] ** 2 + w[c][1] ** 2) ** .5))
for k, a, c, r, w, z in sorted(R): print('  Q%s beside a read Q%s: %.3f   errors %.4f and %.4f   gap %.1f times its own printed error' % (c, a, k, r, w, z))
n = [q[0] for q in R]; print('  %d pairs, %d within 5%%, middle %.3f, %d below 1, %d above' % (len(n), sum(abs(q - 1) <= .05 for q in n), st.median(n), sum(q < 1 - 1e-9 for q in n), sum(q > 1 + 1e-9 for q in n)))
print('  %d the same; %d pairs lose by more than 2 printed errors, %d gain by that much' % (sum(abs(q - 1) <= 1e-9 for q in n), sum(q[5] > 2 for q in R), sum(q[5] < -2 for q in R)))
t = re.sub(r'\s+', ' ', ' '.join(d[i].get_text() for i in (7, 8)))
print('  page 8: "%s"' % re.search(r'Most control qubits showed.{0,60}', t).group(0))
