# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import re, sys, pymupdf
pr, ch, us, mi = (pymupdf.open(a) for a in sys.argv[1:5])
def say(d, name, n, pats):
    t = re.sub(r'\s+', ' ', d[n - 1].get_text()).replace('- ', '')
    print('%s, page %d:' % (name, n))
    for p in pats:
        m = re.search(p, t); print('   "%s"' % (m.group(0) if m else 'NOT FOUND ' + p))
def dots(page, col, w, h):
    out = []
    for g in page.get_drawings():
        c = g.get('fill') or g.get('color'); r = g['rect']
        if c and all(abs(a - b) < .02 for a, b in zip(c, col)) and abs(r.width - w) < .15 and abs(r.height - h) < .15: out.append(((r.x0 + r.x1) / 2, (r.y0 + r.y1) / 2))
    return out
def words(page, box): return [(round((w[0] + w[2]) / 2, 1), round((w[1] + w[3]) / 2, 1), w[4]) for w in page.get_text('words') if box[0] < w[0] < box[2] and box[1] < w[1] < box[3]]
P = 'Princeton, arXiv:2610.34485'
say(pr, P, 2, (r'Excluding outliers.{0,190}', r'The piecewise linear fit yields.{0,120}', r'We have performed interleaved.{0,190}'))
say(pr, P, 12, (r'We have performed this piecewise.{0,420}',))
say(pr, P, 8, (r'1 1 53.{0,40}', r'3 1 74.{0,20}', r'5 3 91.{0,20}', r'6 4 91.{0,20}'))
say(pr, P, 3, (r'The most likely candidate.{0,60}',))
C = 'Chalmers, arXiv:1901.04417'
say(ch, C, 1, (r'we find the mean parameters.{0,40}|we ﬁnd the mean parameters.{0,40}',)); say(ch, C, 7, (r'the qubit’s T ∗ 2 is mainly limited by T1',))
print('   our sum: 95 / (2 x 49) = %.2f of the timing loss is energy loss' % (95 / 98))
U = 'Southern California on IBM processors, arXiv:2108.04530'
say(us, U, 3, (r'We explain below how these arise.{0,90}', r'which is also the bare frequency of the main qubit'))
say(us, U, 2, (r'All spectator qubits were initialized in the same state', r'These effects disappear.{0,120}|These eﬀects disappear.{0,120}', r'Each circuit was repeated 8192 times'))
pg = us[1]

for plot, top, bot, x0, x1, lo, hi in (('Ourense', 55.9, 185.2, 92.4, 305.1, 50, 186), ('Yorktown', 192.3, 309.9, 92.2, 305.4, 189, 310)):
    for name, col in (('neighbors in 0', (.66, .33, .11)), ('neighbors in 1', (.83, .15, .15)), ('neighbors halfway', (.12, .46, .7))):
        a = sorted((((x - x0) / (x1 - x0) * 20, (bot - y) / (bot - top)) for s in (1.7, 2.5) for x, y in dots(pg, col, s, s) if lo < y < hi and x < x1 - 1))
        a = [q for q in a if q[0] > -.1 and abs(q[0] / .5689 - round(q[0] / .5689)) < .15]; print('  %s, %s: ' % (plot, name) + ' '.join('%.1f:%.2f' % q for q in a))

    for name, col, w in (('others flipped, from 0', (.17, .62, .17), 1.7), ('others flipped, from 1', (.92, .05, .85), 2.5), ('others flipped, from halfway', (0, 0, 0), 1.7)):
        a = sorted(((x - x0) / (x1 - x0) * 20, (bot - y) / (bot - top)) for x, y in dots(pg, col, w, w) if lo < y < hi and x < x1 - 1)
        a = [q for q in a if q[0] > -.1 and abs(q[0] / .5689 - round(q[0] / .5689)) < .15]; print('  %s, %s: ' % (plot, name) + ' '.join('%.1f:%.2f' % q for q in a))

for ref, name in ((0, 'Yorktown again, 7 July 2021'), (1, 'Lima, 30 June 2021')):
    im = sorted(us[8].get_images(full=True))[ref]; P6 = pymupdf.Pixmap(us, im[0]); n6 = P6.n; W6 = P6.width; raw = P6.samples
    px = lambda x, y: raw[(y * W6 + x) * n6:(y * W6 + x) * n6 + 3]
    near = lambda c, k: all(abs(a - b) < 14 for a, b in zip(c, k))
    y1, y0 = 26, 430
    for panel, left in (('plus', 178), ('minus', 922)):
        for arm, col in (('others in 0', (168, 84, 28)), ('others in 1', (212, 38, 38))):
            out = []
            for k in range(35):
                X = left + (k * .5689) * 688 / 20; ys = [y for y in range(20, 400) for x in range(int(round(X)) - 1, int(round(X)) + 2) if near(px(x, y), col)]
                if ys: ys.sort(); out.append('%.1f:%.2f' % (k * .5689, (y0 - ys[len(ys) // 2]) / (y0 - y1)))
            print('  %s, start %s, %s: ' % (name, panel, arm) + ' '.join(out))
M = 'MIT, arXiv:1912.04982'
say(mi, M, 7, (r'A coherent drive.{0,40}',)); say(mi, M, 8, (r'vanishes when the noise drive is.{0,14}', r'more photons enter and leave the common resonator, each one causing the qubits to simultaneously dephase'))
g = dots(mi[6], (0, .4, .21), 2.3, 1.2); print('  figure 4(f), link between the two qubits, %d dots' % len(g))

for n, top, bot in (('1.18', 282.1, 316.3), ('0.56', 325.6, 359.9), ('0.00', 369.2, 403.5)):
    a = sorted(((x - 409.8) / (508.4 - 409.8) * 10, ((top + bot) / 2 - y) / 12.23 * .2) for x, y in g if top < y < bot)
    hi = max(a, key=lambda q: q[1]); lo = min(a, key=lambda q: q[1]); r = (sum(q[1] ** 2 for q in a) / len(a)) ** .5
    print('  photons %s: %d dots, highest %.2f at %.1f us, lowest %.2f at %.1f us, typical size %.3f' % (n, len(a), hi[1], hi[0], lo[1], lo[0], r))
