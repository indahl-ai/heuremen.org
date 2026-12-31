# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import re, sys, collections, statistics as st, pymupdf
d = pymupdf.open(sys.argv[1])
def show(n, pats):
    t = re.sub(r'\s+', ' ', d[n - 1].get_text()).replace('- ', '')
    print('Sydney, arXiv:2504.07258, page %d:' % n)
    for p in pats: print('   "%s"' % re.search(p, t).group(0))
show(11, (r'both the measurement qubits and the spectator qubits are experiencing ‘relaxation’ error during the course of the mid-circuit measurements, not as a result of the measurements per se, but rather simply as a result of the length of time of the measurement', r'The small amount of cross-?talk that occurs is consistent.{0,200}?classical measurement errors'))
show(12, (r'The fidelity loss occurs when the qubit relaxes during the measurement of the other qubits', r'The same effect occurs if we use delays instead of measurements', r'instead of mid-circuit measurement we just introduce a delay of the same amount of time required for a mid-circuit measurement'))
p = d[11]; dots = []; boxes = []
for g in p.get_drawings():
    r = g['rect']; f = g.get('fill')
    if f and f[0] > .9 and f[1] < .1 and f[2] < .1 and r.width < 6 and r.height < 6: dots.append(((r.x0 + r.x1) / 2, (r.y0 + r.y1) / 2))

frames = set()
for g in p.get_drawings():
    r = g['rect']
    if 70 < r.width < 160 and 60 < r.height < 100 and r.y1 < 215: frames.add((round(r.x0, 1), round(r.y0, 1), round(r.x1, 1), round(r.y1, 1)))
    for it in g['items']:
        if it[0] == 'l' and abs(it[1].x - it[2].x) < .1 and 50 < abs(it[1].y - it[2].y) < 100: frames.add(('side', round(it[1].x, 1), round(min(it[1].y, it[2].y), 1), round(max(it[1].y, it[2].y), 1)))
sides = sorted({f[1:] for f in frames if f[0] == 'side' and f[3] < 215})
print('red dots', len(dots), ' plot sides (x, top, bottom)', sides)
if len(sides) == 6:
    for name, a, b in (('readouts', sides[0], sides[1]), ('again', sides[2], sides[3]), ('waits', sides[4], sides[5])):
        c = collections.defaultdict(list)
        for x, y in dots:
            if a[0] < x < b[0] and a[1] - 1 < y < a[2] + 1: c[round(x)].append((a[2] - y) / (a[2] - a[1]))
        for (x, v), n in zip(sorted(c.items()), (1, 2, 4, 8, 15, 20)): print('  qubit 98, %-8s after %2d: %d dots, middle one %.2f still up, from %.2f to %.2f' % (name, n, len(v), st.median(v), min(v), max(v)))
