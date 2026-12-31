# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import re, sys, pymupdf
def pts(page, color, least=0):
    for g in page.get_drawings():
        c = g.get('color')
        if c and tuple(round(v, 1) for v in c) == color and (g.get('width') or 0) < .3 and len(g['items']) > least:
            for it in g['items']:
                if it[0] == 'l': yield it[1]; yield it[2]
def show(name, P, X, Y):
    q = [(X(p.x), Y(p.y)) for p in P]
    for a, b, w in ((25000, 63000, 'locked'), (112000, 200000, 'locked'), (218000, 247000, 'locked'), (75000, 95000, 'drifting apart'), (252000, 262000, 'just after the other clock stopped'), (262000, 390000, 'other clock stopped')):
        v = sorted(y for x, y in q if a <= x <= b)
        if v: print('%s, periods %d to %d, %s: %.4f to %.4f s, swing %.2f ms, middle nine tenths %.3f ms (about %d millionths of a second), %d points' % (name, a, b, w, v[0], v[-1], 1e3*(v[-1]-v[0]), 1e3*(v[int(.95*len(v))]-v[int(.05*len(v))]), round(1e5*(v[int(.95*len(v))]-v[int(.05*len(v))]))*10, len(v)))
d = pymupdf.open(sys.argv[1]); e = pymupdf.open(sys.argv[2])
red = (1.0, 0.0, 0.0)

for n, c in (('published clock 1', red), ('published clock 2', (0.0, 0.0, 0.0))):
    show(n, [p for p in pts(d[9], c, 1000) if p.y < 122], lambda x: (x-185.1)/(381.0-185.1)*3e5, lambda y: 1.430-(y-48.55)/(183.05-48.55)*.010)

for n, c in (('preprint clock 1', red), ('preprint black line (clock 2, drawn on past the stop)', (0.0, 0.0, 0.0))):
  show(n, [p for p in pts(e[4], c) if 372.2 < p.x < 541.6 and 68.6 < p.y < 184], lambda x: (x-372.0)/(541.7-372.0)*4e5, lambda y: 1.430-(y-67.9)/38.8*.005)
for nm, doc in (('doi 10.1038/srep11548', d), ('arXiv:1410.7926', e)):
    for i, pg in enumerate(doc, 1):
        t = re.sub(r'\s+', ' ', re.sub(r'-\s*\n', '', pg.get_text()))
        for m in re.finditer(r'vary in an interval in excess of 10 ms|At instant t = 148000 ?T approximately clock #2 is stopped|After running for around 250000 periods, clock #?2 is stopped|within an interval of about 1 ms|period of the remaining working clock becomes stable within about [^,]*,|clocks strongly disturb one another|absence of coupling for other materials tried \(MDF and .{1,3}berglass\)', t): print('%s page %d: "%s"' % (nm, i, m.group(0)))
