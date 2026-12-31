# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import re, sys, pymupdf
a, b = pymupdf.open(sys.argv[1]), pymupdf.open(sys.argv[2])
p = a[4]; g = [x for x in p.get_drawings() if x['rect'].y1 < 260 and x['rect'].x1 < 300]
fr = [x['rect'] for x in g if 140 < x['rect'].height < 142]; top, low = min(r.y0 for r in fr), max(r.y1 for r in fr)
x0 = min(r.x0 for r in fr); lab = {w[4]: (w[0] + w[2]) / 2 for w in p.get_text('words') if re.fullmatch(r'58[2-6]00', w[4]) and 200 < w[1] < 260}
k = (lab['58600'] - lab['58200']) / 400
dots = sorted(((x['rect'].x0 + x['rect'].x1) / 2, (x['rect'].y0 + x['rect'].y1) / 2) for x in g if x.get('fill') == (0.0, 0.0, 0.0) and 1.8 < x['rect'].width < 2.8 and 1.8 < x['rect'].height < 2.8)
q = [(58200 + (x - lab['58200']) / k, 10 * (low - y) / (low - top)) for x, y in dots]
q = [r for r in q if not (r[1] > 8.5)]
print('arXiv:2501.03804, figure 4, page 5: %d black dots, the main oscillation' % len(q))
for s, e in ((58200, 58250), (58250, 58300), (58300, 58350), (58350, 58400), (58400, 58450), (58450, 58550), (58550, 58600), (58600, 58650)):
    v = [r for r in q if s <= r[0] < e]; print('  days %d to %d: %s' % (s, e, 'no dots' if not v else '%d dots, %.1f to %.1f a second' % (len(v), min(r[1] for r in v), max(r[1] for r in v))))
print('  first day %.0f, last day %.0f, slowest %.1f, fastest %.1f' % (q[0][0], q[-1][0], min(r[1] for r in q), max(r[1] for r in q)))
n = 0
for d, name in ((a, '2501.03804'), (b, '2510.10017')):
    for i, pg in enumerate(d):
        t = re.sub(r'\s+', ' ', pg.get_text())
        for w in (r'The flicker noise dominated the power spectrum, without un- ?ambiguous LFQPO features', r'From the end of April 2018 to the end of April 2019, the power spectra ex- ?hibited at least.{0,120}', r'dominated by Poisson noise since MJD 58621 \(May 18, 2019\)', r'QPOs with frequencies above 1 Hz are commonly detected during the decay phase \(panel b\) and occasionally during the obscured state', r'the QPOs around MJD 58600 have a significance of only .{0,3}2', r'rise from approximately 2 Hz to 6 Hz and then gradually decreases back to around 2 Hz', r'rising branch between MJD 58206 and 58230'):
            m = re.search(w.replace('fi', '(?:fi|ﬁ)'), t)
            if m: n += 1; print('arXiv:%s page %d: "%s"' % (name, i + 1, m.group(0)))
print('quotes found', n)
