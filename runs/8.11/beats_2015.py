# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import re, sys, pymupdf
A, B = (pymupdf.open(p) for p in sys.argv[1:3])
def say(name, doc, page, pats):
    t = re.sub(r'\s+', ' ', doc[page - 1].get_text())
    for a, b in (('\ufb01', 'fi'), ('\ufb02', 'fl'), ('\ufb00', 'ff'), ('- ', '')): t = t.replace(a, b)
    print('%s, page %d:' % (name, page))
    for p in pats:
        m = re.search(p, t); print('   "%s"' % m.group(0) if m else '   NOT FOUND ' + p)
V, M = 'arXiv:1911.06332', 'arXiv:1807.09835'
say(V, A, 3, (r'the only epoch where there was exact simultaneity, the 17th of September',
  r'One X-ray PSD \(from the September 17th epoch\) also showed marginal evidence for a narrower feature at 0\.11 . 0\.01 Hz',
  r'its frequency on the 17th of September is consistent with the one of the simultaneous X-ray type-C QPO'))
say(V, A, 1, (r'during its 2015 outburst decay',))
print('%s, any page, words for a 2 to 1 tie: %s' % (V, [w for w in ('harmonic', 'half the', 'twice', 'bicoher', '2:1') if any(w in p.get_text() for p in A)] or 'none'))
pg = A[6]
lab = {w[4]: (w[1] + w[3]) / 2 for w in pg.get_text('words') if w[4] in ('1', '0.1') and w[0] < 260 and (w[0] < 183)}
day0, day35, ticks = 183.45, 464.62, []
top, low = lab['1'], lab['0.1']
print('%s, figure 3 on page 7, infrared beat (purple dots), day after 31 August 2015 and cycles per second:' % V)
for g in pg.get_drawings():
    c, r = g.get('fill'), g['rect']
    if c and abs(c[0] - .58) < .01 and c[1] == 0 and c[2] > .8:
        x, y = (r.x0 + r.x1) / 2, (r.y0 + r.y1) / 2
        v = 10 ** (-(y - top) / (low - top)); print('   day %4.1f   %.3f   (rounds to %.2f)' % ((x - day0) / (day35 - day0) * 35, v, v))
say(M, B, 8, (r'the model PSD does not exhibit an IR QPO', r'it is not at the right frequency, since the observed X-ray and IR QPOs are in harmonic ratio'))
say(M, B, 13, (r'Fig\. 9 also shows the IR PSD predicted by ishem for a precession frequency.{0,40}',
  r'the model IR QPO has an amplitude that is qualitatively consistent with the observations'))
say(M, B, 1, (r'can produce an IR LFQPO similar to that observed in GX 339-4',))
say(M, B, 3, (r'these QPOs were at half the frequency of the observed X-ray QPO', r'a weak sub-harmonic close to the IR and optical QPO frequency was also reported in the X-rays'))
say(M, B, 4, (r'The coherence below 0\.3 Hz is weak and has large uncertainties',))
