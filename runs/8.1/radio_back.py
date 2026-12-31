# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import re, sys, pymupdf
Q = [('arXiv:astro-ph/0409092', ['After MJD 52447, the source was radio quiet until MJD 52487', 'are 3.0 mJy and 3.2 mJy respectively', r'detected the source at 5.2 .{1,3} 0.9 mJy', 'did not detect the source with an upper limit of 2.4 mJy', r'on MJD 52445 at 3.18.{1,3}0.19 mJy \(4.80 GHz\)', r'on MJD 52490 at 4.00.{1,3}0.05 mJy \(4.80 GHz\)', 'On MJD 52450, MJD 52451, and MJD 52453, during the TD state, the source was radio quiet with upper limits ranging between 0.2 and 3.0 mJy', 'From the beginning of our observations .MJD 52464. to MJD 52487, there was only one radio observation that resulted in no de.{0,2}tection']),
     ('arXiv:1310.5482', ['Earlier radio detections exist even at the time of the TT with negative spectral indices', 'There are detections of this source with the VLA in radio even before the TT, yet the radio spectra are clearly optically thin', '.{420}outflow which is not collimated enough to produce a flat to inverted radio spectrum', '2008: There are detections.{700}'])]
n = 0
for f, (name, qs) in zip(sys.argv[1:], Q):
    d = pymupdf.open(f); T = [re.sub(r'\s+', ' ', p.get_text().replace('\ufb01', 'fi').replace('\ufb02', 'fl').replace('\u2212', '-')) for p in d]; T = [re.sub(r'(\w)- (\w)', r'\1\2', t) for t in T]
    for q in qs:
        h = [(i + 1, m.group(0)) for i, t in enumerate(T) for m in re.finditer(q, t)]
        n += bool(h); print('%s page %s: "%s"' % (name, h[0][0] if h else '?', h[0][1] if h else 'NOT FOUND ' + q))
print('quotes found', n)
import datetime
for m in (52445, 52450, 52453, 52464, 52480, 52487, 52490, 52496): print('MJD', m, 'is', (datetime.date(1858, 11, 17) + datetime.timedelta(m)).strftime('%d %B %Y'))
print('last clear look with nothing to first seen again, 52453 to 52487:', 52487 - 52453, 'days; first unseen to seen again, 52450 to 52487:', 52487 - 52450, 'days')
