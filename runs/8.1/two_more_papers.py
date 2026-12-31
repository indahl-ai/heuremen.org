# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import re, sys, pymupdf
for n, (a, p, q) in enumerate(((1, 5, r'The level of enhancement is .{0,60}a factor of . 5'), (1, 5, r'based on the extrapolation of the X-ray data on the rise'), (1, 3, r'base levels of H = 16.25 from the data on the hard state rise and H = 16.0 from the hard state decline data'), (2, 5, r'XTEJ1550-564, 2000 51674.0.0.6'))):
    u = re.sub(r'\s+', ' ', pymupdf.open(sys.argv[a])[p - 1].get_text()); m = re.search(q, u); print('arXiv:%s page %d: "%s"' % (('0705.3594', '1310.5482')[a - 1], p, m.group(0) if m else 'NOT FOUND ' + q))
v = {}
for l in open(sys.argv[3]):
    m = re.match(r'\s+(386\.59|391\.30)\s+([\d.]+) \(([\d.]+)\)\s+([\d.]+) \(([\d.]+)\)\s+([\d.]+)', l)
    if m: v[m.group(1)] = [float(x) for x in m.groups()[1:]]
a, b = v['386.59'], v['391.30']
print('Swift J1727.8-1613, NICER, 17 March (MJD 60386.59) to 22 March 2024 (MJD 60391.30), counts per s per 1,000 cm2: 6 to 10 keV %.1f to %.1f, up %.1f times; 3 to 10 keV %.1f to %.1f, up %.1f times; 1 to 3 keV %.0f to %.0f, down' % (a[2], b[2], b[2] / a[2], a[0], b[0], b[0] / a[0], a[4], b[4]))
