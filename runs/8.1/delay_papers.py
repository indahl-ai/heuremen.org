# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import re, sys, pymupdf
Q = [(0, 'arXiv:2309.00200', r'finding a radio lag of 8\.06\+0\.88 .0\.56 days'), (0, 'arXiv:2309.00200', r'soft-to-hard state transition and decaying hard state periods \(MJD 58380.58412\)'), (0, 'arXiv:2309.00200', r'The radio emission at 15\.5 GHz measured by AMI-LA'),
     (1, 'arXiv:2406.15994', r'taking the radio lag of .8 days into account\. It turns out that the slope is . = 0\.80, with Spearman rank correlation coefficients of .0\.98'), (1, 'arXiv:2406.15994', r'centroid delay of .{1,12} = .1\.02\+0\.76 .0\.87 days'), (1, 'arXiv:2406.15994', r'there is most likely no daily delay between the X-ray Comptonization and the radio emission, i\.e\., nearly simultaneous'),
     (1, 'arXiv:2406.15994', r'relatively sparse sampling of the radio measurements'), (2, 'arXiv:2605.19473', r'centroid delay is .{1,12} = 7\.43\+1\.51 .1\.52 days'),
     (3, 'arXiv:2507.00578', r'25\.32\+1\.65 .1\.06'), (3, 'arXiv:2507.00578', r'20\.20\+3\.46 .1\.75'), (3, 'arXiv:2507.00578', r'17\.86\+1\.44 .2\.69'), (3, 'arXiv:2507.00578', r'highlighting the critical role of viscous heating in the accretion disk in generating OIR luminosity'), (3, 'arXiv:2507.00578', r'exhibited two flares roughly 80 days apart, yet only a single OIR flare was detected'),
     (3, 'arXiv:2507.00578', r'illustrative example is shown in Figure 7c for MJD 55608'), (3, 'arXiv:2507.00578', r'the disk could account for 92% of the flux in the H band \(with 8% from the jet\)'), (3, 'arXiv:2507.00578', r'we cannot constrain the contributions from the jet')]
T = [[re.sub(r'\s+', ' ', p.get_text()) for p in pymupdf.open(f)] for f in sys.argv[1:5]]
for k, n, q in Q:
    h = [(i + 1, m.group(0)) for i, u in enumerate(T[k]) for m in re.finditer(q, u)]
    print('%s page %s: "%s"' % (n, *(h[0] if h else ('?', 'NOT FOUND ' + q))))
print('as ranges, the middle less and plus the printed errors:')
for n, a, u, l in (('MAXI J1820+070 radio', 8.06, .88, .56), ('GX 339-4 2011 radio', 7.43, 1.51, 1.52), ('MAXI J1348-630 radio', -1.02, .76, .87), ('GX 339-4 2003 near-infrared', 25.32, 1.65, 1.06), ('GX 339-4 2005 near-infrared', 20.20, 3.46, 1.75), ('GX 339-4 2011 near-infrared', 17.86, 1.44, 2.69)): print('  %s: %.2f days, %.2f to %.2f; to one place %.1f, %.1f to %.1f' % (n, a, a - l, a + u, a, a - l + 1e-9, a + u + 1e-9))
print('MJD 55608 is day %d after our 2011 return starts (MJD 55594); that gap is 18.5 days long' % (55608 - 55594))
