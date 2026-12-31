# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import re, sys, pymupdf
d = pymupdf.open(sys.argv[1]); T = [re.sub(r'\s+', ' ', re.sub(r'-\s*\n', '', p.get_text())) for p in d]
for p, q in ((6, r'represented in our selected sample by observation 40401-01-27-00'), (6, r'The energies of the emission and absorption line are .{1,3}xed at 6\.4 keV and 6\.9 keV respectively'), (6, r'The equivalent width \(EW\) of the absorption line is .33 eV'), (6, r'we cannot rule out the possibility that this feature is inherent to the PCU 2 detector'), (7, r'The .{1,3}rst Gaussian component represents the broad Fe K emission line due to re.{1,3}ection')):
    m = re.search(q, T[p - 1]); print('arXiv:2002.11873 page %d: "%s"' % (p, m.group(0) if m else 'NOT FOUND'))
