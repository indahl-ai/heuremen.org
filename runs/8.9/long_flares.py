# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import re, sys, pymupdf
d = pymupdf.open(sys.argv[1]); T = [re.sub(r'\s+', ' ', re.sub(r'-\s*\n', '', p.get_text())) for p in d]
for p, q in ((2, r'we de.{1,3}ne a radio .{1,3}are as occasions when the .{1,3}ux density stayed above 0\.1 Jy at 2\.25 GHz for more than half a day\. We .{1,3}nd a total number of 46 such radio .{1,3}ares in the time range 1996 November 22 to 2000 February 5'), (3, r'Out of these 46 radio .{1,3}ares, X-ray data is available for 10 .{1,3}ares\. The X-ray light curve during 4 .{1,3}ares are of type θ \(3\) and β \(1\), during 5 radio .{1,3}ares, the light curves are of χ type'), (3, r'From the structure of the light curve, it appears to be of class θ'), (3, r'the RXTE/PCA observations are found to be towards the end of the radio .{1,3}are except for one event'), (4, r'it is veri.{1,3}ed that radio .{1,3}ares occur mainly in β and θ classes of X-ray states')):
    m = re.findall(q, T[p - 1])
    for x in m[-2:] or ['NOT FOUND']: print('arXiv:astro-ph/0008433 page %d: "%s"' % (p, x.strip()))
