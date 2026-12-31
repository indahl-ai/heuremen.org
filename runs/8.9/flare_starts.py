# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import re, sys, pymupdf
d = pymupdf.open(sys.argv[1]); T = [re.sub(r'\s+', ' ', re.sub(r'-\s*\n', '', p.get_text())) for p in d]
for q in (r'Whenever there is a pointed X-ray observation during the onset of a superluminal radio .{1,3}are \(3 out of 7 cases\), the light curve shows soft dips', r'The .{1,3}rst three pointed observations on July 16 \(when the radio .{1,3}are is already on\)', r'all the 20 available RXTE pointed observations of GRS 1915\+105 from 2001 June 30 to 2001 July 16', r'July 1[16] \d\d:\d\d:\d\d \d\.\d+', r'the disturbance in X-rays has already occurred before the .{1,3}rst observation on July 16', r'these two distributions are di.{1,3}erent with 99\.99.{1,12}con.{1,3}dence', r'Both the available observations close to but after the onset of the radio .{1,3}are shows dipping behavior', r'panels E, G and I, do not follow the fast rise and exponential decay', r'RXTE-PCA observation of the GRS 1915\+105 on 2001 July 16 \(ObsId: 60702-01-01-03\)\. Panel A and B shows', r'Absence of QPO during the dips', r'Such residuals, though with a low amplitude, are also seen in the Crab spectra obtained with PCA\. It is not clear what fraction of the residuals is really due to the source and what fraction is due to an instrumental artifact'):
    n = 0
    for p, t in enumerate(T, 1):
        for m in re.finditer(q, t): print('arXiv:astro-ph/0308096 page %d: "%s"' % (p, m.group(0))); n += 1
    if not n: print('NOT FOUND', q[:50])
