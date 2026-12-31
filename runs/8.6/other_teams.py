# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import re, sys, pymupdf
W = {'astro-ph/9904087': [(11, r'We have compared the relationship between QPO frequency and photon index as well \(not shown\), .{1,3}nding no apparent correlation between the two parameters')],
     '0910.4099': [(13, r'We also .{1,3}nd a tight positive correlation of QPO frequencies with the index \(see Fig\. 14\)'), (47, r'Photon index .{1,4} \(hard component\) plotted versus QPO centroid for the 1997 rise transition')],
     '1506.04859': [(5, r'GRS 1915\+105 was observed with NuSTAR on 2012 July 3'), (21, r'fundamental 1\.51 . 0\.01 .{1,30} 1\.84 . 0\.01'), (18, r'hardness \(9-25 keV/3-9 keV\) \(bottom\) of GRS 1915\+105')],
     '2502.14508': [(3, r'while the latter increases more or less monotonously, the break frequency of Lor4 in hard X-rays increases to form a sharp peak at around MJD 58260 and then decreases toward the start of the second interval of the outburst'), (5, r'break frequency of PDS of HE in 20-50 keV and LE in 1-10 keV')]}
for a in sys.argv[1:]:
    k, f = a.split('=', 1); d = pymupdf.open(f)
    for p, q in W[k]:
        t = re.sub(r'\s+', ' ', re.sub(r'-\s*\n', '', d[p - 1].get_text())); m = re.search(q, t); print('arXiv:%s page %d: "%s"' % (k, p, m.group(0) if m else 'NOT FOUND'))
print('MJD 58260 is 22 May 2018.')
