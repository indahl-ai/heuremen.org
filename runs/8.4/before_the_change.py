# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import re, sys, pymupdf
T = [re.sub(r'\s+', ' ', re.sub(r'-\s*\n', '', g.get_text())) for g in pymupdf.open(sys.argv[1])]
for p, q in ((6, r'The maximum measured amplitudes range between .3 ms and .0\.2 ms'), (6, r'suddenly increases to .15.20 ms'), (6, r'already present when considering only the .50 ks preceding the transition itself'), (6, r'observed also right after the transition from the soft to the hard stat\w*'), (6, r'has the e.{1,3}ect of diluting the amplitude of soft lags'), (6, r'the measured values of lag amplitude are a factor of .3 longer than those reported in Kara et al\. \(2019\)'), (12, r'start deviating from the trend observed during most of the hard state about 4 days before'), (12, r'if the lags were dominated by the thermalisation timescale, the observed process would be highly non-linear \(incoherent')):
    m = re.search(q, T[p - 1]); print('arXiv:2102.07811 page %d: "%s"' % (p, m.group(0) if m else 'NOT FOUND'))
print('50 ks is 50,000 seconds, about 14 hours. Their data set is NICER observation 1200120197.')
