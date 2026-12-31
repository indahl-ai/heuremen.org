# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
"""Finding 2.38, the same fit on two other reactor experiments. Where does the oscillation start?
Daya Bay sees the fast oscillation. KamLAND sees the slow one. The start is in radians; a full cycle is 6.28.
Data: Daya Bay, 3158 days, the files that come with arXiv:2211.14988. KamLAND, fourth release, arXiv:1009.4771.
The last row fits KamLAND and JUNO (arXiv:2609.37895) with one start.
Run: python other_reactors.py FOLDER_WITH_start_read.py"""
import sys, os
d = sys.argv[1]; p = os.path.join(d, 'start_read.py'); sys.argv = ['x', 'signs']
g = {'__file__': os.path.abspath(p), '__name__': 'x'}; exec(compile(open(p).read(), p, 'exec'), g)

bar = {'quick, Daya Bay': 4.16, 'slow, KamLAND': 3.86, 'slow, both': 3.67}
print(__doc__)
nj = g['J']['I'].nobs.astype(float) - g['J']['BG'].sum(0); nd = g['DD'].n - g['DD'].bg; nk = g['N']['SEEN'].astype(float)
for t, R in (('usual mass order', g['RN']), ('mass order turned over', g['RI'])):
    q = g['summ'](g['fits'](nj, nd, nk, R), bar)
    for k, n in (('quick, Daya Bay', 'Daya Bay, fast'), ('slow, KamLAND', 'KamLAND, slow'), ('slow, both', 'KamLAND + JUNO')):
        b, lo, hi, z = q[k][:4]
        print('%-24s %-15s start %.2f, 95%% range %.2f to %.2f; a start of zero fits worse by %.2f, and the mark for ruling it out is %.2f' % (t, n, b, lo, hi, z, bar[k]))
