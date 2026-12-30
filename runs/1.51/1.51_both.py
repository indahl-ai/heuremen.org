# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

import sys,os,numpy as np
H=os.path.expanduser('~/repo/arxiv_one_readout/length_run'); sys.argv=['x','--dir',H]; sys.path.insert(0,H); import analyze_len as A
rec,z=A.load('ibm_marrakesh'); E=np.array(rec['E']); keep=~np.isin(E,[111,119])
for L in('L1','L2'):
    p={m:(1-A.ev(rec,z,'efin',len(E),(0,1),arm='B',N=8,length=L,mode=m,basis='X'))/2 for m in'DM'}; d=p['D']-p['M']
    print(L,'all',len(E),'%.4f'%np.median(d),'| without q111 q119',keep.sum(),'%.4f'%np.median(d[keep]),'| q111 %.4f q119 %.4f'%tuple(d[~keep]),'| lost more than the wait',(d>0).sum(),'of',len(d))
