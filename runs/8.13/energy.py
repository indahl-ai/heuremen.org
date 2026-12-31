# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

import numpy as np; from rhclock import *
K=np.array([53.4,66.7,93.3,184.6,511.]); G=[191,227,303,566,1487]
q=clock(ut(20,40,0),ut(21,29,0)); out=[]
S={0:1,1:.997,2:1.036,3:1.022,4:1.011,5:1.038,6:1.056,7:.972,8:1.055}
for i in range(9):
    s=np.bincount(q['ch'][q['idx']==i],minlength=8192).astype(float); pk=[]
    for g in G:
        c=int(g*S[i]); lo,hi=c-22,c+23; y=np.convolve(s,np.ones(5)/5,'same')[lo:hi]; x=np.arange(lo,hi); e=np.r_[0:8,len(x)-8:len(x)]; y=y-np.polyval(np.polyfit(x[e],y[e],1),x); m=int(np.argmax(y)); j=slice(max(m-4,0),m+5); w=np.maximum(y[j],0); pk.append((w*x[j]).sum()/w.sum())
    p=np.polyfit(pk,K,1); out.append(p); print('front',i,'lines at',np.round(pk,1),'keV per channel %.4f zero %.1f'%tuple(p),'misses keV',np.round(np.polyval(p,pk)-K,1),'25 to 100 keV = channels %d to %d'%((25-p[1])/p[0],(100-p[1])/p[0]))
np.save('energy.npy',np.array(out))
