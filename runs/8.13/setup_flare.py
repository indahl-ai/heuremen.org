# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

import numpy as np; from rhclock import *
c=clock(ut(21,29,30),ut(21,37,0)); print('FLARE 21:29:30 to 21:37: packets',len(c['P']),'a roll-over out',(c['out']!=0).sum(),np.unique(c['out'],return_counts=True))
j=np.where(np.diff(c['F'])==1)[0][0]; r=c['z']-c['z0']-1024*c['out']; print('JOIN at',(c['P'][j+1]/U-ut(21,30,26)),'s after 21:30:26: offset 200 packets before',np.median(r[j-199:j+1]),'after',np.median(r[j+1:j+201]),'worst within 200',np.abs(r[j-199:j+201]).max(),'wait across it s',(c['P'][j+1]-c['P'][j])/U)
t=c['ut']/U-ut(21,30,26); fr=c['idx']<9
h,_=np.histogram(t[fr],np.arange(-2,3,.01)); b=h[:150].mean(); k=np.where(h>b*4+10)[0][:12]; print('front counts per .01 s before',b,'first jumps at',[(round(-2+.01*i,2),int(h[i])) for i in k])
np.savez('flare.npz',t=t,idx=c['idx'],ch=c['ch'],lv=c['lv'],F=c['F'][c['pk']])
q=clock(ut(20,40,0),ut(21,29,0)); g=q['idx'];
for i in range(9):
    s=np.bincount(q['ch'][g==i],minlength=8192).astype(float);
    bg=np.convolve(s,np.ones(61)/61,'same'); sm=np.convolve(s,np.ones(5)/5,'same'); sig=(sm-bg)/np.sqrt(np.maximum(bg,1)/5); pk=[]
    for u in np.argsort(-sig[60:2200])[:400]+60:
        if all(abs(u-v)>12 for v,_ in pk): pk.append((int(u),round(float(sig[u]),1)))
        if len(pk)>=9: break
    print('front',i,'photons',int(s.sum()),'lowest busy channel',int(np.argmax(s>20)),'lines (channel, strength)',sorted(pk))
