# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import os,sys,re,numpy as np
T8=os.path.expanduser('~/repo/experts/rigetti/grow32/tone8'); os.chdir(T8); sys.path.insert(0,T8)
src=open(os.path.expanduser('~/repo/heuremen.org/runs/1.42/like8.py')).read().split("print('spectators'")[0].replace('~/repo/','~/repo/'); exec(src)
G=np.arange(-1800,1800)/10
def both(night,a,b,ns=NS):
    U=[];w=[]
    for n in ns:
        (x,y,m),(p_,q_,_)=XY(night,a,n),XY(night,b,n); u,v=x-1j*y,p_-1j*q_; U.append(u*np.conj(v)); w.append(np.minimum(abs(u),abs(v))*np.sqrt(m))
    U,w,k=np.array(U),np.array(w),np.array(ns,float); d=np.degrees(np.unwrap(np.angle(U),axis=0)); old=((k-k.mean())[:,None]*d).sum(0)/((k-k.mean())**2).sum(); W=np.minimum(w,20)**2; e=np.exp(1j*np.angle(U)); free=np.array([G[abs((W[:,i,None]*e[:,i,None]*np.exp(-1j*np.radians(np.outer(k,G)))).sum(0)).argmax()] for i in range(U.shape[1])]); zero=np.array([G[(W[:,i,None]*np.cos(np.angle(U[:,i])[:,None]-np.radians(np.outer(k,G)))).sum(0).argmax()] for i in range(U.shape[1])]); return old,free,zero,w.min(0)
def m(x,s=1): b=np.median(x[np.random.default_rng(s).integers(0,len(x),(4000,len(x)))],1); return '%.2f (%.2f to %.2f)'%(np.median(x),*np.percentile(b,[2.5,97.5]))
adj=[q for q in(6,13,16,18,21,23,28,31,36,48,53,56,58,61,63,66,71,73,81,95,103,105)]; I=np.array([sp.index(q) for q in adj if q in sp])
for nm,night,a,b,sel in(('October, all','oct','ON','OFF',None),('December, all','now','ON','OFF',None),('December, 22 next door, on the frequency','now','ON','OFF',I),('December, 22 next door, off it','now','DET','OFF',I)):
    r=both(night,a,b); s=slice(None) if sel is None else sel; print('%-42s n %d | as posted %s | full circle, own start %s | full circle, from zero %s | posted and refit differ over 5: %d'%(nm,len(r[0][s]),m(-r[0][s]),m(-r[1][s]),m(-r[2][s]),(abs((r[0]-r[1]+180)%360-180)[s]>5).sum()))
on,of=both('now','ON','OFF'),both('now','DET','OFF')
for j,t in((0,'as posted'),(1,'full circle, own start'),(2,'full circle, from zero')): d=(-on[j]+of[j])[I]; z=abs(on[j][I])-abs(of[j][I]); print('  on less off, name by name, %s: %s, more on %d of 22'%(t,m(d),(d>0).sum()))
