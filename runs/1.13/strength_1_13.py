# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import sys,os,numpy as np
sys.path.insert(0,os.path.expanduser('~/repo/experts/rigetti/PAIR_LOOK')); import p0_floor as F
raw=F.load('lookTri2'); K=np.array(F.KS,float); ln=F.links(); S=[q for q in F.QS if 1<=ln.get(q,9)<=3]; I=[F.IDX[q] for q in S]; AA=(.03,.045,.06)
H={a:np.array([F.hand(raw,'look',a,k)[I] for k in F.KS]) for a in (0.0,)+AA}; G=np.radians(np.arange(-90,90,.05)); low0=abs(H[0.0]).min(0); low=np.min([abs(h).min(0) for h in H.values()],0)
ph={a:np.angle(H[a]/H[0.0]) for a in AA}; st=np.max([abs((np.diff(np.degrees(p),axis=0)+180)%360-180).max(0) for p in ph.values()],0); w={a:1/(1/abs(H[a])**2+1/abs(H[0.0])**2) for a in AA}
T=np.array([[-np.degrees(G[np.argmax(abs((w[a][:,i][:,None]*np.exp(1j*(ph[a][:,i][:,None]-np.outer(K,G)))).sum(0)))]) for i in range(len(S))] for a in AA])
xb=K-K.mean(); U=np.array([-(xb[:,None]*np.degrees(np.unwrap(ph[a],axis=0))).sum(0)/(xb**2).sum() for a in AA])
def b(v,s): return np.percentile(np.median(v[np.random.default_rng(s).integers(0,len(v),(4000,len(v)))],1),[2.5,97.5])
for nm,k in(('as filed: signal .12 or more everywhere, and no step of 90 degrees between pulse counts',(low>.12)&(st<90)),('the 90 degree limit off',low>.12),('signal .12 needed only with no pulse',low0>.12),('all neighbors in',low>-1)):
    for lab,M in(('in one fit',T),('step by step',U)): c=(M[2]-M[0])[k]; print('%s, %s: %d of %d | %s | own change, weakest to strongest %.2f (%.2f to %.2f; second seed %.2f to %.2f), more on %d'%(nm,lab,k.sum(),len(S),', '.join('%.2f'%x for x in np.median(M[:,k],1)),np.median(c),*b(c,1),*b(c,2),(c>0).sum()))
print('left out by the 90 degree limit alone:',', '.join('q%d %s'%(S[i],T[:,i].round(1).tolist()) for i in np.where((low>.12)&(st>=90))[0]))
