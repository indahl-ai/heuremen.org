# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
from allcounts import *
import collections
def run(path,raw,key,S=None):
    J=json.load(open(path)); S=S or J['S']; return S,arms(J,np.load(raw),len(S),key)
def best(ang,ns,lim,tag):
    g=np.arange(-lim*10,lim*10)/10; a=np.array([v[0] for v in ang]); w=1/(np.array([v[1] for v in ang])**2+4); n=np.array(ns); s=(w[:,None]*np.cos(np.radians(a[:,None]-n[:,None]*g[None]))).sum(0)/w.sum(); i=s.argmax(); far=abs((g-g[i]+lim)%(2*lim)-lim)>15; j=np.where(far)[0][s[far].argmax()]
    print('  %s: angles %s, errors %s | best %.1f (fit %.3f), next best %.1f (fit %.3f)'%(tag,dict(zip(ns,a.round(0).tolist())),[round(float(v[1]),1) for v in ang],g[i],s[i],g[j],s[j])); return g[i]
def dif(H,a,b,n,i,conj=False):
    (p,k),(d,_)=H[a,n],H[b,n]; v=p[i]*np.conj(d[i]); v=np.conj(v) if conj else v; return np.degrees(np.angle(v)),np.degrees(np.hypot(1/abs(p[i]),1/abs(d[i]))/np.sqrt(k))
J=json.load(open(A+'deciding_runs/job_excitation_ibm_fez.json')); S=J['info']['S']; Sx,X=run(A+'deciding_runs/job_excitation_ibm_fez.json',A+'deciding_runs/raw_excitation_ibm_fez.npz',lambda m:(m['mode'],m['N'],m['setting'][0]),S)
S1,F=run(X1+'job_ibm_fez.json',X1+'raw_ibm_fez.npz',lambda m:(m['mode'],m['N'],m['quad']))
import sys
for q in [33]+[int(x) for x in sys.argv[1:]]:
    i=Sx.index(q); j=S1.index(q); print('\nq%d'%q); print('  lit signal, start-state run:',{k:round(float(abs(X[k][0][i])),2) for k in sorted(X) if k[1]},'\n  lit signal, 21 October:',{k:round(float(abs(F[k][0][j])),2) for k in sorted(F)})
    best([dif(X,'M0','D0',n,i) for n in(4,8)],[4,8],45,'start-state run, in 0, light less wait')
    best([dif(X,'M1','D1',n,i) for n in(4,8)],[4,8],45,'start-state run, in 1, light less wait')
    dk=best([dif(X,'D1','D0',n,i) for n in(4,8)],[4,8],45,'start-state run, wait in 1 less wait in 0')
    best([dif(X,'M1','M0',n,i) for n in(4,8)],[4,8],45,'start-state run, lit in 1 less lit in 0')
    best([dif(F,'M0','D',n,j,True) for n in(2,4,8,16)],[2,4,8,16],90,'21 October, in 0, light less wait')
    best([dif(F,'M1','M0',n,j,True) for n in(2,4,8,16)],[2,4,8,16],90,'21 October, lit in 1 less lit in 0')
    best([dif(F,'M1','M0',n,j,True) for n in(2,4,8)],[2,4,8],90,'the same without 16 pulses')

J=json.load(open(A+'deciding_runs/job_revival_ibm_fez.json')); Z=np.load(A+'deciding_runs/raw_revival_ibm_fez.npz'); print('\nrevival job info:',{k:str(v)[:120] for k,v in J['info'].items()}); print('files',Z.files[:4],Z[Z.files[0]].shape)
A_=J['info']['A']; I=A_.index(32); H={}
for k,m in enumerate(J['meta']):
    b=np.unpackbits(Z['a_%d'%k].astype(np.uint8),axis=1)[:,::-1][:,:len(A_)][:,I]; o=H.setdefault((m['arm'],m['tau'],m['setting']),[0,0]); o[0]+=int(b.sum()); o[1]+=len(b)
t=sorted({k[1] for k in H}); v={a:np.array([(1-2*H[a,x,'X'][0]/H[a,x,'X'][1])+1j*(1-2*H[a,x,'Y'][0]/H[a,x,'Y'][1]) for x in t]) for a in '01+'}; t=np.array(t,float); p=v['1']*np.conj(v['0']); L=1.66
g=np.arange(-44.9,45,.02); s=(p[:,None]*np.exp(-1j*np.radians(t[:,None]*g[None]))).sum(0); i=abs(s).argmax(); far=abs(g-g[i])>2; j=np.where(far)[0][abs(s)[far].argmax()]
print('\nREVIVAL, q32 as the clock, all its wired neighbors (q31 and q33) in 1 less all in 0, no light, %d waits %g to %g us'%(len(t),t[0],t[-1])); print('  signal in 0 / in 1 by wait:',abs(v['0']).round(2).tolist(),abs(v['1']).round(2).tolist())
print('  rate %.2f degrees a us = %.1f a pulse length (size %.2f; next best %.2f a us, size %.2f). Waits 4 us apart can\'t tell a rate from one 90 a us (149 a pulse length) away. A rate of 88.7 a pulse length would be %.1f a us.'%(g[i],g[i]*L,abs(s[i])/abs(p).sum(),g[j],abs(s[j])/abs(p).sum(),88.7/L))
print('  size at 88.7 or -91.3 a pulse length:',[round(float(abs((p*np.exp(-1j*np.radians(t*x/L))).sum())/abs(p).sum()),2) for x in(88.7,-91.3)])
