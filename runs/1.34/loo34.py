# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
None
import numpy as np, io, contextlib
with contextlib.redirect_stdout(io.StringIO()): from loss34 import ONE,weak,two
for lab,L in (('all',{c:set() for c in weak}),('q146 and q130 out',two),('weak out',weak),('fez q148 and kingston q146 out',{'fez':{148},'kingston':{146},'marrakesh':set()})):
    e0=[];e1=[];w=[]; s0=[];s1=[];s2=[]
    for c in weak:
        S,Z=ONE[c]; u=np.array([q not in L[c] for q in S]); R={N:Z['M',N]/Z['D',N] for N in (2,4,8)}
        for N in (2,4,8):
            o=[n for n in (2,4,8) if n!=N]; l=sum(n*np.log(R[n]) for n in o)/sum(n*n for n in o); D=Z['D',N]
            e0.append((R[N]-1)[u]);e1.append((R[N]-np.exp(l*N))[u]); s0.append((D*(R[N]-1))[u]); s1.append((D*(R[N]-np.exp(l*N)))[u]); s2.append((D*(R[N]-np.exp(np.minimum(l,0)*N)))[u]); w+=[c+' q%d'%q for q in np.array(S)[u]]
    f=lambda x:np.sqrt(np.mean(np.concatenate(x)**2)); e=np.concatenate(e1)**2; T={}
    for a,b in zip(w,e): T[a]=T.get(a,0)+b
    t=sorted(T,key=lambda a:-T[a])[:4]; print('%-32s share: no loss %.4f, called %.4f | signal: no loss %.3f, called %.3f, held at zero %.3f | who carries the called miss'%(lab,f(e0),f(e1),f(s0),f(s1),f(s2)),[(a,'%.0f%%'%(100*T[a]/e.sum())) for a in t])
