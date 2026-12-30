# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

import sys,os,io,numpy as np
from contextlib import redirect_stdout
D=os.path.expanduser('~/repo/checks/reads_seat/light_dose'); sys.path.insert(0,D); os.chdir(D)
with redirect_stdout(io.StringIO()): import dose2 as Q
T=Q.T; n=T.shape[1]; x=np.array([0,.5,.75,1.])
def need(m,f):
    y=np.r_[0,m/m[2]]
    for a in range(3):
        if (y[a]-f)*(y[a+1]-f)<=0 and y[a]!=y[a+1]: return x[a]+(f-y[a])/(y[a+1]-y[a])*(x[a+1]-x[a])
    return np.nan
m=np.median(T,1); print(n,'neighbors; middle turn at half, three quarters, full strength',m.round(2),'share of full',(m/m[2]).round(2))
for f in (.64,.63,.62,.59,.68):
    o=[]
    for s in (1,2):
        g=np.random.default_rng(s); b=np.array([need(np.median(T[:,g.integers(0,n,n)],1),f) for _ in range(4000)]); o.append((np.nanpercentile(b,[2.5,97.5]).round(2).tolist(),round(np.isnan(b).mean(),2)))
    print(f'to reach {f}: strength {need(m,f):.2f} of full; 95% (seeds 1, 2; share unreadable)',o)
big=np.abs(T[2])>=np.percentile(np.abs(T[2]),50)
for nm,k in (('half',0),('three quarters',1)):
    r=T[k]/T[2]; print(nm,'strength, by name, turn over full-strength turn: all',np.percentile(r,[25,50,75]).round(2),'shrank',(np.abs(T[k])<np.abs(T[2])).sum(),'of',n,'| larger-turn half',np.percentile(r[big],[25,50,75]).round(2),'shrank',(np.abs(T[k])<np.abs(T[2]))[big].sum(),'of',big.sum())
