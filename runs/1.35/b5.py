# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
None
import sys,os,numpy as np
sys.path.insert(0,os.path.expanduser('~/repo/DISCO/paper')); sys.argv=['x','none']; import score as S
g=np.random.default_rng(135); X={'fez':{84,86,144},'kingston':{84,86,144},'marrakesh':{84,86,144,13,15,111,113,115,119}}
for fo,c in(('headline_run','fez'),('headline_run','kingston'),('headline_run','marrakesh'),('entangle_run','marrakesh')):
    Q=S.BD.singles(c); P,R=S.headline(fo,c); r,d,h0=R[16]
    for lab,keep in(('set-aside out',lambda a,b:not({a,b}&X[c])),('every pair in',lambda a,b:True)):
        ix=np.array([i for i,(a,b) in enumerate(P) if a in Q and b in Q and keep(a,b)]); k=np.array([-(Q[P[i][0]][0]+Q[P[i][1]][0]) for i in ix]); m=abs(S.w(np.degrees(np.angle(r[ix]))-16*k)); ok=(d[ix]>.15)&(h0[ix]>.6); f=lambda v:'%d pairs, middle %.1f [%.1f, %.1f]'%(len(v),np.median(v),*np.percentile(np.median(v[g.integers(0,len(v),(4000,len(v)))],1),[2.5,97.5])) if len(v)>2 else '%d pairs %s'%(len(v),v.round(1))
        o=np.degrees(np.angle(r[ix])); tr=np.array([np.median(abs(S.w(o-16*g.permutation(np.where(ok,k,k)))[ok])) for _ in range(2000)]); print(fo,c,lab,'| readable',f(m[ok]),'| left out',f(m[~ok]),'| all',f(m),'| dealt partners %.1f, best 2.5 in 100 %.1f'%(np.median(tr),np.percentile(tr,2.5)),'| no turn %.1f'%np.median(abs(S.w(o))[ok]),'| no figure for a qubit',len(P)-len([1 for a,b in P if a in Q and b in Q]))
