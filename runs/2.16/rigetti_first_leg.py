# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.


import json,os,sys,numpy as np
CODE=os.path.expanduser('~/repo/parallax/darkwave_disco/for_indahl_ai/data/code_20261004'); sys.path.insert(0,CODE); os.chdir(CODE)
import rigetti_look_triangle as L, rigetti_triangle_c as C
QS=L.QS; idx={q:i for i,q in enumerate(QS)}; CL=[idx[q] for q in C.CL]
LINK={k:[idx[q] for q in C.CL if C.D[q] and min(C.D[q],3)==k] for k in (1,2,3)}
rng=np.random.default_rng(20261220)

NT={'lookTri2':1.49,'lookTri':0.50}
for stage in ('lookTri2','lookTri','lookT'):
    f=os.path.join(L.RT.OUT,stage+'.npz')
    if not os.path.exists(f): print(stage,'missing'); continue
    raw={tuple(json.loads(k)):v for k,v in np.load(f).items()}
    if ('delay',0,0,'X') not in raw: print(stage,'different keys:',list(raw)[:4]); continue
    P=lambda k: raw[k].mean(0)
    H=lambda kind,a,x:(1-2*P((kind,a,x,'X')))-1j*(1-2*P((kind,a,x,'Y')))
    D=[d for d in L.DELAYS if ('delay',0,d,'X') in raw]
    h0=np.abs(H('delay',0,0)); ci=np.array([np.abs(H('delay',0,d))/h0 for d in D])
    shots=raw[('delay',0,0,'X')].shape[0]
    strengths=sorted({k[1] for k in raw if k[0]=='look'}); ks=sorted({k[2] for k in raw if k[0]=='look'})
    print('== %s: %d shots per circuit, clocks %d (1 link %d, 2 link %d, 3+ %d), delays %s, looks %s, strengths %s'%(stage,shots,len(CL),len(LINK[1]),len(LINK[2]),len(LINK[3]),D,ks,strengths))
    for LEN,lab in ((L.LOOK,'laid length %.2f us'%L.LOOK),(NT[stage],'neighbour-timed %.2f us'%NT[stage])):
     print('  -- idle matched at %s'%lab)
     for a in strengths:
         line=[]
         for k in ks:
             if ('look',a,k,'X') not in raw: continue
             t=k*LEN
             look=np.abs(H('look',a,k))/h0
             idle=np.array([np.exp(np.interp(t,D,np.log(np.maximum(ci[:,i],1e-3)))) for i in range(len(QS))])
             r=look[CL]/idle[CL]; ok=np.isfinite(r)&(h0[CL]>0.15)
             v=r[ok]; b=[np.median(rng.choice(v,len(v))) for _ in range(5000)]; lo,hi=np.percentile(b,[2.5,97.5])
             line.append('k%d %.3f [%.3f,%.3f]'%(k,np.median(v),lo,hi))
         print('  tone %-5s (%s) | %s'%(a,'control, no tone' if a==0 else 'laid look',' | '.join(line)))
    print('  (median over clocks, 95%% percentile bootstrap over clocks, 5000 draws, seed 20261220; look length %.2f us; clocks with |H0|>0.15)'%L.LOOK)
