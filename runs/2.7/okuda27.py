# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
import json,sys,numpy as np
Z=sys.argv[1]
for d in('zeno','zeno2','zeno3'):
    c=json.load(open(f'{Z}/{d}/raw_{d}_ibm_kingston/counts_{d}.json')); print('##',d,'arms',list(c)); a0=c[list(c)[0]]; k0=next(iter(a0)); print('  key like',k0[:90],'shots',sum(a0.values()) if isinstance(next(iter(a0.values())),int) else type(next(iter(a0.values()))))
    for a in c:
        try:
            P=[];
            for key,n in c[a].items(): m=key.split('|')[-1].replace(' ',''); P.append((m,n))
            K=len(P[0][0])//12; ch=[]
            for j in range(K):
                W=S=0
                for m,n in P:
                    o=[int(m[len(m)-1-(12*j+q)]) for q in range(12)]
                    if sum(o[0::2])==2 and sum(o[1::2])==3: W+=n; S+=n*(1-o[0]-o[1])
                ch.append((S/W if W else np.nan,W))
            v=np.array([x for x,_ in ch]); w=np.array([y for _,y in ch]); print('  %-5s pooled %.4f mean of chains %.4f | by chain %s'%(a,np.nansum(v*w)/w.sum(),np.nanmean(v),np.round(v,3)))
        except Exception as e: print('  ',a,'unread',repr(e)[:80])
