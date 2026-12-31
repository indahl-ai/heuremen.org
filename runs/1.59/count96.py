# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import json,glob,sys,numpy as np
D=sys.argv[1].rstrip('/')+'/'; ARM=[('read',1),('wait',1),('read',0),('wait',0),('none',1),('none',0)]
def load(c):
    P=json.load(open(glob.glob(D+'plan_%s_*'%c)[0])); J=json.load(open(glob.glob(D+'job_%s_*'%c)[0])); Z=np.load(glob.glob(D+'bits_%s_*'%c)[0],allow_pickle=False); w=len(P['watch']); K={a:[] for a in ARM}; M={0:[],1:[]}
    for j,i in enumerate(J['order']):
        assert int(Z['order'][j])==i
        K[ARM[i]].append(np.unpackbits(Z['c%d_f'%j],axis=1)[:,:w].astype(int).sum(0))
        if ARM[i][0]=='read': M[ARM[i][1]].append(np.unpackbits(Z['c%d_m'%j],axis=1)[:,:96*39].reshape(-1,96,39).mean(0))
    return P,J,{a:np.array(v) for a,v in K.items()},{s:np.array(v) for s,v in M.items()}
def losses(K,r=slice(None)):
    p={a:(K[a][r].sum(0)+.5)/(K[a][r].shape[0]*1000+1) for a in ARM}; C={x:p[x,1]-p[x,0] for x in('read','wait','none')}; n=K['read',1][r].shape[0]*1000
    v={x:(p[x,1]*(1-p[x,1])+p[x,0]*(1-p[x,0]))/n for x in C}
    with np.errstate(all='ignore'): return p,C,-np.log(C['read']/C['none']),-np.log(C['wait']/C['none']),np.sqrt(v['read']/C['read']**2+v['wait']/C['wait']**2)
def pooled(d,w,W,ix): return (W[ix]*d[ix]).sum()/(W[ix]*w[ix]).sum()
def boot(f,ix,seed,n=4000): g=np.random.default_rng(seed); x=np.array([f(g.choice(ix,len(ix))) for _ in range(n)]); return x.std(),np.percentile(x,[2.5,97.5])
for c in('ibm_fez','ibm_kingston'):
    P,J,K,M=load(c); Q=np.array(P['watch']); wired=np.isin(Q,P['wired']); W=np.array(P['weights']); p,C,Lr,Lw,se=losses(K); d=Lr-Lw; good=np.isfinite(d)&(np.minimum(C['read'],C['wait'])>.05)
    print('\n====',c,J['job'],'| watched',len(Q),'wired to a read qubit',wired.sum(),'not wired',(~wired).sum(),'| %.1f us, readout %.0f ns, step %d dt'%(P['time_us'],P['readout_ns'],P['step_dt']))
    print('too faint to read after the wait (under .05 of signal left):',[(int(q),'wired' if x else 'not wired',round(float(a),3),round(float(b),3)) for q,x,a,b in zip(Q[~good],wired[~good],C['read'][~good],C['wait'][~good])])
    for name,sel in(('wired',wired),('not wired',~wired)):
        ix=np.where(sel&good)[0]; f=lambda i:pooled(d,Lw,W,i); fl=p['read',0]-p['wait',0]; on=p['read',1]-p['wait',1]; every=np.where(sel)[0]
        a,b=boot(f,ix,1),boot(f,ix,2); shot=np.sqrt((W[ix]**2*se[ix]**2).sum())/(W[ix]*Lw[ix]).sum()
        print('%s, %d qubits: extra loss over the wait\'s loss %+.2f%% | error from redrawing qubits %.2f, %.2f (seeds 1, 2), from shots %.2f | 95%% range %+.2f to %+.2f, %+.2f to %+.2f'%(name,len(ix),100*f(ix),100*a[0],100*b[0],100*shot,100*a[1][0],100*a[1][1],100*b[1][0],100*b[1][1]))
        r=d[ix]/Lw[ix]; print('   middle qubit %+.2f%%, unweighted %+.2f%% | lost more %d, lost less %d | past 3 of their own errors: more %s, less %s'%(100*np.median(r),100*d[ix].sum()/Lw[ix].sum(),(d[ix]>0).sum(),(d[ix]<0).sum(),[(int(Q[i]),round(float(100*d[i]/Lw[i]),1)) for i in ix if d[i]>3*se[i]],[(int(Q[i]),round(float(100*d[i]/Lw[i]),1)) for i in ix if d[i]<-3*se[i]]))
        print('   by round: extra loss',[round(float(100*(lambda L:pooled(L[2]-L[3],L[3],W,ix[np.isfinite((L[2]-L[3])[ix])]))(losses(K,[k]))),2) for k in range(4)])
        for nm,x,s in(('started in 0, found in 1',fl,0),('started in 1, found in 1',on,1)):
            h=lambda i:x[i].mean(); e,g=boot(h,every,1),boot(h,every,2); sh=np.sqrt((p['read',s]*(1-p['read',s])+p['wait',s]*(1-p['wait',s]))[every].sum()/4000)/len(every)
            print('   %s, readouts less wait, %d qubits: %+.3f points | error %.3f, %.3f (seeds 1, 2), shots %.3f | by round %s | up %d down %d'%(nm,len(every),100*h(every),100*e[0],100*g[0],100*sh,[round(float(100*(K['read',s][k]-K['wait',s][k])[every].mean()/1000),3) for k in range(4)],(x[every]>0).sum(),(x[every]<0).sum()))
    ix=np.where(wired)[0]; print('repeat floor, wired, started in 0: the wait arm by round',[round(float(100*K['wait',0][k][ix].mean()/1000),3) for k in range(4)],'readouts',[round(float(100*K['read',0][k][ix].mean()/1000),3) for k in range(4)],'no steps',[round(float(100*K['none',0][k][ix].mean()/1000),3) for k in range(4)])
    print('repeat floor, wired, started in 1: the wait arm by round',[round(float(100*K['wait',1][k][ix].mean()/1000),3) for k in range(4)],'readouts',[round(float(100*K['read',1][k][ix].mean()/1000),3) for k in range(4)])
    print('read qubits found in 1, first 8 and last 24 of 96: neighbors started in 0 %.2f%% %.2f%%, in 1 %.2f%% %.2f%%'%tuple(100*x for s in(0,1) for x in(M[s].mean(0)[:8].mean(),M[s].mean(0)[-24:].mean())))
    top=sorted(ix,key=lambda i:-(p['read',0]-p['wait',0])[i])[:8]; print('most filled, wired:',[(int(Q[i]),round(float(100*(p['read',0]-p['wait',0])[i]),2),round(float(100*np.sqrt((p['read',0]*(1-p['read',0])+p['wait',0]*(1-p['wait',0]))[i]/4000)),2)) for i in top])
