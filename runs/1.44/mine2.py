# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
None
import json,glob,os,sys,math,collections,numpy as np
R=os.path.expanduser('~/repo/the_show/runs/2026-10-31-darkwave-clock/'); H=os.path.expanduser('~/repo/arxiv_one_readout/'); rng=np.random.default_rng(77)
def bits(a,n): return np.unpackbits(np.asarray(a,np.uint8),axis=1)[:,::-1][:,:n]
out={}
for c in ('kingston','marrakesh'):
    F=np.load(f'k_{c}.npz'); q,k,rd,L,wired,sw=(F[x] for x in ('q','k','rd','L','wired','sw')); idx={int(s):i for i,s in enumerate(q)}; out[c]=F
    lo=np.flatnonzero(rd&(k[0]<.97)); lo=lo[np.argsort(k[0][lo])]

    J=json.load(open(H+f'dd_run/job_dd_ibm_{c}.json')); W=np.load(H+f'dd_run/raw_dd_ibm_{c}.npz'); acc=collections.defaultdict(list)
    for i,m in enumerate(J['meta']):
        a=W[f'fin_{i}']; acc[m['dd'],m['mode'],m['N'],m['setting'][0]].append(1-2*bits(a,156).mean(0)[q])
    z=lambda dd,mo,N:np.mean(acc[dd,mo,N,'X'],0)+1j*np.mean(acc[dd,mo,N,'Y'],0)
    kk=lambda dd,N:abs(z(dd,'M',N))/abs(z(dd,'D',N))
    print('\n######',c,'ECHO, 22 October, two flips inside each pulse. kept against the same wait. name | four, no echo > echo | eight, no echo > echo | wait signal at eight no echo, echo | daily four')
    for i in lo: print('  q%d%s | %.2f > %.2f | %.2f > %.2f | %.2f, %.2f | %.2f'%(q[i],' *' if k[0][i]<.95 else '',kk('off',4)[i],kk('on',4)[i],kk('off',8)[i],kk('on',8)[i],abs(z('off','D',8))[i],abs(z('on','D',8))[i],k[0][i]))
    ok=(abs(z('off','D',4))>.15)&(abs(z('on','D',4))>.15); o=ok&~(k[0]<.95); l=ok&L
    print('  share of the net signal lost (all with a wait signal over .15) that the losers carry: no echo %.2f, echo %.2f | losers lose, summed: no echo %.2f, echo %.2f | the rest keep, middle: %.4f, %.4f'%tuple([ (abs(z(d,'D',4))-abs(z(d,'M',4)))[l].sum()/(abs(z(d,'D',4))-abs(z(d,'M',4)))[ok].sum() for d in ('off','on')]+[(1-kk(d,4))[l].sum() for d in ('off','on')]+[np.median(kk(d,4)[o]) for d in ('off','on')]))

    ds=sorted(glob.glob(R+f'day_*_ibm_{c}')); J=json.load(open(ds[0]+'/job_clock.json')); E=J['E']; S=J['S']; n=len(S); P=json.load(open(ds[0]+'/props_before_C.json')); P=P.get('properties',P); adj=collections.defaultdict(set)
    for g in P['gates']:
        if len(g['qubits'])==2: x,y=g['qubits']; adj[x].add(y);adj[y].add(x)
    acc=collections.defaultdict(list); p1=[]
    for d in ds:
        C=np.load(d+'/raw_C.npz'); r={}
        for i in range(4):
            v=1.-2.*bits(C[f'fin_{i}'],n); m=np.array([bits(C[f'm{j}_{i}'],len(E)) for j in range(4)]); r[i]=(v,m)
        p1.append(np.mean([r[1][1].mean((1)),r[3][1].mean((1))],0))
        zD=r[0][0].mean(0)+1j*r[2][0].mean(0); zM=r[1][0].mean(0)+1j*r[3][0].mean(0)
        for i in lo:
            pt=[E.index(e) for e in adj[S[i]] if e in E]
            if not pt: continue
            g=[r[j][1][:,:,pt].sum((0,2)) for j in (1,3)]; h=[x==0 for x in g]
            z0=r[1][0][h[0],i].mean()+1j*r[3][0][h[1],i].mean(); w=(h[0].mean()+h[1].mean())/2

            acc[i].append((abs(zM[i])/abs(zD[i]),abs(z0)/abs(zD[i]),w))
    p1=np.mean(p1,0)
    print('  SORTED, daily runs, four pulses: kept, all shots > only shots where its own pulsed partner read 0 every time (share of shots) | partner, how often it read 1 by pulse in 100')
    for i in lo:
        if acc[i]:
            a=np.median(acc[i],0); pt=[e for e in adj[S[i]] if e in E]; print('   q%d %.2f > %.2f (%.2f) | %s'%(S[i],a[0],a[1],a[2],'; '.join('q%d %s'%(e,np.round(100*p1[:,E.index(e)],1).tolist()) for e in pt)))
    lp={e for i in np.flatnonzero(L) for e in adj[S[i]] if e in E}; x=p1.mean(0); y=np.array([e in lp for e in E]); print('  pulsed partners of losers read 1, middle %.2f in 100 (n %d), the other pulsed ones %.2f'%(100*np.median(x[y]),y.sum(),100*np.median(x[~y])), '| losers sharing a partner:',[(e,[S[i] for i in np.flatnonzero(L) if e in adj[S[i]]]) for e in sorted(lp) if sum(e in adj[S[i]] for i in np.flatnonzero(L))>1])

    g1=[]
    for d in ds[::3]:
        C=np.load(d+'/raw_C.npz'); tot={}
        for i in lo[:8]:
            s=0;
            for j in (1,3):
                v=1.-2.*bits(C[f'fin_{j}'],n)[:,i]; X=np.sum([bits(C[f'm{t}_{j}'],len(E)) for t in range(4)],0).astype(float); X=np.c_[np.ones(len(X)),X]; a,b=X[::2],X[1::2]; B=np.linalg.lstsq(a,v[::2],rcond=None)[0]; f=b@B; s+=np.cov(f,v[1::2])[0,1]
            tot[int(q[i])]=s
        g1.append(tot)
    print('  recovered by sorting on all 39 (square of the signal, out of shots not used):',{a:round(float(np.mean([t[a] for t in g1])),4) for a in g1[0]})

    J=json.load(open(H+f'control_run/job_ibm_{c}.json')); W=np.load(H+f'control_run/raw_ibm_{c}.npz'); print('  control run layout:',W.files[:5],[x for x in J][:12],str(J.get('meta',J.get('keys','')))[:200])
A,B=out['kingston'],out['marrakesh']; assert (A['q']==B['q']).all()
for cut in (.90,.95,.97):
    g=A['rd']&B['rd']; a=g&(A['k'][0]<cut); b=g&(B['k'][0]<cut); w=g&(A['wired']>0)
    for nm,U in (('all readable on both',g),('wired only',w)):
        M,x,y,s=U.sum(),(a&U).sum(),(b&U).sum(),(a&b&U).sum(); p=sum(math.comb(x,j)*math.comb(M-x,y-j) for j in range(s,min(x,y)+1))/math.comb(M,y); print('SAME NAMES ON BOTH CHIPS under %.2f, %s: %d and %d of %d, shared %d where chance gives %.1f, p %.3f:'%(cut,nm,x,y,M,s,x*y/M,p),A['q'][a&b&U].tolist())
