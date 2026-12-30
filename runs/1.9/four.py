# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
None
import sys; sys.path[:0]=['~/repo/DISCO/holes','~/repo/checks/tools']
import shut_runs, json, os, numpy as np, qubit_columns as QC
R='~/repo/arxiv_one_readout/'; rng=np.random.default_rng(261226)
CH=('fez','kingston','marrakesh'); HELD={'fez':{84,86,144},'kingston':{84,86,144},'marrakesh':{13,15,84,86,111,113,115,119,144}}
def load(d,c,pre='',suf=''):
    J=json.load(open(R+d+'/%sjob_%sibm_%s%s.json'%(('pairs','',c,suf) if pre=='p' else ('','dd_' if pre=='dd' else '',c,suf)))); z=np.load(R+d+'/%sraw_%sibm_%s%s.npz'%(('pairs','',c,suf) if pre=='p' else ('','dd_' if pre=='dd' else '',c,suf))); return J,z
def ones(a,n): return np.unpackbits(a,axis=1)[:,::-1][:,:n]
def share(J,z,reg,n,**kw):
    ii=[i for i,m in enumerate(J['meta']) if all(m.get(k)==v for k,v in kw.items())]; assert ii,kw
    a=np.concatenate([ones(z['%s_%d'%(reg,i)],n) for i in ii]); return a.mean(0),len(a)
wrap=lambda x:(np.asarray(x)+180)%360-180
def arrow(J,z,**kw):
    n=len(J['S']); x,k=share(J,z,'fin',n,setting='XX',**kw); y,_=share(J,z,'fin',n,setting='YY',**kw); return (1-2*x)+1j*(1-2*y),k
def dose():
    print('\n#### 836a4776  coherence cost after 8 pulses, by how many are pulsed')
    for c,d in [(c,'control_run') for c in CH]+[('fez','dose_repeat')]:
        J,z=load(d,c); S=np.array(J['S']); K={}
        for k,arm in((1,'C'),(10,'C'),(39,'S')):
            kw=dict(arm=arm,N=8,K=k)
            try: D,n=arrow(J,z,mode='D',**kw); M,n=arrow(J,z,mode='M',**kw)
            except AssertionError: continue
            K[k]=abs(D)-abs(M)
        for lab,keep in(('held seats out',~np.isin(S,list(HELD[c]))),('every seat',np.ones(len(S),bool))):
            idx=rng.integers(0,keep.sum(),(4000,keep.sum())); f=lambda v:(np.median(v[keep]),*np.percentile(np.median(v[keep][idx],1),[2.5,97.5]))
            print('%s %s, %s, %d names, %d shots:'%(c,d,lab,keep.sum(),n),' | '.join('%d pulsed %+.4f [%+.4f, %+.4f]'%(k,*f(v)) for k,v in K.items()),end='')
            if 1 in K and 39 in K: print(' | 39 less 1 %+.4f [%+.4f, %+.4f]'%f(K[39]-K[1]),end='')
            if 10 in K and 39 in K: print(' | 39 less 10 %+.4f [%+.4f, %+.4f]'%f(K[39]-K[10]),end='')
            if 10 in K and 1 in K: print(' | 10 less 1 %+.4f [%+.4f, %+.4f]'%f(K[10]-K[1]),end='')
            print()
        if 39 in K:
            v=K[39]; o=np.argsort(-v)[:6]; print('   biggest with 39:',', '.join('q%d %.3f%s'%(S[i],v[i],' (held)' if S[i] in HELD[c] else '') for i in o),'| names that lost: %d of %d'%((v>0).sum(),len(v)))
def energy():
    print('\n#### f6e63d2c  waiting share of a pulsed qubit energy loss, 4 to 8 pulses')
    RUN={'fez':['length_run','length_repeat/r2/fez'],'kingston':['length_run','length_repeat','length_repeat/r2/kingston'],'marrakesh':['length_run']}
    for c,ds in RUN.items():
        T=[]
        for d in ds:
            J,z=load(d,c); E=np.array(J['E'])
            for L in('L1','L2'):
                p={(N,m):share(J,z,'efin',len(E),arm='B',N=N,length=L,mode=m) for N in(4,8) for m in'DM'}; T.append((d,L,p))
        for lab,keep in(('held out',~np.isin(E,list(HELD[c]))),('every seat',np.ones(len(E),bool))):
            n=keep.sum()
            def go(st,i,noise):
                w=l=0
                for d,L,p in T:
                    g={k:st(np.clip(x[keep]+(rng.normal(0,np.sqrt(x*(1-x)/m))[keep] if noise else 0),1e-3,1)[i]) for k,(x,m) in p.items()}; w+=np.log(g[4,'D']/g[8,'D']); l+=np.log(g[4,'M']/g[8,'M'])
                return w/l
            for nm,st in(('average',np.mean),('middle',np.median)):
                b=[go(st,rng.integers(0,n,n),1) for _ in range(3000)]; print('%s, %s, %d names, %s qubit: %.2f [%.2f, %.2f]'%(c,lab,n,nm,go(st,np.arange(n),0),*np.percentile(b,[2.5,97.5])))
        for d,L,p in T:
            k=~np.isin(E,list(HELD[c])); a=lambda q:p[q][0][k].mean(); print('   %s %s: kept excited, wait %.3f to %.3f, pulses %.3f to %.3f, share %.2f'%(d,L,a((4,'D')),a((8,'D')),a((4,'M')),a((8,'M')),np.log(a((4,'D'))/a((8,'D')))/np.log(a((4,'M'))/a((8,'M')))))
        w=sum(np.log(p[4,'D'][0]/p[8,'D'][0]) for _,_,p in T); l=sum(np.log(p[4,'M'][0]/p[8,'M'][0]) for _,_,p in T); s=w/l; k=~np.isin(E,list(HELD[c])); print('   by name: waiting is over half on %d of %d. Lowest:'%((s[k]>.5).sum(),k.sum()),', '.join('q%d %.2f'%(E[i],s[i]) for i in np.argsort(s) if k[i]).split(', ')[:6])
def neigh():
    print('\n#### c92f4e66  neighbors, no pulse, 16 waits, same shot')
    for c in CH:
        J,z=load('dd_run',c,'dd'); print(c,'column check',QC.check(J,z)); P=json.load(open(R+'dd_run/props_dd_ibm_%s.json'%c)); S=set(J['info']['S']); us=16*J['info']['L_dt']*.004
        gates=P['gates']; W=sorted({tuple(sorted(g['qubits'])) for g in gates if len(g['qubits'])==2}); W=[w for w in W if set(w)<=S]
        near={q:set() for q in range(156)}
        for g in gates:
            if len(g['qubits'])==2: a,b=g['qubits']; near[a].add(b); near[b].add(a)
        L=sorted(S); far=[(a,b) for i,a in enumerate(L) for b in L[i+1:] if b not in near[a] and not near[a]&near[b]]; far=[far[i] for i in rng.choice(len(far),1500,replace=False)]
        def ex(dd,N,PP):
            o=[]
            for s in('XX','YY'):
                a=np.concatenate([ones(z['fin_%d'%i],156) for i,m in enumerate(J['meta']) if m['dd']==dd and m['mode']=='D' and m['N']==N and m['setting']==s]).astype(np.int8); v=1-2*a.astype(np.float32); m=v.mean(0); A,B=np.array(PP).T; cov=np.array([(v[:,x]*v[:,y]).mean() for x,y in PP])-m[A]*m[B]; o.append((cov,(1-m[A]**2)*(1-m[B]**2)/len(v),m[A]*m[B]))
            (cx,ex2,px),(cy,ey2,py)=o; e=np.sqrt(ex2+ey2); same=(cx+cy)/e; dbl=(cx-cy); return same,dbl/e,(px-py),cx+cy
        for lab,PP in(('page rule: q84 q86 and marrakesh q13 q15 out',[w for w in W if not set(w)&({84,86}|({13,15} if c=='marrakesh' else set()))]),('13 held out',[w for w in W if not set(w)&HELD[c]]),('every seat',W)):
            for dd in('off','on'):
                s,d,pr,_=ex(dd,16,PP); print('  %s, %.0f us, flips %s, %s: past 3 errors, up %d, down %d, of %d'%(c,us,dd,lab,(s>3).sum(),(s<-3).sum(),len(PP)))
        s0,_,_,_=ex('off',0,[w for w in W if not set(w)&HELD[c]]); print('  no wait at all: past 3 errors up %d, down %d'%((s0>3).sum(),(s0<-3).sum()))
        sf,_,_,_=ex('off',16,far); print('  1,500 pairs with no link and no shared neighbor, flips off: up %d, down %d'%((sf>3).sum(),(sf<-3).sum()))
        PP=[w for w in W if not set(w)&HELD[c]]
        for dd in('off','on'):
            s,d,pr,_=ex(dd,16,PP); k=(s>3)&(abs(pr)>.03); si=d*np.sign(pr); print('  WHAT TIES THEM, flips %s: of %d tied pairs with enough arrow, the other half of the sum goes the way of a neighbor pull in %d (past 2 errors %d), the way of shared drift in %d (past 2 errors %d)'%(dd,k.sum(),(si[k]>0).sum(),(si[k]>2).sum(),(si[k]<0).sum(),(si[k]<-2).sum()))
def pairs():
    print('\n#### 1d293063  pair turn against the sum of its two')
    tot=[0,0,0]
    for c in CH:
        J,z=load('control_run',c); D,n=arrow(J,z,arm='C',K=1,N=8,mode='D'); M,n=arrow(J,z,arm='C',K=1,N=8,mode='M'); S=J['S']
        t=dict(zip(S,np.degrees(np.angle(M*np.conj(D)))/2)); er=dict(zip(S,np.degrees(np.hypot(1/abs(M),1/abs(D))/np.sqrt(n))/2)); got={}
        for d in('control_run','pairs_repeat'):
            for cp in(0,1):
                J,z=load(d,c,'p','_copy%d'%cp); Q=np.array(J['pairs']); o=[q for p in J['pairs'] for q in p]+J['singles']; cal={m['state']:z['c_%d'%i].reshape(-1,156) for i,m in enumerate(J['meta']) if m['arm']=='CAL'}; a0,a1=cal['0'].mean(0),cal['1'].mean(0); ax=(a1-a0)/abs(a1-a0)
                p01=((np.real((cal['0']-a0)*np.conj(ax))>abs(a1-a0)/2)).mean(0); p11=((np.real((cal['1']-a0)*np.conj(ax))>abs(a1-a0)/2)).mean(0)
                def P(mode,K):
                    w={};v={}
                    for i,m in enumerate(J['meta']):
                        if m['arm']=='P' and m['mode']==mode and m['K']==K and m['N']==4 and m['setting']!='ZZ':
                            x=z['fin_%d'%i].reshape(-1,len(o))[:,:2*len(Q)]; q=np.array(o[:2*len(Q)]); b=(np.real((x-a0[q])*np.conj(ax[q]))>abs(a1-a0)[q]/2).astype(float); b=1-2*(b-p01[q])/(p11[q]-p01[q]); y=b[:,::2]*b[:,1::2]; w[m['setting']]=y.mean(0); v[m['setting']]=y.var(0)/len(y)
                    return (w['XX']-w['YY']+1j*(w['XY']+w['YX']))/2,np.sqrt(sum(v.values())/8)
                (m,em),(b,eb)=P('M',1),P('D',39); g=np.degrees(np.angle(m*np.conj(b))); e=np.degrees(np.hypot(em/abs(m),eb/abs(b)))
                for q,x,y in zip(J['pairs'],g,e): got.setdefault(tuple(q),[]).append((x,y))
        for lab in('held out','every seat'):
            rows=[]
            for q,v in got.items():
                if q[0] not in t or q[1] not in t or (lab=='held out' and set(q)&HELD[c]): continue
                v=np.array(v); w=1/v[:,1]**2; pr,pe=(v[:,0]*w).sum()/w.sum(),w.sum()**-.5; su=t[q[0]]+t[q[1]]; se=np.hypot(er[q[0]],er[q[1]]); rows.append((q,t[q[0]],t[q[1]],su,se,pr,pe,v[:,0]))
            s=lambda r:np.hypot(r[4],r[6]); call=[r for r in rows if abs(r[3])>2*s(r)]; hit=[r for r in call if abs(wrap(r[5]-r[3]))<2*s(r)]; no=[r for r in call if abs(r[5])<2*s(r)]; print('%s, %s: %d pairs, %d called, %d on the sum, %d as if not turned'%(c,lab,len(rows),len(call),len(hit),len(no)))
            if lab=='held out':
                tot=[a+b for a,b in zip(tot,(len(call),len(hit),len(no)))]
                for r in sorted(call+[r for r in rows if r not in call and abs(r[5])>3*r[6]],key=lambda r:-abs(r[3])): print('   q%d-q%d alone %.1f and %.1f, sum %.1f (%.1f), pair %.1f (%.1f), copies %s%s'%(*r[0],*r[1:7],r[7].round(1).tolist(),'' if r in hit else ' MISSES' if r in call else ' not called, pair moved'))
    print('TOTAL held out: called %d, on the sum %d, as if not turned %d'%tuple(tot))
if __name__=='__main__':
    for f in sys.argv[1:]: globals()[f]()
