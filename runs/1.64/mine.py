# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
None
import json,glob,os,collections,math,numpy as np
R=os.path.expanduser('~/repo/the_show/runs/2026-10-31-darkwave-clock/'); med=np.nanmedian; rng=np.random.default_rng(1230)
HOLD={'kingston':{84,86,144},'marrakesh':{13,15,84,86,113,115,144}}
def pm(a,n): return 1.-2.*np.unpackbits(np.asarray(a,np.uint8),axis=1)[:,::-1][:,:n]
def ci(f,n,B=3000): b=[f(rng.integers(0,n,n)) for _ in range(B)]; return '%.2f (%.2f to %.2f)'%(f(np.arange(n)),*np.nanpercentile(b,[2.5,97.5]))
def props(P,S):
    a=[];b=[]
    for q in S:
        d={x['name']:x['value'] for x in P['qubits'][q]}; a.append(d['prob_meas0_prep1']); b.append(d['prob_meas1_prep0'])
    return np.array(a),np.array(b)
for c in ('kingston','marrakesh'):
    ds=sorted(glob.glob(R+f'day_*_ibm_{c}')); Z=[];ZC=[];AC=[];SB=[];days=[]; S=None
    for d in ds:
        J=json.load(open(d+'/job_clock.json')); C=np.load(d+'/raw_C.npz')
        if S is None: S=J['S'];E=J['E'];n=len(S)
        assert J['S']==S and J['E']==E; days.append(os.path.basename(d).split('_')[1])
        P=json.load(open(d+'/props_before_C.json')); P=P.get('properties',P); a,b=props(P,S)
        z=np.zeros((2,2,n),complex); zc=z.copy(); ac=np.zeros((2,2,n)); so=np.zeros((2,2,n))
        for iN,N in enumerate((4,8)):
            for ix,ax in enumerate('XY'):
                for im,m in enumerate('DM'):
                    i=4*iN+2*ix+im; v=pm(C[f'fin_{i}'],n); e=v.mean(0); z[iN,im]+=e*(1 if ix==0 else 1j); zc[iN,im]+=(e-(a-b))/(1-a-b)*(1 if ix==0 else 1j)
                    w=v-e; ac[iN,im]+=np.mean([(w[l:]*w[:-l]).mean(0) for l in range(1,6)],0)
        Z.append(z);ZC.append(zc);AC.append(ac)
    Z=np.array(Z);ZC=np.array(ZC);AC=np.array(AC); D=len(ds); A=abs(Z); q=np.array(S)
    P=json.load(open(ds[0]+'/props_before_C.json')); P=P.get('properties',P); adj=collections.defaultdict(set)
    for g in P['gates']:
        if len(g['qubits'])==2: x,y=g['qubits']; adj[x].add(y);adj[y].add(x)
    wired=np.array([len(adj[s]&set(E)) for s in S]); held=np.array([s in HOLD[c] for s in S])
    print('\n######',c,'days',D,days[0],'to',days[-1],'neighbors',n,'wired to a pulsed qubit',(wired>0).sum())
    K=A[:,:,1]/A[:,:,0]; sw=med(A[:,:,0],0); half=np.arange(D)<D//2; even=np.arange(D)%2==0
    for iN,N in enumerate((4,8)):
        k=med(K[:,iN],0); rd=sw[iN]>.15; print('== %d pulses. unreadable (wait signal .15 or less):'%N,[(int(q[i]),round(float(sw[iN][i]),2),round(float(k[i]),2)) for i in np.flatnonzero(~rd)])
        o=np.argsort(k); print('   losers under .97, name kept (wait signal, wires, held H):',[f'q{q[i]} {k[i]:.3f} ({sw[iN][i]:.2f}, {wired[i]}{", H" if held[i] else ""})' for i in o if k[i]<.97 and rd[i]])
        for lab,U in (('all 117',np.ones(n,bool)),('readable',rd),('readable, set-aside out',rd&~held)):
            dA=med(A[:,iN,0]-A[:,iN,1],0)
            for cut in (.90,.95,.97):
                L=U&(k<cut); l=1-k
                print('   %-24s under %.2f: %2d of %d | share of net loss %.2f, gross %.2f | in signal net %.2f, gross %.2f | the rest keep %.4f'%(lab,cut,L.sum(),U.sum(),l[L].sum()/l[U].sum(),l[L].sum()/np.clip(l[U],0,None).sum(),dA[L].sum()/dA[U].sum(),np.clip(dA[L],0,None).sum()/np.clip(dA[U],0,None).sum(),med(k[U&~L])))
        for lab,h in (('odd/even',even),('first half/last half',half)):
            for cut in (.90,.95,.97):
                out=[]
                for g in (h,~h):
                    p=med(K[g][:,iN],0); t=med(K[~g][:,iN],0); L=rd&(p<cut); l=1-t; out.append('%d picked, %d still under, carry net %.2f gross %.2f, rest keep %.4f'%(L.sum(),(L&(t<cut)).sum(),l[L].sum()/l[rd].sum(),l[L].sum()/np.clip(l[rd],0,None).sum(),med(t[rd&~L])))
                print('   PICK ON ONE, READ ON OTHER, %s, under %.2f: '%(lab,cut),' || '.join(out))
        x=med(K[half][:,iN],0)[rd];y=med(K[~half][:,iN],0)[rd]; rk=lambda v:np.argsort(np.argsort(v)); print('   rank, first half against last half, all readable %.2f; losers taken out %.2f'%(np.corrcoef(rk(x),rk(y))[0,1],np.corrcoef(rk(x[(x>.95)&(y>.95)]),rk(y[(x>.95)&(y>.95)]))[0,1]))

    kc=med(abs(ZC[:,:,1])/abs(ZC[:,:,0]),0); k=med(K,0); rd=sw[0]>.15; L=rd&(k[0]<.95); off=[]
    print('== READOUT ERROR. with each day\'s published 0/1 errors taken out: under .95 at four',(rd&(kc[0]<.95)).sum(),'(before',L.sum(),') same names',(L&(kc[0]<.95)).sum(),'| biggest change among losers %.3f | share of net %.2f'%(abs(kc[0]-k[0])[L].max(),(1-kc[0])[rd&(kc[0]<.95)].sum()/(1-kc[0])[rd].sum()))
    zz=np.median(Z.real,0)+1j*np.median(Z.imag,0); need=[]
    for i in np.flatnonzero(L):
        cs=np.linspace(-.6,.6,2401); r=abs(zz[0,1,i]-cs*(1+1j))/abs(zz[0,0,i]-cs*(1+1j)); w=np.flatnonzero(r>=.95); need.append((int(q[i]),round(float(np.abs(cs[w]).min()),3) if len(w) else None))
    print('   offset the same on X and Y needed to lift each to .95:',need)

    ln=np.log(np.clip(k,1e-3,None)); rat=ln[1]/ln[0]; print('== SHAPE. log loss at eight over at four: even cost each pulse 2, one fixed wobble per shot 4, all at once 1:',[(int(q[i]),round(float(rat[i]),1)) for i in np.flatnonzero(L)],'middle %.2f'%np.median(rat[L]))
    acm=AC.mean(0); ex=np.sqrt(np.clip((A**2).mean(0)+acm,0,None)); se=AC.std(0)/np.sqrt(D);
    print('   branch that lasts from shot to shot: kept at four, as read > with the branch put back (extra, errors):',[(int(q[i]),round(float(k[0][i]),2),round(float(ex[0,1,i]/ex[0,0,i]),2),round(float(acm[0,1,i]/se[0,1,i]),1)) for i in np.flatnonzero(L)])
    T=np.degrees(np.angle(Z[:,0,1]/Z[:,0,0])); tm=np.degrees(np.angle(np.exp(1j*np.radians(T)).mean(0)));print('   turn at four, middle size: losers %.1f, the rest %.1f | day-to-day spread losers %.1f, rest %.1f | rank of loss with size of turn %.2f'%(np.median(abs(tm[L])),np.median(abs(tm[rd&~L])),np.median(np.std((T-tm+180)%360-180,0)[L]),np.median(np.std((T-tm+180)%360-180,0)[rd&~L]),np.corrcoef(rk(1-k[0][rd]),rk(abs(tm[rd])))[0,1]))
    for cut in (.90,.95,.97):
        L2=rd&(k[0]<cut); a,b=(L2&(wired>0)).sum(),L2.sum(); W,M=(rd&(wired>0)).sum(),rd.sum(); p=sum(math.comb(W,j)*math.comb(M-W,b-j) for j in range(a,b+1))/math.comb(M,b); print('== WIRED under %.2f: %d of %d losers, against %d of %d readable; chance %.3f | by wires 0,1,2,3: losers %s of %s'%(cut,a,b,W,M,p,np.bincount(wired[L2],minlength=4).tolist(),np.bincount(wired[rd],minlength=4).tolist()))

    H=os.path.expanduser('~/repo/arxiv_one_readout/dd_run/'); J=json.load(open(H+f'job_dd_ibm_{c}.json')); r=np.load(H+f'raw_dd_ibm_{c}.npz'); print('   echo file keys',r.files[:4],{x:str(y)[:60] for x,y in J.items() if x not in('meta',)})
    np.savez(os.path.expanduser(f'~/work/second check/named_loss/k_{c}.npz'),q=q,k=k,rd=rd,L=L,wired=wired,sw=sw)
