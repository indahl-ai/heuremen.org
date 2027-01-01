# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
# The part that looks up IBM's stated numbers is changed for posting: this reads them from ibm_zz_points.txt. Ours reads the same numbers from IBM's full records.


import json,os,re,sys,multiprocessing as mp,numpy as np,warnings; warnings.filterwarnings('ignore')
B=os.path.expanduser('~/repo/'); sys.path[:0]=[B+'checks/reads_seat/look_up_jumps',B+'lib']; import attack as T; E=T.E; TS=(10,20,30,60); SC=np.arange(0,2.01,.1)
ZZ={}
for l in open(B+'papers/findings/recount_2.31/ibm_zz_points.txt'):
    w=l.split()
    if w[0]=='record': cur=ZZ.setdefault((w[1],w[2]),{})
    elif w[0]!='#': cur[int(w[0]),int(w[1])]=float(w[2])
def zzmap(chip,t0):
    st=t0[:10].replace('-','')+t0[11:13]+t0[14:16]; fs=sorted(s for c,s in ZZ if c==chip); f=[s for s in fs if s<=st]; f=f[-1] if f else fs[0]
    return {k:v*1e3 for k,v in ZZ[chip,f].items()},f
def one(a):
    chip,run=a; z=np.load(f'{E.P}ibm_{chip}/run{run}_results.npz'); m=json.load(open(f'{E.P}ibm_{chip}/run{run}_meta.json'))
    try: zz,st=zzmap(chip,m['start_time'])
    except Exception as e: return dict(chip=chip,run=run,err=repr(e)[:80])
    if len(zz)<50: return dict(chip=chip,run=run,err=f'only {len(zz)} couplers stated')
    A={}
    for k in z.files:
        b,r=k.split('__'); i=int(r[1:])
        if b[0] in 'FT' and (b not in A or i>A[b][0]): A[b]=(i,k)
    F0,F1=z[A['F0'][1]],z[A['F1'][1]]; c0=F0.mean(0); d=F1.mean(0)-c0; n=len(c0); sep=abs(d)/np.sqrt((abs(F0-c0)**2).mean(0)/2); bit=lambda b:np.where(((z[A[b][1]]-c0)*np.conj(d)).real/abs(d)**2>.5,-1.,1.)
    h0=bit('T0|X').mean(0)+1j*bit('T0|Y').mean(0); e=[x for x in E.CAT if 'ibm_'+chip in x['chips'] and int(run) in x['runs']][0]; lit=set(e['looked_at']); eq=np.array([(str(q) in e['clock_to_witness'] or q in e['clock_to_witness']) and q not in lit for q in range(n)])&(sep>3); W=np.where(eq)[0]; g=np.random.default_rng(int(run)); ed=list(zz); v=np.array([zz[x] for x in ed]); mats={}
    for nm,q in (('ibm',v),('shuffled',g.permutation(v))):
        Z=np.zeros((n,n));
        for (i,j),x in zip(ed,q): Z[i,j]=Z[j,i]=x
        mats[nm]=Z
    iu=np.triu_indices(len(W),1); adj=(mats['ibm']!=0);
    for (i,j) in ed: adj[i,j]=adj[j,i]=True
    ca=adj[np.ix_(W,W)][iu]; sh=((adj[np.ix_(W,W)].astype(int)@adj[np.ix_(W,W)].astype(int))[iu]>0)&~ca; far=~ca&~sh; out={}
    def pred(Z,t,h,s=1.):
        th=np.pi*s*Z[np.ix_(W,W)]*t; c=np.cos(th); tn=np.where(abs(c)>.2,np.tan(th),0); GP=np.ones(th.shape);GM=np.ones(th.shape)
        for j in range(len(W)):
            k=np.where(th[j]!=0)[0]
            if len(k)>1: o=np.outer(tn[j,k],tn[j,k]); ix=np.ix_(k,k); GP[ix]*=1-o; GM[ix]*=1+o
        cc=np.where(th!=0,1/np.maximum(c**2,.04),1.); GP*=cc; GM*=cc; hp=np.outer(h,h)*(GP-1); hm=np.outer(h,h.conj())*(GM-1); return (.5*(hp+hm).real)[iu],(.5*(-hp+hm).real)[iu]
    for t in TS:
        if f'T{t}|X' not in A or f'T{t}|Y' not in A: continue
        x,y=bit(f'T{t}|X')[:,W],bit(f'T{t}|Y')[:,W]; h=x.mean(0)+1j*y.mean(0); cv=lambda q:((q-q.mean(0)).T@(q-q.mean(0))/(len(q)-1))[iu]; ox,oy=cv(x),cv(y); wx,wy=np.outer(h.imag,h.imag)[iu],np.outer(h.real,h.real)[iu]; r={}
        for nm,Z in mats.items():
            px,py=pred(Z,t,h);
            for cl,mk in (('touching',ca),('shared',sh)): r[f'{nm}_{cl}']=[float((ox*px+oy*py)[mk].sum()),float((px**2+py**2)[mk].sum()),float((ox**2+oy**2)[mk].sum())]
            if nm=='ibm':
                for cl,mk in (('touching',ca),('shared',sh),('far',far)): dn=(wx**2+wy**2)[mk].sum(); r['P_'+cl]=[float((ox*wx+oy*wy)[mk].sum()/dn),float((px*wx+py*wy)[mk].sum()/dn)]
        r['scale']=[float(sum((((o-p)[ca|sh])**2).sum() for o,p in zip((ox,oy),pred(mats['ibm'],t,h,s)))) for s in SC]; out[str(t)]=r
    return dict(chip=chip,run=run,stamp=st,n=len(W),o=out)
if __name__=='__main__':
    todo=[(r['chip'],r['run']) for r in json.load(open('../look_up_jumps/turn_equation_rows.json'))]
    with mp.Pool(6) as p: V=p.map(one,todo,chunksize=3)
    er=[v for v in V if 'err' in v]; print('runs read',len(V)-len(er),'not read',len(er),sorted({(e['chip'],e['err']) for e in er})[:6]); V=[v for v in V if 'err' not in v]; json.dump(V,open('ibm_tug_rows.json','w')); dg=lambda c:np.sign(c)*np.degrees(np.sqrt(abs(c)))
    for c in list(T.L)+['six']:
        v=[x for x in V if x['chip']==c or(c=='six' and x['chip']!='phoenix')]
        if not v: continue
        print(c,'runs',len(v)); g=np.random.default_rng(1); ix=[g.integers(0,len(v),len(v)) for _ in range(600)]
        for cl in ('touching','shared'):
            s=[]
            for nm in ('ibm','shuffled'):
                M=np.array([[sum(x['o'][t][f'{nm}_{cl}'][k] for t in x['o'] if t!='60') for k in range(2)] for x in v]); b=[M[i,0].sum()/M[i,1].sum() for i in ix]; s.append(f"{nm} slope {M[:,0].sum()/M[:,1].sum():.2f} [{np.percentile(b,2.5):.2f}, {np.percentile(b,97.5):.2f}]")
            print(f'   {cl:9s}',' | '.join(s))
        S=np.array([sum(np.array(x['o'][t]['scale']) for t in x['o'] if t!='60') for x in v]); b=[SC[np.argmin(S[i].sum(0))] for i in ix]; print(f'   best multiplier on IBM zz {SC[np.argmin(S.sum(0))]:.1f} [{np.percentile(b,2.5):.1f}, {np.percentile(b,97.5):.1f}]')
        for t in ('10','20','30','60'):
            r=[]
            for cl in ('touching','shared','far'):
                q=np.array([x['o'][t]['P_'+cl] for x in v if t in x['o']]); l=q[:,0]-q[:,1]; bb=[l[g.integers(0,len(l),len(l))].mean() for _ in range(600)]; r.append(f'{cl}: seen {dg(q[:,0].mean()):+.1f} IBM {dg(q[:,1].mean()):+.1f} left {l.mean()*1e4:+.1f} [{np.percentile(bb,2.5)*1e4:+.1f}, {np.percentile(bb,97.5)*1e4:+.1f}]')
            print(f'   {t} us |',' | '.join(r))
