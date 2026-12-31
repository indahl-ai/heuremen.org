# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
import hs

import json,os,glob,sys,multiprocessing as mp,numpy as np
R=os.path.expanduser('~/repo/arxiv_one_readout/'); JB=[(d,c,k) for d in ('control_run','pairs_repeat') for c in ('fez','kingston','marrakesh') for k in (0,1)]; wr=lambda x:(x+180)%360-180
def xy(q): r,k=divmod(q,20); return (2*r,k) if k<16 else (2*r+1,(3 if r%2==0 else 1)+4*(k-16))
BN=((0,1.01),(1.01,2.5),(2.5,5),(5,99))
def one(a):
    d,c,k=a; f=f'{R}{d}/pairsraw_ibm_{c}_copy{k}.npz'
    if not os.path.exists(f): return dict(job=a,err='missing')
    J=json.load(open(f'{R}{d}/pairsjob_ibm_{c}_copy{k}.json')); z=np.load(f); M=J['meta']; n=156; g=np.random.default_rng(1)
    sq=lambda x:x.reshape(x.shape[0],-1) if x.ndim>2 else x
    cal={m['state']:sq(z[f'c_{i}']) for i,m in enumerate(M) if m['arm']=='CAL'}; m0,m1=cal['0'].mean(0),cal['1'].mean(0); dd=m1-m0; sep=abs(dd)/np.sqrt((abs(cal['0']-m0)**2).mean(0)/2); fin0=sq(z[[x for x in z.files if x.startswith('fin_')][0]]); w=fin0.shape[1]; S=J['S']
    order=[q for p in J['pairs'] for q in p]+list(J['singles']); assert w==len(order),(w,len(order)); ix={q:i for i,q in enumerate(order)}; col=lambda q:ix[q]; P=[p for p in J['pairs'] if sep[p[0]]>3 and sep[p[1]]>3 and not set(p)&hs.held(c)]
    par={}
    for i,m in enumerate(M):
        if m['arm']!='P': continue
        x=sq(z[f'fin_{i}']); s=np.stack([np.where(((x[:,col(q)]-m0[q])*np.conj(dd[q])).real/abs(dd[q])**2>.5,-1,1) for p in P for q in p],1).astype(np.int8); par[m['mode'],m['N'],m['K'],m['setting']]=(s[:,0::2]*s[:,1::2]).astype(np.float32)
    H={}
    for key in sorted({k[:3] for k in par}): e={s:par[key+(s,)].mean(0) for s in ('XX','YY','XY','YX')}; H[key]=(e['XX']-e['YY'])/2-1j*(e['XY']+e['YX'])/2
    ref=abs(H['D',0,39]); ok=ref>.5; D=np.array([[min(np.hypot(*(np.array(xy(a))-xy(b))) for a in p for b in q) for q in P] for p in P]); iu=np.triu_indices(len(P),1); W={}
    for key in H:
        for sh in (0,1):
            N=np.zeros(4);V=np.zeros(4)
            for s,wt in (('XX',-H[key].imag),('YY',H[key].imag),('XY',-H[key].real),('YX',-H[key].real)):
                x=par[key+(s,)]
                if sh: x=np.stack([x[g.permutation(len(x)),i] for i in range(x.shape[1])],1)
                v=(x-x.mean(0))[:,ok]; wo=wt[ok]; C=v.T@v/(len(v)-1); io=np.triu_indices(ok.sum(),1); dq=D[np.ix_(ok,ok)][io]; ww=np.outer(wo,wo)[io]
                for j,(l,h) in enumerate(BN): mk=(dq>l)&(dq<=h); N[j]+=(C[io]*ww)[mk].sum(); V[j]+=(ww[mk]**2).sum()
            W[f'{key[0]}{key[1]}k{key[2]}s{sh}']=(N/np.maximum(V,1e-9)).tolist()
    t=lambda m,N,K:np.degrees(np.angle(H[m,N,K]/H['D',N,39])); return dict(job=a,n=int(ok.sum()),ref=ref.tolist(),t2=t('M',2,39)[ok].tolist(),t4=t('M',4,39)[ok].tolist(),t1=t('M',4,1)[ok].tolist(),l2=np.log(abs(H['M',2,39]/H['D',2,39]))[ok].tolist(),l4=np.log(abs(H['M',4,39]/H['D',4,39]))[ok].tolist(),l41=np.log(abs(H['M',4,1]/H['D',4,39]))[ok].tolist(),fade=np.log(abs(H['D',4,39])/ref)[ok].tolist(),W=W,L=J['L_dt'],pairs=[P[i] for i in np.where(ok)[0]])
if __name__=='__main__':
    with mp.Pool(4) as p: X=p.map(one,JB,chunksize=1)
    json.dump(X,open('bell_rows.json','w')); g=lambda s:np.random.default_rng(s); ci=lambda x,f=np.median:[np.percentile([f(r.choice(x,len(x))) for _ in range(1000)],[2.5,97.5]).round(3).tolist() for r in (g(1),g(2))]
    for x in X:
        if 'err' in x: print(x['job'],x['err']); continue
        a,b,o=np.array(x['t2']),np.array(x['t4']),np.array(x['t1']); m=abs(2*a)<150; r=wr(b-2*a); print(x['job'],'pairs',x['n'],f"known-good coherence {np.median(x['ref']):.2f}",f"| LIGHT turn: 2 pulses {np.median(a):+.1f}, 4 predicted {2*np.median(a):+.1f}, seen {np.median(b):+.1f} {ci(b)[0]}; pair by pair corr {np.corrcoef(2*a[m],b[m])[0,1]:.2f}, slope {np.sum(2*a[m]*b[m])/np.sum(4*a[m]**2):.2f}, typical miss {np.median(abs(r)):.1f}; one far qubit lit {np.median(o):+.1f} | TIME ln beyond clock: 2 {np.median(x['l2']):+.4f}, 4 {np.median(x['l4']):+.4f} {ci(np.array(x['l4']))[0]}, one lit {np.median(x['l41']):+.4f}; clock fade {np.median(x['fade']):+.3f}")
    G=[x for x in X if 'err' not in x]; dg=lambda c:np.sign(c)*np.degrees(np.sqrt(abs(c)))
    for c in ('fez','kingston','marrakesh','all'):
        print('WAVE between separate pairs,',c)
        for key in ('D0k39','D2k39','D4k39','M2k39','M4k39','M4k1'):
            v=np.array([x['W'][key+'s0'] for x in G if c in(x['job'][1],'all')]); s=np.array([x['W'][key+'s1'] for x in G if c in(x['job'][1],'all')]); print('  ',key,' | '.join(f"{n} {v[:,j].mean()*1e4:+6.1f} {ci(v[:,j]*1e4,np.mean)[0]} {dg(v[:,j].mean()):+.1f}deg" for j,n in enumerate(('touching','1-2.5','2.5-5','beyond 5'))),'| shuffled',(s.mean(0)*1e4).round(1).tolist())
