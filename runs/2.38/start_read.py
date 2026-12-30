# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
"""S74, the read: does the neutrino's beat start at zero when the nucleus breaks? Each beat's cos(turn) becomes cos(turn + start). PLUS means the beat is already past zero at the break: it runs EARLY. MINUS means it starts late.
Fit: start_size.py's models. Let go: each beat's size and depth, the reactors' output, backgrounds. Scatter: from the expected count. Six rows: slow beat by JUNO, KamLAND, both; quick beat by Daya Bay, JUNO, both. The size is let go on a grid with a parabola through its lowest three steps. The mass order can be turned over.
JUNO alone on the slow beat is given the quick beat's size from Daya Bay (print).
modes: bars N (made-up scattered counts with no start: sets each row's own bar, the cost 95 in 100 of them stay under) | worlds N (fresh sets, start laid at 0, +.3 and -.3: scores the bars) | signs (perfect counts, start laid both ways in both mass orders: Daya Bay and both together must hand it back, and it must cost every quick row under .5; read runs this first and stops if one doesn't) | read HASH (refuses unless S74_START_PASS.txt, written by second check, holds the page's hash and this file's)
REPRODUCE: cd ~/work/second check/s74; NW=8 ~/repo/qvenv/bin/python -I -W ignore start_read.py bars 400; NW=8 ~/repo/qvenv/bin/python -I -W ignore start_read.py worlds 200"""
import os,sys,json,hashlib
for k in('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','VECLIB_MAXIMUM_THREADS'): os.environ[k]='1'
import numpy as np; from multiprocessing import Pool
HERE=os.path.dirname(os.path.abspath(__file__)); HO=os.path.expanduser('~/repo/DISCO/holes/'); A_=sys.argv; sys.argv=['x','none']
def load(f): d={'__file__':HO+f,'__name__':'x'}; exec(compile(open(HO+f).read(),f,'exec'),d); return d
N=load('ah36_neutrino_beat.py'); J=load('ah36_juno_size.py'); sys.argv=A_; O=J['O']; E=J['E']; NB=J['NB']
S=np.round(np.concatenate([np.arange(-3.1,-1.,.3),np.arange(-1.,1.001,.05),np.arange(1.3,3.2,.3)]),3); Z0=int(np.abs(S).argmin())
src=open(HO+'ah36_juno_size.py').read(); i=src.index('def prob('); j=src.index('def widen('); s=src[i:j]; assert s.count('np.cos(m * k)')==1
s=s.replace('def prob(','def probs(aq, as_, ').replace('f = lambda m, d: .5 * (1 - np.exp(-d * np.abs(m) * k) * np.cos(m * k))','f = lambda m, a: .5 * (1 - np.cos(m * k + a))').replace('f(m31, dq)','f(m31, aq)').replace('f(m31 - m21, dq)','f(m31 - m21, aq)').replace('f(m21, ds)','f(m21, as_)').replace('dq, ds, ',''); G={'np':np,'E':E,'O':O}; exec(s,G); BE=J['BEST']
def jsig(aq,as_,**k): p={**BE,**k}; return J['R0']@sum(J['FL'][c]*G['probs'](aq,as_,L,**p) for c,L in enumerate(J['LS']))
def low(c,x,ax=-1):
    c=np.moveaxis(c,ax,-1); i=c.argmin(-1); e=(i==0)|(i==c.shape[-1]-1); q=np.clip(i,1,c.shape[-1]-2)[...,None]; t=lambda k:np.take_along_axis(c,q+k,-1)[...,0]; a,b,d=t(-1),t(0),t(1); h=a-2*b+d; u=np.where(h>1e-12,.5*(a-d)/np.where(h>1e-12,h,1),0.); u=np.clip(u,-1,1); m=np.where(e,c.min(-1),b-.25*(a-d)*u); return m,np.where(e,x[i],x[q[...,0]]+u*(x[1]-x[0])),e
MS=np.arange(3.0e-5,13.01e-5,.1e-5); MQ=np.arange(1.0e-3,4.6e-3,.02e-3); DEP=np.arange(.20,.42,.02); MJ=np.arange(1.6e-3,3.6e-3,.02e-3)
class Row: pass
def setup(order):
    R=Row(); R.order=order; q0=2.509e-3 if order>0 else 2.482e-3; b=J['build']('both',order); keep=b['J'][:,[2,3,4]+list(range(5,b['J'].shape[1]))]; V=np.diag(b['base']+J['B2'])+J['CS']+keep@keep.T+np.eye(NB)*1e-9; R.L=np.linalg.cholesky(np.linalg.inv(V)).T; R.b=b; R.q0=q0

    def tri(f): a,c,d=f(0.),f(np.pi/2),f(np.pi); return (a+d)/2,(a-d)/2,c-(a+d)/2
    pj=((np.arange(-.12e-3,.1201e-3,.02e-3))); R.JS=np.array([[[tri(lambda a:R.L@jsig(0.,a,dmsq21=m,sinsq12=t,dmsq31=order*(q0+dq))) for dq in pj] for t in DEP] for m in MS[::2]]); R.pj=(pj/6e-5)**2
    R.JQ=np.array([[[tri(lambda a:R.L@jsig(a,0.,dmsq21=m,sinsq12=t,dmsq31=order*q)) for m in np.arange(7.0e-5,7.81e-5,.1e-5)] for t in DEP[3:9]] for q in MJ]); return R
def quad(T,w,n):
    U=np.stack([np.ones(len(S)),np.cos(S),np.sin(S)],1); g=np.einsum('...ib,...jb->...ij',T,T,optimize=True); h=np.einsum('...ib,b->...i',T,w,optimize=True); return np.einsum('si,...ij,sj->...s',U,g,U,optimize=True)-2*np.einsum('si,...i->...s',U,h,optimize=True)+w@w
def dstep(c,ax): return low(c,np.arange(c.shape[ax])*1.,ax)[0]
damp0=N['damp']
def dayab():
    D=N['Daya'](dm=np.array([2.519e-3]),dg=np.array([0.])); T=np.array([[(N.__setitem__('damp',(lambda a:lambda phi,d,e=None:np.cos(phi+a))(a)),D.beat(m,0.))[1] for a in(0.,-np.pi/2)] for m in MQ]); N['damp']=damp0; return D,T
def kam():
    K=N['Kam'](dm=MS[::2],dg=np.array([0.])); M=N['smear'](K.blur); C=[]
    for a in S: N['damp']=(lambda a:lambda phi,d,e=None:np.cos(phi+a))(a); C.append(np.array([[N['klbeat'](m,0.,K.sh,M=M)] for m in K.dm])*N['FREE']*K.size)
    N['damp']=damp0; return K,C
def fits(nj,nd,nk,R):
    w=R.L@nj; o={}
    c=quad(R.JS,w,nj)+R.pj[None,None,:,None]; c=dstep(c,2); js=dstep(c,1); m,x,e=low(js,MS[::2],0); o['slow, JUNO']=(m,x,e)
    ks=[]
    for a,C in zip(S,KC): K.C=C; ks.append(K.fit(nk)[0][:,0])
    ks=np.array(ks).T; m,x,e=low(ks,MS[::2],0); o['slow, KamLAND']=(m,x,e); m,x,e=low(js+ks,MS[::2],0); o['slow, both']=(m,x,e)
    y=nd-DN; X=-.5*DD.no[None,None]*(1-(np.cos(S)[:,None,None]*DT[None,:,0]-0-np.sin(S)[:,None,None]*DT[None,:,1])); XI=X@DD.I; xy=XI@y; xx=(XI*X).sum(-1); am=np.maximum(xy/xx,0); db=(y@DD.I@y-2*am*xy+am**2*xx).T; db=db if R.order>0 else db[:,FL]; m,x,e=low(db,MQ,0); o['quick, Daya Bay']=(m,x,e)
    c=quad(R.JQ,w,nj); jq=dstep(dstep(c,2),1); m,x,e=low(jq,MJ,0); o['quick, JUNO']=(m,x,e)
    sh=.3036*7.388e-5*(1 if R.order>0 else -1); f=np.array([np.interp(MJ-sh,MQ,db[:,k]) for k in range(len(S))]).T; fine=np.arange(1.6e-3,3.58e-3,.004e-3)
    from scipy.interpolate import CubicSpline; m,x,e=low(CubicSpline(MJ,jq,axis=0)(fine)+CubicSpline(MJ,f,axis=0)(fine),fine,0); o['quick, both']=(m,x,e); return o
FL=[int(np.abs(S+v).argmin()) for v in S]
P3,M3=[int(np.abs(S-v).argmin()) for v in(.3,-.3)]
def summ(o,bar=None):
    r={}
    for k,(m,x,e) in o.items(): i=m.argmin(); d=m-m.min(); ok=np.flatnonzero(d<=max(3.84,(bar or {}).get(k,0))); r[k]=(float(S[i]),float(S[ok[0]]),float(S[ok[-1]]),float(d[Z0]),float(x[i]),bool(e[i]),float(x[Z0]),bool(ok[0]==0 or ok[-1]==len(S)-1),{0.:float(d[Z0]),.3:float(d[P3]),-.3:float(d[M3])})
    return r
def lay(a,seed,R,scatter=True):
    g=np.random.default_rng([74,seed,int(100*a)+500]); b=R.b; k=b['J'].shape[1]; z=np.zeros(k); z[2:14]=g.normal(size=12); z[[i+5 for i,x in enumerate(J['M'].bkg_names) if x in J['M'].free_bkg_rate]]=0; bg=J['BG'].sum(0); mu=jsig(a,a,dmsq31=R.order*R.q0)+bg+J['Lc']@g.normal(size=NB)+np.sqrt(J['B2'])*g.normal(size=NB)+b['J']@z; nj=g.poisson(np.maximum(mu,.01))-bg
    q=R.q0-R.order*.3036*7.388e-5; N['damp']=lambda phi,d,e=None:np.cos(phi+R.order*a); yd=DN-DD.no*.0851/2*(1-DD.beat(q,0.)); nd=yd+DD.L0@g.normal(size=234); N['damp']=lambda phi,d,e=None:np.cos(phi+a); nk=K.lay(.8457,7.388e-5,0.,g); N['damp']=damp0; return nj.astype(float),nd,nk
DD,DT=dayab(); DN=DD.no*(1-DD.p21); K,KC=kam(); RN=setup(1); RI=setup(-1) if A_[1:2] in(['read'],['signs']) else None
def signs():
    ok=True
    for t,R in(('normal order',RN),('upside down',RI)):
        for a in(.3,-.3):
            nj=jsig(a,a,dmsq31=R.order*R.q0); N['damp']=lambda phi,d,e=None:np.cos(phi+R.order*a); nd=DN-DD.no*.0851/2*(1-DD.beat(R.q0-R.order*.3036*7.388e-5,0.)); N['damp']=damp0; q=summ(fits(nj,nd,K.lay(.8457,7.388e-5,0.,np.random.default_rng(1)),R)); v={k:q[k][0] for k in('quick, Daya Bay','quick, both')}; c={k:q[k][8][a] for k in('quick, Daya Bay','quick, JUNO','quick, both')}; good=all(abs(x-a)<.051 for x in v.values()) and max(c.values())<.5; ok&=good
            print('  signs, %s, laid %+.1f: '%(t,a)+' | '.join('%s best %+.2f'%x for x in v.items())+' | cost of the laid start: '+', '.join('%s %.2f'%x for x in c.items())+('' if good else ' | WRONG'),flush=True)
    return ok
def job(a): return a[0],summ(fits(*lay(*a,RN),RN))
if __name__=='__main__':
    print(__doc__); NW=int(os.environ.get('NW',6))
    ROW=['slow, JUNO','slow, KamLAND','slow, both','quick, Daya Bay','quick, JUNO','quick, both']; BF=HERE+'/start_bar.json'
    if A_[1]=='bars':
        with Pool(NW) as P: o=[r for _,r in P.map(job,[(0.,10000+i) for i in range(int(A_[2]))],chunksize=2)]
        bar={k:round(float(np.percentile([r[k][3] for r in o],95)),2) for k in ROW}; json.dump(bar,open(BF,'w')); print('\nBARS, from %s sets with no start'%A_[2]); [print('  %-16s %.2f'%(k,bar[k])) for k in ROW]
    elif A_[1]=='worlds':
        n=int(A_[2]); bar=json.load(open(BF)); o={}
        with Pool(NW) as P:
            for a in(0.,.3,-.3): o[a]=[r for _,r in P.map(job,[(a,i) for i in range(n)],chunksize=2)]
        for a in o:
            print('\n===== start laid %+.1f on both beats, %d fresh scattered sets'%(a,n))
            for k in ROW: q=np.array([r[k][:8] for r in o[a]],float); c=np.array([r[k][8][a] for r in o[a]]); w=max(3.84,bar[k]); print('  %-16s found, middle %+.2f, 95 of 100 %+.2f to %+.2f | laid start inside the range %3.0f of 100 at 3.84, %3.0f at the bar %.1f | told from no start %3.0f of 100 at 3.84, %3.0f at the bar | stops at an edge of size %.0f of 100'%(k,np.median(q[:,0]),*np.percentile(q[:,0],(2.5,97.5)),100*np.mean(c<=3.84),100*np.mean(c<=w),w,100*np.mean(q[:,3]>3.84),100*np.mean(q[:,3]>w),100*q[:,5].mean()))
    elif A_[1]=='signs': assert signs(),'a laid start did not come back'
    elif A_[1]=='read':
        h=lambda p:hashlib.sha256(open(p,'rb').read()).hexdigest()[:16]; pg,me=h(HO+'S74_START_ANGLE_SIZE_RESULT.md'),h(os.path.abspath(__file__)); pf=[p for p in(HERE+'/S74_START_PASS.txt',HO+'S74_START_PASS.txt') if os.path.exists(p)]; assert len(A_)>2 and A_[2]==pg and pf and pg in open(pf[0]).read() and me in open(pf[0]).read(),'refused: no pass file from second check with the page %s and this reader %s'%(pg,me)
        assert signs(),'refused: a laid start did not come back, so a sign is wrong'
        bar=json.load(open(HERE+'/start_bar.json')); nj=J['I'].nobs.astype(float)-J['BG'].sum(0); assert abs(J['I'].nobs.sum()-8294)<.5; nd=DD.n-DD.bg; nk=N['SEEN'].astype(float)
        for t,R in(('normal order',RN),('upside down',RI)):
            print('\n===== '+t); o=fits(nj,nd,nk,R)
            for k,(b,lo,hi,z,x,e,x0,es,_) in summ(o,bar).items(): print('  %-16s best start %+.2f, 95 in 100 range %+.2f to %+.2f%s | zero worse by %.2f (no-start sets pass %.1f 5 times in 100) | size %.4g, with no start %.4g%s'%(k,b,lo,hi,' (runs off the scale)' if es else '',z,bar[k],x,x0,' | SIZE STOPS AT AN EDGE' if e else '')); print('      cost by start: '+' '.join('%+.2f:%.1f'%(a,v) for a,v in list(zip(S,o[k][0]-o[k][0].min()))[::2]))
        print('\n===== JUNO, each energy step left out in turn (normal order)'); V0=np.linalg.inv(RN.L.T@RN.L); out=[]
        for q in range(NB):
            V=V0.copy(); V[q,q]+=1e9; L=np.linalg.cholesky(np.linalg.inv(V)).T; T=np.linalg.solve(RN.L,np.eye(NB)); r=Row(); r.__dict__.update(RN.__dict__); r.L=L; r.JS=RN.JS@(L@T).T; w=L@nj; c=quad(r.JS,w,nj)+RN.pj[None,None,:,None]; m,x,e=low(dstep(dstep(c,2),1),MS[::2],0); d=m-m.min(); out.append((S[m.argmin()],d[Z0]))
        out=np.array(out); print('  slow beat: best start runs %+.2f to %+.2f; zero worse by %.2f to %.2f'%(out[:,0].min(),out[:,0].max(),out[:,1].min(),out[:,1].max())); print('  '+' '.join('%.2f:%+.2f/%.1f'%(J['I'].bin_edges[q:q+2].mean(),*out[q]) for q in range(NB)))
