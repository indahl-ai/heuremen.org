# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.


import sys,numpy as np
from scipy.optimize import minimize
from multiprocessing import get_context
s=open('~/work/check_c/ring/pitch.py').read().replace("sys.path.insert(0,'~/work/seat/crystal/work')","sys.path.insert(0,'~/work/check_c/ring')"); exec(s[:s.index("p=pitch(S); print")])
star=sys.argv[1]; F0=F; fr0=int(round(F)); R_=np.arange(fr0-25,fr0+26); x_=(R_-fr0)/25.
def stretch(T,E=E,ex=(),K=K): return [(T[m].mean(0)[R_],m.sum()/2.75,np.mean(turn[m])) for m in [(ph==K)&(turn>=a_)&(turn<=b_)&~np.isin(turn,ex) for a_,b_ in E]]
def lor(c,w): return (w/2)**2/((R_-c)**2+(w/2)**2)
def fit(D,kind,starts=None):
    n=len(D); g=np.array([d[2] for d in D]); g=(g-g.mean())/np.ptp(g)
    def parts(v):
        w=np.exp(np.clip(v[0],-1,2.5)); fl=np.exp(v[1:1+n]); tl=v[1+n:1+2*n]; A=np.exp(np.clip(v[1+2*n:1+3*n],-8,4)); r=v[1+3*n:]
        if kind=='still': L=[a_*lor(r[0],w) for a_ in A]
        if kind=='slide': L=[a_*lor(r[0]+r[1]*g_,w) for a_,g_ in zip(A,g)]
        if kind=='two': B=np.exp(np.clip(r[2:],-8,4)); L=[a_*lor(r[0],w)+b_*lor(r[1],w) for a_,b_ in zip(A,B)]
        return [f_*np.exp(t_*x_)+l for f_,t_,l in zip(fl,tl,L)],A,r,w
    def cost(v): M=parts(v)[0]; r=parts(v)[2]; c=2*sum(d[1]*(np.log(m)+d[0]/m).sum() for d,m in zip(D,M)); return c+sum(100*max(0,abs(q-F0)-12)**2 for q in (r[:1] if kind!='two' else r[:2]))+(0 if kind!='slide' else 100*max(0,abs(r[1])-16)**2)
    base=np.r_[np.log(3.),[np.log(np.median(d[0])) for d in D],np.zeros(n),np.log([max(d[0][23:28].mean()-np.median(d[0]),.1) for d in D])]
    ex={'still':[[F0-2],[F0],[F0+2]],'slide':[[F0,0],[F0,5],[F0,-5]],'two':[[F0-3,F0+2]+[0]*n,[F0-4,F0]+[0]*n,[F0,F0+4]+[0]*n]}[kind]
    b=min((minimize(cost,np.r_[base,e],method='L-BFGS-B',options=dict(maxiter=300)) for e in ex),key=lambda z:z.fun); _,A,r,w=parts(b.x); return b.fun,A,r,w
def summ(D): s0=fit(D,'still'); s1=fit(D,'slide'); s2=fit(D,'two'); return s0[0]-s1[0],s1[2][1],s0[0]-s2[0],s0,s1,s2
def made(rg,A,c,w,sl=0,two=None):
    t0,t1=E[0][0],E[-1][1]; C=[]; el=np.array([(x+y)/2 for x,y in E])
    for (s_,cc),r in zip(on,slow):
        x=s_+np.arange(len(r))/N; tt=(x-a)/P; T_=np.floor(tt); k=np.clip(np.searchsorted([e[1]+1 for e in E],T_,side='right'),0,len(E)-1); inn=(T_>=t0)&(T_<=t1); on_=(((tt%1)*NB).astype(int)==K)&inn; n_=np.maximum(r*N,1); light=1
        for Ae,ce in ([(A,c)] if two is None else two):
            fp=ce+sl*((tt-(t0+t1)/2)/(el[-1]-el[0])); pha=2*np.pi*np.cumsum(fp)/N+np.cumsum(rg.normal(0,np.sqrt(2*np.pi*w/2*2/N),len(r)))+rg.uniform(0,6.28); share=np.sqrt(np.maximum(np.asarray(Ae)[k]*np.pi*max(w,1)/2/n_,0)); light=light+np.sqrt(2)*share*np.sin(pha)*on_
        C.append(rg.poisson(np.maximum(r*light,0)).astype(float))
    return stretch(specs(C))
def job(a_): kind,seed,A,c,w,extra=a_; rg=np.random.default_rng([77,seed]); D=made(rg,A,c,w,**extra); r=summ(D); q=np.array([d[0] for d in D]); return r[0],r[1],r[2],r[3][3],np.mean(r[3][1])
if __name__=='__main__':
    print('\n==',nm); D=stretch(S); r=summ(D); s0,s1,s2=r[3:]
    print('  windows',[int(round(d[1]*2.75)) for d in D],'| STILL at %.1f, %.1f wide, loudness %s'%(s0[2][0],s0[3],np.round(s0[1],2)))
    print('  SLIDE: %+.1f end to end, around %.1f, %.1f wide; better than still by %.1f'%(s1[2][1],s1[2][0],s1[3],r[0])); print('  TWO still notes %.1f and %.1f, %.1f wide, loudness %s and %s; better than still by %.1f'%(*s2[2][:2],s2[3],np.round(s2[1],2),np.round(np.exp(np.clip(s2[2][2:],-8,4)),2),r[2]))
    for i,(d,e) in enumerate(zip(D,E)): z=fit([(d[0],d[1],0.),(d[0],d[1],1.)],'still'); print('   turns %d-%d alone: ring at %.1f, loudness %.2f | power by beat %s'%(*e,z[2][0],z[1][0],' '.join('%d:%.1f'%(f_,p_) for f_,p_ in zip(R_[17:35],d[0][17:35]))))
    for ex in ([(30,),(27,),(27,30)] if star=='a' else [(24,),(28,),(24,28)]): q=summ(stretch(S,ex=ex)); print('   without turn',ex,'slide %+.1f, better by %.1f'%(q[1],q[0]))
    for f_ in (4,5,7,10):
        f=np.arange(int(F)-f_,int(F)+f_+2); print('   Seat way, box %d:'%f_,' '.join('%.1f'%v for v in pitch(S)))
    n=150
    with get_context('fork').Pool(6) as Q:
        for t,ex in (('STILL ring',{}),('SLIDE as fitted',dict(sl=s1[2][1])),('TWO still notes as fitted',dict(two=[(s2[1],s2[2][0]),(np.exp(np.clip(s2[2][2:],-8,4)),s2[2][1])]))):
            ref=s0 if not ex else (s1 if 'sl' in ex else s2); o=np.array(Q.map(job,[(t,i,ref[1],ref[2][0],ref[3],ex) for i in range(n)],chunksize=3)); print('  made, %s: slide read middle %+.1f, 95 in 100 %+.1f to %+.1f | slide beats still by as much as real: %d of %d | same, right way too %d | two notes beat still by as much: %d | slide better than two notes by as much as real (%.1f): %d | width back %.1f loud %.2f'%(t,np.median(o[:,1]),*np.percentile(o[:,1],(2.5,97.5)),(o[:,0]>=r[0]).sum(),n,((o[:,0]>=r[0])&(np.sign(o[:,1])==np.sign(r[1]))).sum(),(o[:,2]>=r[2]).sum(),r[0]-r[2],((o[:,0]-o[:,2])>=r[0]-r[2]).sum(),np.median(o[:,3]),o[:,4].mean()),flush=True)
