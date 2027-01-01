# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import sys,numpy as np
NS=np.array([1,2,3,4,6,9.]);EN=NS[:5];S2=(EN**2).sum();rng=np.random.default_rng(20261230)
deg=lambda z:np.degrees(np.angle(z))
wrap=lambda x:(x+180)%360-180
def load(f,out=()):
    D={}; A=np.load(f); A={k:A[k] for k in A.files}; h={k:A[k]/1e5 for k in('half_a_re','half_a_im','half_b_re','half_b_im','err_per_half')}
    for i in range(len(A['run'])):
        if str(A['run'][i]) in out: continue
        k=(str(A['chips'][A['chip'][i]]),int(A['run'][i]),int(A['qubit'][i]))
        d=D.setdefault(k,{'us':float(A['pulse_us'][i])})
        d[('pulses' if A['pulses'][i] else 'wait_us',float(A['value'][i]))]=(complex(h['half_a_re'][i],h['half_a_im'][i]),complex(h['half_b_re'][i],h['half_b_im'][i]),float(h['err_per_half'][i]))
    K=[k for k in D if len(D[k])==11]
    z=lambda a,v:np.array([[D[k][(a,x)][:2] for x in v] for k in K]) ; e=lambda a,v:np.array([[D[k][(a,x)][2] for x in v] for k in K])
    return dict(K=K,us=np.array([D[k]['us'] for k in K]),P=z('pulses',NS),eP=e('pulses',NS),W=z('wait_us',[0,10,20,30.]),eW=e('wait_us',[0,10,20,30.]),dropped_incomplete=len(D)-len(K))
def turns(P,eP,W,eW,us,snr=4,slope=150):
    ""
    pc,wc=P.mean(2),W.mean(2)
    need=np.ceil(9*us/10).astype(int)+1
    use=np.arange(4)[None]<need[:,None]
    ok=(np.abs(pc)/(eP/2**.5)>=snr).all(1)&((np.abs(wc)/(eW/2**.5)>=snr)|~use).all(1)
    st=deg(wc[:,1:]/wc[:,:-1]); ok&=((np.abs(st)<=slope)|~use[:,1:]).all(1)
    wp=np.concatenate([deg(wc[:,:1]),deg(wc[:,:1])+np.cumsum(st,1)],1)
    n=len(us);T=np.zeros((n,2,6));Tc=np.zeros((n,6));wh=wp[:,None,:]+deg(W/wc[:,:,None]).transpose(0,2,1)
    def at(w,t):
        i=np.minimum((t//10).astype(int),2);f=t/10-i;r=np.arange(n);return w[r,...,i]*(1-f if w.ndim==2 else (1-f)[:,None])+w[r,...,i+1]*(f if w.ndim==2 else f[:,None])
    num=np.zeros(n);den=0
    for j,N in enumerate(NS):
        raw=deg(pc[:,j])-at(wp,N*us);pred=N*num/den if den else 0*num
        Tc[:,j]=pred+wrap(raw-pred)
        if N<9:num=num+N*Tc[:,j];den+=N*N
        base=at(wh,N*us)
        for h in(0,1):
            T[:,h,j]=Tc[:,j]+wrap(deg(pc[:,j])+deg(P[:,j,h]/pc[:,j])-base[:,h]-Tc[:,j])
    return T,Tc,ok
def E(T):return (T[...,:5]*EN).sum(-1)/S2
def errE(P,eP,W,eW,us):
    ""
    a=np.degrees(eP[:,:5]/np.abs(P.mean(2))[:,:5]);b=np.degrees(eW/np.abs(W.mean(2)));v=(EN**2*a**2).sum(1)/S2**2
    C=np.zeros((len(us),4))
    for N in EN:
        t=N*us;i=np.minimum((t//10).astype(int),2);f=t/10-i;r=np.arange(len(us));C[r,i]+=N*(1-f)/S2;C[r,i+1]+=N*f/S2
    return np.sqrt(v+(C**2*b**2).sum(1))
def patch(q):
    r,k=divmod(q,20);x=k if k<16 else (3 if r%2==0 else 1)+4*(k-16);return r//2*4+x//4
def sums(pick,sg,T,mode,cut=0):
    ""
    w=pick if mode=='all' else np.where((np.abs(pick)>=cut)&(np.abs(pick)>3*sg),np.sign(pick),0)
    e=E(T);return np.stack([w*T[:,5],w*9*e,w*(T[:,5]-T[:,4])/3,w*e]),(w!=0)
def low(S):
  with np.errstate(all="ignore"):return 100*(1-S[0]/S[1]),100*(1-S[2]/S[3])
def boot(S,chip,cl,B=4000):
    ""
    out={};pool=np.zeros((B,4));ch=[]
    for c in sorted(set(chip)):
        m=chip==c;u,inv=np.unique(cl[m],return_inverse=True);A=np.stack([np.bincount(inv,s[m],len(u)) for s in S],1)
        d=rng.multinomial(len(u),np.ones(len(u))/len(u),B)@A;pool+=d;l=np.stack(low(d.T));ch.append(l);out[c]=l
    out['pooled']=np.stack(low(pool.T));out['mean of 7']=np.nanmean(ch,0);return out
def table(S,used,chip,pat,q,title,rec):
    print('\n'+title);bp,bq=boot(S,chip,pat),boot(S,chip,q);pts=[]
    for c in sorted(set(chip))+['pooled','mean of 7']:
        if c=='mean of 7':p=np.mean(pts,0);n=''
        else:
            m=(chip==c) if c!='pooled' else np.ones(len(chip),bool);p=np.array(low(S[:,m].sum(1)));n='%d readings, %d qubits'%(used[m].sum(),len({(a,b) for a,b in zip(chip[m&used],q[m&used])}))
            if c!='pooled':pts.append(p)
        r=[]
        for i in(0,1):
            iv=[np.nanpercentile(b[c][i],[2.5,97.5]) for b in(bp,bq)];iv=max(iv,key=lambda x:x[1]-x[0]);r+=[p[i],*iv]
        rec.setdefault(title,{})[c]=[round(float(x),2) for x in r]
        print('  %-11s at nine %6.1f%% low (%6.1f to %6.1f)   last three alone %6.1f%% low (%6.1f to %6.1f)   %s'%(c,*r,n))
def run(d,label,quiet=False,snr=4):
    T,Tc,ok=turns(d['P'],d['eP'],d['W'],d['eW'],d['us'],snr=snr)
    K=[k for k,o in zip(d['K'],ok) if o];T,Tc=T[ok],Tc[ok];sg=errE(d['P'],d['eP'],d['W'],d['eW'],d['us'])[ok]
    chip=np.array([k[0] for k in K]);rn=np.array([k[1] for k in K]);q=np.array([k[2] for k in K]);pat=np.array([patch(x) for x in q])
    Eh=E(T);Eb=E(Tc);R={}
    def split(mode,cut=0):
        a,u=sums(Eh[:,0],sg,T[:,1],mode,cut);b,v=sums(Eh[:,1],sg,T[:,0],mode,cut);return a+b,u|v

    blk={}
    for i,(c,r,x) in enumerate(K):blk.setdefault((c,r//10,x),[]).append(i)
    oth=np.zeros(len(K));os_=np.full(len(K),np.inf)
    for v in blk.values():
        if len(v)>1:
            for i in v:
                o=[j for j in v if j!=i];oth[i]=Eb[o].mean();os_[i]=np.sqrt((sg[o]**2/2).sum())/len(o)
    def other(mode,cut=0):return sums(oth,os_,Tc,mode,cut)
    def old(mode,cut=0):return sums(Eb,sg/2**.5,Tc,mode,cut)
    res={}
    for nm,f in(('half shots',split),('other repeats',other),('OLD WAY, same shots',old)):
        for t,a in(('all',('all',)),('big, 3 deg or more',('big',3)),('big, 10 deg or more',('big',10))):
            S,u=f(*a);res[nm+' | '+t]=low(S.sum(1))
            if not quiet:table(S,u,chip,pat,q,label+' | '+nm+' | '+t,R)
    if not quiet:
        print('\nkept',len(K),'of',len(ok),'| turns past 180 at nine:',int((np.abs(Tc[:,5])>180).sum()),{c:int((np.abs(Tc[chip==c,5])>180).sum()) for c in sorted(set(chip))})
    return res,R,dict(K=K,T=T,Tc=Tc,sg=sg,Eh=Eh,Eb=Eb,chip=chip,run=rn,q=q,pat=pat,ok=ok)
if __name__=='__main__':
    d=load(sys.argv[1],sys.argv[2:]);print('rows',len(d['K']),'incomplete',d['dropped_incomplete'])
    res,R,x=run(d,'REAL')
    print('\nwith 8 errors on every arrow:');[print('  %-45s at nine %.1f, last three %.1f'%(k,*v)) for k,v in run(d,'',True,8)[0].items()]
