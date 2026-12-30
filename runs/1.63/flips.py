# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
None
import json,os,numpy as np
B=os.path.expanduser('~/repo/heuremen.org/experiments/2026-10-22-dd-run/'); g=np.random.default_rng(11); d2=np.degrees; NS=np.array([2,4,8,16]); CH=('fez','kingston','marrakesh')
X={'fez':{84,86,144},'kingston':{84,86,144},'marrakesh':{84,86,144,13,15,111,113,115,119}}
wrap=lambda a:(a+180)%360-180
def load(c):
    J=json.load(open(B+f'job_dd_ibm_{c}.json')); z=np.load(B+f'raw_dd_ibm_{c}.npz'); S=J['info']['S']; O={}
    for i,m in enumerate(J['meta']):
        a=z[f'fin_{i}']; assert a.shape==(4000,20)
        v=np.array([(1.-2*((a[:,19-q//8]>>(q%8))&1)).mean() for q in S]); O.setdefault((m['dd'],m['mode'],m['N'],m['copy'],m['setting'][0]),[]).append(v)
    assert all(len(v)==1 for v in O.values()) and len(O)==72
    return S,J['info'],lambda dd,mode,N,cp=(0,1),off=0: np.mean([O[dd,mode,N,k,'X'][0]-off+1j*(O[dd,mode,N,k,'Y'][0]) for k in cp],0)
TH=np.arange(-90,90,.05)
def turn(zM,zD,e,N):
    None
    ph=d2(np.angle(zM*np.conj(zD))); s=d2(np.sqrt((e/np.maximum(abs(zM),e))**2+(e/np.maximum(abs(zD),e))**2))
    C=(2*(1-np.cos(np.radians(ph[:,None,:]-TH[None,:,None]*N)))/np.radians(s)[:,None,:]**2).sum(2); k=C.argmin(1); t=TH[k]; ch=C.min(1); se=1/np.sqrt((N**2/s**2).sum(1))
    far=abs((TH[None]-t[:,None]+90)%180-90)>np.maximum(6*se,2)[:,None]; gap=np.where(far,C,1e9).min(1)-ch
    r=wrap(ph-t[:,None]*N); t=t+(r*N/s**2).sum(1)*se**2; return t,se,ch,gap,ph,s
def frac(a,sa,b,sb,how):
    if how=='even': return (a*b).sum()/(a*a).sum()
    if how=='shot':
        F=np.linspace(-1.5,1.5,1201); return F[(((b[:,None]-F*a[:,None])**2)/(sb[:,None]**2+(F*sa[:,None])**2)).sum(0).argmin()]
    k=abs(a)>5*sa; return np.median(b[k]/a[k])
def rng(fn,n,B_=2000): v=[fn(g.integers(0,n,n)) for _ in range(B_)]; return np.percentile(v,[2.5,97.5]).round(3)
if __name__=='__main__':
    P={}
    for c in CH:
        S,I,Z=load(c); S=np.array(S); e=1/np.sqrt(8000); get=lambda dd,cp=(0,1),off=0,Ns=NS: turn(np.array([Z(dd,'M',N,cp,off) for N in Ns]).T,np.array([Z(dd,'D',N,cp,off) for N in Ns]).T,e*np.sqrt(2/len(cp)),np.array(Ns,float))
        a,sa,ca,ga,pa,_=get('off'); b,sb,cb,gb,pb,sp=get('on'); keep=np.array([q not in X[c] for q in S]); n=len(S)
        print(f"\n##### {c}: window {I['L_dt']}, quarters {I['d1']}/{I['d2']}/{I['d3']}, flip {I['g_dt']} (units of 4 ns). An even push would leave {(2*I['d1']-I['d2'])/I['L_dt']:+.3f} | turn known without a rival (gap 9): off {(ga>9).sum()}, on {(gb>9).sum()} of {n}")
        print(f'  turn a pulse, size, middle: flips off {np.median(abs(a)):.2f}, on {np.median(abs(b)):.2f} | over 5 errors: off {(abs(a)>5*sa).sum()}, on {(abs(b)>5*sb).sum()} | chi-square a neighbor (3 free), middle: off {np.median(ca):.1f}, on {np.median(cb):.1f}')
        for lab,k in(('every seat in',keep|True),('set-aside out',keep)):
            print(f'  {lab} {k.sum()}: left with flips on, '+' | '.join(f'{h} {frac(a[k],sa[k],b[k],sb[k],h):+.3f} {rng(lambda i:frac(a[k][i],sa[k][i],b[k][i],sb[k][i],h),k.sum())}' for h in('even','shot','middle')))
        big=np.argsort(-abs(a))
        for cut in(1,3,5,10): k=np.ones(n,bool); k[big[:cut]]=0; print(f'    without the {cut} biggest turners: even {frac(a[k],sa[k],b[k],sb[k],"even"):+.3f}, shot {frac(a[k],sa[k],b[k],sb[k],"shot"):+.3f}')
        k=(abs(a)>5*sa)&(ga>9); op=k&(a*b<0); sm=k&(a*b>0); cl=abs(b)>3*sb
        print(f'  clear turners {k.sum()}: other way with flips on {op.sum()} (clearly {(op&cl).sum()}), same way {sm.sum()} (clearly {(sm&cl).sum()})'); print('    clearly the same way:',[(int(S[i]),round(a[i],2),round(b[i],2)) for i in np.where(sm&cl)[0]])
        f=frac(a,sa,b,sb,'middle'); r=(b-f*a)/np.sqrt(sb**2+(f*sa)**2); o=[i for i in np.argsort(-abs(b-f*a)) if abs(r[i])>5]; print(f'  off the line (at the middle fraction {f:+.3f}) by over 5 errors: {len(o)}; biggest:',[(int(S[i]),'off %.2f on %.2f foretold %.2f'%(a[i],b[i],f*a[i])) for i in o[:14]])
        A=np.vstack([a,np.ones(n)]).T; w=np.linalg.lstsq(A,b,rcond=None)[0]; sh=[frac(a,sa,b[g.permutation(n)],sb,'even') for _ in range(2000)]; print(f'  a turn added to all alike: {w[1]:+.3f} deg a pulse, slope then {w[0]:+.3f} | names shuffled: {np.percentile(sh,[2.5,97.5]).round(3)} | rank match {np.corrcoef(np.argsort(np.argsort(a)),np.argsort(np.argsort(b)))[0,1]:+.2f}')
        for cp in((0,),(1,)): a1,s1,*_=get('off',cp); b1,t1,*_=get('on',cp); print(f'    copy {cp[0]}: even {frac(a1,s1,b1,t1,"even"):+.3f} shot {frac(a1,s1,b1,t1,"shot"):+.3f} middle {frac(a1,s1,b1,t1,"middle"):+.3f}')
        x0=np.mean([Z(d,'D',0).real for d in('off','on')],0); a1,s1,*_=get('off',off=x0); b1,t1,*_=get('on',off=x0); print(f'    zero point of X shifted by the no-pulse reading (middle size {np.median(abs(x0)):.3f}): even {frac(a1,s1,b1,t1,"even"):+.3f} shot {frac(a1,s1,b1,t1,"shot"):+.3f} middle {frac(a1,s1,b1,t1,"middle"):+.3f}')
        P[c]=dict(S=S,a=a,sa=sa,b=b,sb=sb,pa=pa,pb=pb,sp=sp,ga=ga,gb=gb,Z=Z,I=I)

        kk=abs(a)>5*sa; print('    by count, middle fraction of the fitted no-flip turn:',[(int(N),round(float(np.median((wrap(pb[:,j]-0)/(N*a))[kk&(abs(N*b)<120)])),3)) for j,N in enumerate(NS)])

        N3=[2,4,8]; a3,s3,*_=get('off',Ns=N3); b3,t3,*_=get('on',Ns=N3); q=pb[:,3]; print('  FORETELL 16 FROM 2,4,8, miss in degrees, middle and root mean square:')
        for lab,k in(('every seat in',keep|True),('clear turners',abs(a3)>5*s3)):
            pr={'even push (nothing left)':0*b3,'geometry only':16*a3*(2*I['d1']-I['d2'])/I['L_dt'],'fraction x no-flip turn, even':16*frac(a3,s3,b3,t3,'even')*a3,'same, shot':16*frac(a3,s3,b3,t3,'shot')*a3,'same, middle':16*frac(a3,s3,b3,t3,'middle')*a3,'own flips-on turn':16*b3}
            base=abs(wrap(q)); print(f'    {lab} {k.sum()}: '+' | '.join(f'{h}: {np.median(abs(wrap(q-p))[k]):.2f}, {np.sqrt(np.mean(wrap(q-p)[k]**2)):.1f}, closer than even {(abs(wrap(q-p))<base)[k].sum()}' for h,p in pr.items()))

        print('  PLANTS, 300 each, this processor\'s own turns, signals and shot error:')
        D=np.array([Z('on','D',N) for N in NS]).T; M=np.abs(np.array([Z('on','M',N) for N in NS]).T); D0=np.array([Z('off','D',N) for N in NS]).T; M0=np.abs(np.array([Z('off','M',N) for N in NS]).T); nz=lambda:e*(g.normal(size=D.shape)+1j*g.normal(size=D.shape))
        for nm,ff in(('even push, 0',0.),('left -0.10',-.1),('left -0.30',-.3),('left +0.10',.1)):
            v=[]
            for _ in range(300):
                aa,s1,_,_,_,_=turn(M0*np.exp(1j*(np.angle(D0)+np.radians(a[:,None]*NS)))+nz(),D0+nz(),e,NS.astype(float)); bb,s2,_,_,_,_=turn(M*np.exp(1j*(np.angle(D)+np.radians(ff*a[:,None]*NS)))+nz(),D+nz(),e,NS.astype(float)); v.append([frac(aa,s1,bb,s2,h) for h in('even','shot','middle')])
            print(f'    {nm}: '+' | '.join(f'{h} {m:+.3f} [{l:+.3f},{u:+.3f}]' for h,m,l,u in zip(('even','shot','middle'),np.median(v,0),*np.percentile(v,[2.5,97.5],0))))
    np.save('turns.npy',{c:{k:v for k,v in p.items() if k not in('Z','I')} for c,p in P.items()},allow_pickle=True)
