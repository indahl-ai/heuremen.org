# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
None
import json,os,numpy as np,collections
from flips import *
W=np.load('turns.npy',allow_pickle=True).item(); clr=lambda p:abs(p['a'])>5*p['sa']
print('A. SHAPE OF THE PUSH. Outer quarters hold (1+f)/2 of it.')
def shape(tau,rise,L,d1,g_,boost=1.,tb=0.,n=9,dt=.002):
    None
    t=np.arange(0,(n+2)*L,dt); u=np.where((t<n*L)&((t%L)<tau*L),np.where((t%L)<tb,boost,1.),0.); y=np.zeros_like(t); q=dt/rise if rise else 1
    for i in range(1,len(t)): y[i]=y[i-1]+(u[i]-y[i-1])*min(q,1)
    p=y**2; x=t%L; s=np.where((x>=d1+g_)&(x<L-d1-g_),-1.,np.where((x<d1)|(x>=L-d1),1.,0.)); s[t>=n*L]=1;
    k=(t>=(n//2)*L)&(t<(n//2+1)*L); per=p[k].sum(); return (p*s)[k].sum()/per,((p*s)[t<n*L].sum()+(p*s)[t>=n*L].sum()-n*(p*s)[k].sum())/per
U=.004
for c in CH:
    I=load(c)[1]; L=I['L_dt']*U; q=I['d1']*U; h=I['g_dt']*U; f=frac(*[W[c][x] for x in('a','sa','b','sb')],'middle'); print(f'  {c} L {L:.3f} us, seen {f:+.3f}, outer share {(1+f)/2:.3f}')
    for r in(0,.1,.3): print(f'     field time constant {r} us: drive filling the window '+' '.join(f'{x:+.3f}' for x in shape(1,r,L,q,h))+' (per pulse, once only) | off for the last part: '+', '.join(f'{L*(1-T)*1000:.0f} ns {shape(T,r,L,q,h)[0]:+.3f}' for T in(.95,.9,.85,.8))+f' | first 0.3 us at 1.3 times: {shape(1,r,L,q,h,1.3,.3)[0]:+.3f}, and off for the last tenth {shape(.9,r,L,q,h,1.3,.3)[0]:+.3f}')
print('\nB. A ONCE-ONLY PART. Flips-on angle fitted as f x N x turn + h x turn over all four counts (clear turners, angle under 120).')
for c in CH:
    p=W[c]; k=clr(p); i=np.where(k)[0]
    def fit2(ix):
        A=[];y=[]
        for j in ix:
            for m,N in enumerate(NS):
                if abs(N*p['b'][j])<120: w=1/max(p['sp'][j,m],1); s=np.sign(p['a'][j])/abs(p['a'][j])**.5; A.append([N*p['a'][j]*w*abs(s),p['a'][j]*w*abs(s)]); y.append(wrap(p['pb'][j,m])*w*abs(s))
        return np.linalg.lstsq(np.array(A),np.array(y),rcond=None)[0]
    v=fit2(i); bs=np.percentile([fit2(g.choice(i,len(i))) for _ in range(400)],[2.5,97.5],0).round(3); print(f'  {c}: per pulse {v[0]:+.3f} {bs[:,0]} | once only, in pulses\' worth {v[1]:+.3f} {bs[:,1]}')
print('\nC. IMPERFECT FLIPS. Even push, every flip over by eps, real turns: fraction left, and signal kept in the wait arm at 16 (32 flips). Then what the run and IBM say.')
def Rx(t): return np.array([[1,0,0],[0,np.cos(t),-np.sin(t)],[0,np.sin(t),np.cos(t)]])
def sim(theta,eps,det,N,L,q,h):
    None
    w=np.radians(theta+det)/L; m=L-2*q-2*h
    Rz=lambda t:np.array([[np.cos(t),-np.sin(t),0],[np.sin(t),np.cos(t),0],[0,0,1]])
    n=30; X=np.linalg.matrix_power(Rz(w*h/n/2)@Rx((np.pi+eps)/n)@Rz(w*h/n/2),n); S=Rz(w*q)@X@Rz(w*m)@X@Rz(w*q); v=np.linalg.matrix_power(S,N)@np.array([0,-1.,0]); return v[0]+1j*v[1]
for c in CH:
    p=W[c]; I=p.get('I') or load(c)[1]; L,q,h=I['L_dt']*U,I['d1']*U,I['g_dt']*U; k=clr(p)
    for eps in(0,1,2,3):
        out=[]
        for det in(-20,-5,0,5,20):
            r=[]
            for a in p['a'][k]:
                zM=np.array([sim(a,np.radians(eps),det,N,L,q,h) for N in NS]); zD=np.array([sim(0,np.radians(eps),det,N,L,q,h) for N in NS]); r.append((wrap(d2(np.angle(zM*np.conj(zD))))*NS).sum()/(NS**2).sum()/a)
            out.append((det,round(float(np.median(r)),3),round(abs(zD[3]),2)))
        print(f'  {c} flip over by {eps} deg: (wait drift deg a window, middle left, wait signal at 16)',out)
    Z=load(c)[2]; B0=json.load(open(B+f'props_dd_ibm_{c}.json')); er={G['qubits'][0]:[x['value'] for x in G['parameters'] if x['name']=='gate_error'][0] for G in B0['gates'] if G['gate']=='x'}; ee=np.array([er[int(s)] for s in p['S']]); r=abs(Z('on','D',16))/abs(Z('off','D',16)); f=p['b']/p['a']
    print(f"  {c} IBM flip error middle {np.median(ee):.1e}, a pure over-turn of {np.median(d2(np.sqrt(6*ee))):.2f} deg at most | wait signal at 16, flips on over off, middle {np.median(r):.2f}, under 0.8 on {(r<.8).sum()} | left, better half of flips {np.median(f[k&(ee<=np.median(ee[k]))]):+.3f}, worse half {np.median(f[k&(ee>np.median(ee[k]))]):+.3f}")
    dr=(wrap(d2(np.angle(Z('off','D',2)*np.conj(Z('off','D',0)))))/2); print(f'     wait drift from 0 to 2 windows, middle size {np.median(abs(dr)):.1f} deg a window; left by drift sign: plus {np.median(f[k&(dr>0)]):+.3f}, minus {np.median(f[k&(dr<0)]):+.3f}; small {np.median(f[k&(abs(dr)<np.median(abs(dr)))]):+.3f}, large {np.median(f[k&(abs(dr)>=np.median(abs(dr)))]):+.3f}')
print('\nD. WHO. By links to the nearest pulsed qubit, by size and by nearest pulsed qubit; do the ones off the line repeat between the two copies?')
for c in CH:
    p=W[c]; S,I,Z=load(c); B0=json.load(open(B+f'props_dd_ibm_{c}.json')); ad=collections.defaultdict(set)
    for G in B0['gates']:
        if len(G['qubits'])==2: a_,b_=G['qubits']; ad[a_].add(b_); ad[b_].add(a_)
    dist={q:0 for q in I['E']}; Q=collections.deque(I['E'])
    while Q:
        x=Q.popleft()
        for y in ad[x]:
            if y not in dist: dist[y]=dist[x]+1; Q.append(y)
    k=clr(p); D=np.array([dist.get(int(s),99) for s in p['S']]); f=p['b']/p['a']; print(f'  {c} by links:',{int(l):(int((k&(D==l)).sum()),round(float(np.median(f[k&(D==l)])),3)) for l in sorted(set(D[k]))},'| by size:',[(lab,int(m.sum()),round(float(np.median(f[m])),3)) for lab,m in(('under 3',k&(abs(p['a'])<3)),('3 to 10',k&(abs(p['a'])>=3)&(abs(p['a'])<10)),('over 10',k&(abs(p['a'])>=10))) if m.sum()],'| turning minus',int((k&(p['a']<0)).sum()),'plus',int((k&(p['a']>0)).sum()))
    F=np.median(f[k]); tw=[turn(np.array([Z(d,'M',N,(cp,)) for N in NS]).T,np.array([Z(d,'D',N,(cp,)) for N in NS]).T,1/np.sqrt(4000),NS.astype(float))[0] for d in('off','on') for cp in(0,1)]; r0,r1=tw[2]-F*tw[0],tw[3]-F*tw[1]; o=(abs(p['b'])<30)&(abs(tw[2])<30)&(abs(tw[3])<30)&(abs(tw[0]-tw[1])<20)
    print(f'     scatter about the line, copy to copy: match {np.corrcoef(r0[o],r1[o])[0,1]:+.2f} on {o.sum()}; middle size {np.median(abs(p["b"]-F*p["a"])):.2f} deg a pulse, shot error {np.median(p["sb"]):.2f}')
    print('     clearly the other way:',' '.join(f"q{int(p['S'][i])}" for i in np.where(k&(p['a']*p['b']<0)&(abs(p['b'])>3*p['sb']))[0])); print('     clearly the same way:',' '.join(f"q{int(p['S'][i])}" for i in np.where(k&(p['a']*p['b']>0)&(abs(p['b'])>3*p['sb']))[0]))

print('\nE. RANGES ON THE SPLITS (middle fraction, first half less second, neighbors redrawn), names off the line with their signals, and the foretelling of 16')
for c in CH:
    p=W[c]; S,I,Z=load(c); k=np.where(clr(p))[0]; f=p['b']/p['a']; B0=json.load(open(B+f'props_dd_ibm_{c}.json')); er={G['qubits'][0]:[x['value'] for x in G['parameters'] if x['name']=='gate_error'][0] for G in B0['gates'] if G['gate']=='x'}; ee=np.array([er[int(s)] for s in S]); dr=wrap(d2(np.angle(Z('off','D',2)*np.conj(Z('off','D',0)))))/2; rs=abs(Z('on','D',16))/abs(Z('off','D',16))
    def dif(m):
        A_,B_=k[m[k]],k[~m[k]]; v=[np.median(f[g.choice(A_,len(A_))])-np.median(f[g.choice(B_,len(B_))]) for _ in range(3000)]; return f'{np.median(f[A_]):+.3f} ({len(A_)}) against {np.median(f[B_]):+.3f} ({len(B_)}), difference {np.percentile(v,[2.5,97.5]).round(3)}'
    print(f'  {c} better flips v worse: {dif(ee<=np.median(ee[k]))} | drift plus v minus: {dif(dr>0)} | wait signal kept well by the flips v less: {dif(rs>=np.median(rs[k]))}')
    F=np.median(f[k]); r=(p['b']-F*p['a'])/np.sqrt(p['sb']**2+(F*p['sa'])**2); o=[i for i in np.argsort(-abs(p['b']-F*p['a'])) if abs(r[i])>5]; w=[abs(Z(d,m,8)) for d,m in(('off','D'),('off','M'),('on','D'),('on','M'))]
    print('     off the line, signal at 8 (no flips wait, pulse; flips wait, pulse), gap to a rival turn:',[(int(S[i]),*[round(float(x[i]),2) for x in w],int(min(p['ga'][i],p['gb'][i]))) for i in o])
    N3=[2,4,8]; T=lambda d:turn(np.array([Z(d,'M',N) for N in N3]).T,np.array([Z(d,'D',N) for N in N3]).T,1/np.sqrt(8000),np.array(N3,float)); a3,s3,*_=T('off'); b3,t3,*_=T('on'); q=p['pb'][:,3]; pr=16*frac(a3,s3,b3,t3,'middle')*a3; m0,m1=abs(wrap(q)),abs(wrap(q-pr)); n=len(q); v=[np.median(m0[i])-np.median(m1[i]) for i in(g.integers(0,n,n) for _ in range(4000))]; ns=[f'q{int(S[i])} {m0[i]:.0f} to {m1[i]:.0f}' for i in np.argsort(-(m1-m0))[:5]]
    print(f'     16 foretold: middle miss even push {np.median(m0):.2f}, fraction {np.median(m1):.2f}, gain {np.percentile(v,[2.5,97.5]).round(2)}, closer on {(m1<m0).sum()} of {n}; made worst:',ns)
