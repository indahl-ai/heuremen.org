# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
"""SECOND RULER for the two-for-one turn, no filters and no steps: cut each light into pieces, take each piece's waves, and add light(f1) x light(f2) x conj(X-ray(f1+f2)) for every pair f1, f2 from .04 to .12 a second. Null: light from one piece with X-rays from another piece of the same stretch at least 2 pieces away. Gaps bridged by a line; pieces under 60 in 100 good X-rays are counted out by name. Infrared by quarter hour blocks too: does its angle drift?"""
import numpy as np; from gx_tie import *
def pcs(L,X,a,b,T):
    n=int(T/DT); l,x=fill(L,a),fill(X,b); w=np.hanning(n); A=[];B=[];t=[];out=0
    for i in range(0,len(l)-n+1,n//2):
        if a[i:i+n].mean()<.6 or b[i:i+n].mean()<.6: out+=1; continue
        A.append(np.fft.fft(w*(l[i:i+n]-l[i:i+n].mean()))); B.append(np.fft.fft(w*(x[i:i+n]-x[i:i+n].mean()))); t.append(i)
    return np.array(A),np.array(B),np.array(t),out
def bis(A,B,T):
    k=np.arange(int(np.ceil(.04*T)),int(.12*T)+1); i,j=[q.ravel() for q in np.meshgrid(k,k)]; P=A[:,i]*A[:,j]; Q=B[:,i+j]; return P/np.sqrt((abs(P)**2).mean(0)),Q/np.sqrt((abs(Q)**2).mean(0))
def got(L,X,a,b,T,seed=1,N=4000):
    A,B,t,out=pcs(L,X,a,b,T); P,Q=bis(A,B,T); M=(P@np.conj(Q).T)/P.shape[1]; n=len(P); z=np.trace(M)/n; r=np.random.default_rng(seed); d=[]
    for _ in range(N): s=r.integers(3,n-2) if n>6 else 1; d.append(M[np.arange(n),(np.arange(n)+s)%n][r.integers(0,n,n)].mean())
    return z,np.array(d),n,out
if __name__=='__main__':
    print(__doc__); S={nm:(np.where(a,np.nan_to_num(L),0),np.where(b,np.nan_to_num(X),0),a.copy(),b.copy()) for nm,L,X,a,b in sets()}; K=['V1','V2','U1','U1b','U4','U5']
    for T in(64,128,200):
        R={k:got(*v,T) for k,v in S.items()}; print(f'\npieces {T} s');
        for k,(z,d,n,o) in R.items(): print(f'   {k:<18} {abs(z):.3f} at {np.degrees(np.angle(z)):+5.0f}  chance {(1+(abs(d)>=abs(z)).sum())/(1+len(d)):.4f}  pieces {n}, left out {o}')
        for s in(1,2):
            w=np.array([R[k][2] for k in K])/sum(R[k][2] for k in K); r=np.random.default_rng(s); z=sum(w[i]*R[k][0] for i,k in enumerate(K)); d=sum(w[i]*r.choice(R[k][1],20000) for i,k in enumerate(K)); print(f'   SIX TOGETHER, seed {s}: {abs(z):.3f} at {np.degrees(np.angle(z)):+.0f}, chance {(1+(abs(d)>=abs(z)).sum())/20001:.5f}')
        z=sum(w[i]*R[k][0] for i,k in enumerate(K)); g=np.random.default_rng(4); dif=[]
        for _ in range(4000):
            f=lambda k:(lambda A,B,t,o:(lambda P,Q,q:(P[q]*np.conj(Q[q])).mean())(*bis(A,B,T),g.integers(0,len(A),len(A))))(*C[k])
            if _==0: C={k:pcs(*S[k],T) for k in ['infrared']+K}; BB={k:(lambda P,Q:(P*np.conj(Q)).mean(1))(*bis(C[k][0],C[k][1],T)) for k in C}
            v=sum(w[i]*BB[k][g.integers(0,len(BB[k]),len(BB[k]))].mean() for i,k in enumerate(K)); u=BB['infrared'][g.integers(0,len(BB['infrared']),len(BB['infrared']))].mean(); dif.append(np.degrees(np.angle(v*np.conj(u)*np.exp(-1j*np.radians(180)))))
        q=np.percentile(dif,[2.5,50,97.5])+180; print(f'   TURN from infrared to the six: {q[1]:.0f} degrees [{q[0]:.0f}, {q[2]:.0f}] (pieces redrawn, 4,000)')
    L,X,a,b=S['infrared']; p,x=one(band(fill(L,a),.04,.12))**2,one(band(fill(X,b),.08,.24)); I=np.load(D+'ir_half_seconds.npz')['t']; print('\nINFRARED BY THE CLOCK, first ruler')
    h=lambda t:'%02d:%02d'%(((t-386121600-66.184)%86400)//3600,((t-386121600-66.184)%86400)%3600//60)
    for i in range(6): m=np.zeros(len(L),bool); m[i*len(L)//6:(i+1)*len(L)//6]=True; z=tie(p,x,m&a&b); print(f'   {h(I[i*len(L)//6])}  {(m&a&b).sum()*DT:.0f} s  {abs(z):.3f} at {np.degrees(np.angle(z)):+.0f}')
    G=np.load(D+'gx_half_seconds.npz'); print('   the six start at',[(k,h(G[k+'_t'][0])) for k in K])
