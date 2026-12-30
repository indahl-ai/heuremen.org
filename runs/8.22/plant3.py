# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
"""Plant under Addendum 1's rule. second check, 30 Dec 2026.  python plant3.py TRIES night1_prefix [night2_prefix]   (prefix_series.npz, _picture, _event; grid own, so the light is the same on all three clocks and only the X-rays' boxes move)
Each try: every run's real light slid by its own random 100 s or more, a wave planted on it by plant.py's plant() along the X-rays of the time-series clock (taken as the true one), then read on all three clocks. Each clock's X-rays get their own extra draw of counting noise, which makes passing a little harder, never easier.
PASS: weakest of three clocks and seeds 1, 2: under 5 in 1,000 on one night, or under 1 in 100 for both nights joined. No 2004 tie as it stands is worked out or printed here."""
import sys; sys.dont_write_bytecode=True
import numpy as np; from multiprocessing import Pool; import tie as T, plant as P
W=T.W; CK=('series','picture','event'); D={}
def init(pre):
    for p in pre:
        for c in CK: D[p,c]=T.runs('%s_%s.npz'%(p,c))
        z=np.load(p+'_series.npz'); D[p,'sky']={k[:-4]:float(z[k]) for k in z.files if k.endswith('_sky')}
def go(a):
    pre,sw,seed=a; r=np.random.default_rng([seed,int(sw*1e4),2004]); out={}; A={c:[] for c in CK}
    for p in pre:
        S=D[p,'series']; T3={c:[] for c in CK}
        for k,(L,X,a_,b) in S.items():
            y,_,m,_=P.plant(L,X,a_,b,D[p,'sky'][k],sw,r)
            for c in CK: _,x,_,okx=D[p,c][k]; x=np.where(okx,np.clip(x+r.poisson(np.clip(x,0,None))-x,0,None),0).astype(float); T3[c].append(W.tab(*W.steps(y,x,m,okx),m,okx))
        out[p]=max(W.join(T3[c],seed=s)[2] for c in CK for s in(1,2)); out[p+'z']=W.join(T3['series'])[0]
        for c in CK: A[c]+=T3[c]
    j=max(W.join(A[c],seed=s)[2] for c in CK for s in(1,2)); return [out[p] for p in pre]+[j,W.join(A['series'])[0]]
if __name__=='__main__':
    n=int(sys.argv[1]); pre=sys.argv[2:]; print(__doc__)
    with Pool(8,init,(pre,)) as Q:
        for sw in(0.,.05,.071):
            R=np.array(Q.map(go,[(pre,sw,s) for s in range(n)],chunksize=2)); one=(R[:,:len(pre)]<.005); ok=one.any(1)|((R[:,-2]<.01) if len(pre)>1 else False)
            print('swing %.3f, %d tries | '%(sw,n)+' | '.join('%s alone under 5 in 1,000: %d'%(p,one[:,i].sum()) for i,p in enumerate(pre))+' | joined under 1 in 100: %d, over 5 in 100 on the weakest clock: %d | PASS by the rule: %d (%.0f in 100) | joined size middle %.4f'%((R[:,-2]<.01).sum(),(R[:,-2]>.05).sum(),ok.sum(),100*ok.mean(),np.median(R[:,-1])),flush=True)
