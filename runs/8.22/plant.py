# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
"""PLANT STEP of PLAN_GX339_2004.md. second check, 30 Dec 2026.  python plant.py calibrate file.npz TARGET | python plant.py catch file.npz SWING [tries]
Each try: every run's REAL light, with its own flicker, noise and holes, is slid by its own random 100 s or more, so any real tie is broken. A slow wave (.04 to .12 a second) whose square follows the X-rays' own .08 to .24 wave is then added to the star: photons added where the wave is up (Poisson), taken away where it's down (thinned). SWING = the wave's rms as a share of the star.
The X-rays read are redrawn once more with their own counting noise, so the plant can't follow noise that a real source wouldn't share.
Read by the plan's first setting: steps only, slides of 100 s or more, joint draws. `loose clock` = the same with each run's light also off by its own random amount, spread .45 s, as 2010's headers differ.
calibrate: the swing whose middle tie size equals TARGET. catch: share of tries under 1 in 100, and the same with nothing planted."""
import sys; sys.dont_write_bytecode=True
import numpy as np; from multiprocessing import Pool; import tie as T; from gx_tie import band,fill,one,DT
W=T.W
def wave(X,okx):
    x2=one(band(fill(X,okx),.08,.24)); h=np.sqrt(x2); s=np.cumprod(np.r_[1.,np.where((h[1:]*np.conj(h[:-1])).real<0,-1.,1.)]); w=band((h*s).real,.04,.12).real; return w/w.std()
def shift(w,d): f=np.fft.fftfreq(len(w),DT); return np.fft.ifft(np.fft.fft(w)*np.exp(-2j*np.pi*f*d)).real
def plant(L,X,okl,okx,sky,a,r,loose=0.):
    n=len(L); k=int(r.integers(200,n-200)); y=np.roll(L,k).astype(int); m=np.roll(okl,k); tot=L[okl].mean(); w=a*(tot-sky)*wave(X,okx)
    if loose: w=shift(w,r.normal(0,loose))
    y=y+r.poisson(np.clip(w,0,None))-r.binomial(y,np.clip(-w/tot,0,1)); x=np.where(okx,np.clip(X+r.poisson(np.clip(X,0,None))-X,0,None),0); return np.where(m,y,0).astype(float),x.astype(float),m,okx
def go(a):
    f,sw,seed,loose=a; r=np.random.default_rng([seed,int(round(sw*1e4)),int(loose*100)]); S=T.runs(f); z=np.load(f); P={k:plant(*v,float(z[k+'_sky']),sw,r,loose) for k,v in S.items() if len(v[0])>800}; t=T.table(P); return W.join(list(t.values()),20000,seed)
def many(P,f,sw,n,loose=0.): return np.array(P.map(go,[(f,sw,s,loose) for s in range(n)],chunksize=2))
if __name__=='__main__':
    print(__doc__); f=sys.argv[2]; z=np.load(f); short=[k[:-6] for k in z.files if k.endswith('_light') and len(z[k])<=800]; print(f,'| runs too short to slide:',short or 'none')
    with Pool(8) as P:
        if sys.argv[1]=='calibrate':
            for a in (0,.03,.05,.07,.09,.12,.15,.20): R=many(P,f,a,60); print('  swing %.2f: tie size middle %.4f (middle half %.4f to %.4f), under 1 in 100 in %.2f'%(a,np.median(R[:,0]),*np.percentile(R[:,0],[25,75]),(R[:,2]<.01).mean()),flush=True)
        else:
            sw=float(sys.argv[3]); n=int(sys.argv[4]) if len(sys.argv)>4 else 200
            for lab,a,l in(('nothing planted',0.,0.),('planted',sw,0.),('planted, loose clock',sw,.45)): R=many(P,f,a,n,l); print('  %-21s swing %.3f, %d tries: size middle %.4f | under 1 in 100: %d, under 5 in 100: %d'%(lab,a,n,np.median(R[:,0]),(R[:,2]<.01).sum(),(R[:,2]<.05).sum()),flush=True)
