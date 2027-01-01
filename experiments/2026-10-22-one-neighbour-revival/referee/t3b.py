import os,sys;D=os.path.join(os.path.dirname(os.path.abspath(__file__)),'..');sys.path.insert(0,D)
import analyze_zz as A, numpy as np
def run(folder):
    A.HERE=folder
    Jb=A.Job('ibm_fez');T=np.array(Jb.taus);m=Jb.m
    C={a:np.array([A.coh(Jb,a,t,(0,1))[0] for t in Jb.taus]) for a in('Z','P1')}
    R,info=A.readings(Jb,(0,1))
    h=R['R2 return height at revival / Z (as measured)'];d=R['R2 return height at revival / Z, minus ZZ+T1 prediction (1+exp(-t*/T1_B1))/2']
    s=R['R1 fitted scale s (P1, B1 alone in +)'];f1=info['f1'];ts=1/(s*f1)*1e6
    zc=np.full(m,np.nan)
    for j in range(m):
        if np.isfinite(h[j]):k=np.argsort(abs(T-ts[j]))[:3];zc[j]=C['Z'][k,j].mean()
    ok=np.isfinite(d)
    r=lambda mask:np.nanmedian(np.where(mask&ok,d,np.nan))
    return ok.sum(),(zc[ok]<=0.15).sum(),r(np.ones(m,bool)),r(zc>0.15),r(zc<=0.15),np.nanmedian(np.where((zc<=0.15)&ok,h,np.nan)),np.nanmedian(zc[ok])
print('folder n  n(Z<=.15)  R2all  R2(Z>.15)  R2(Z<=.15)  h(Z<=.15)  median Z(t*)')
print('REAL',*np.round(run(D),3))
for d in sys.argv[1:]:   # the made-up runs, which are not posted: type their folders after the name. synth_fez.py FOLDER 1.0 1 makes one. Ours were sg_11 to sg_16, sg_18 to sg_20, sf_1.0_1 and sf_1.0_2
    print(os.path.basename(d.rstrip('/')),*np.round(run(d),3))
