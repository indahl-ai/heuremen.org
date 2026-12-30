# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
None
import numpy as np,glob,json,os,sys
from multiprocessing import Pool
H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,H); from fall import dist
def one(f):
    d=os.path.dirname(f); z=np.load(f); j=json.load(open(d+'/job_daily_table.json')); S=j['S']; K=json.load(open(glob.glob(d+'/kick_table*')[0]))['kicks']; B={k:1-2.0*np.unpackbits(z[k],axis=1,bitorder='big')[:,::-1][:,:len(S)] for k in z.files}; V=lambda n,a:B[f'{n}|{a}|X'].mean(0)+1j*B[f'{n}|{a}|Y'].mean(0)
    t=np.degrees(np.angle(V(4,'M')*np.conj(V(4,'D'))))/4; ref=np.array([K[str(q)]['deg_per_readout'] for q in S]); C={}
    for a in 'DM':
        for h in 'XY':
            x=B[f'4|{a}|{h}']; n=len(x); m=x.mean(0); C[a+h]=((x.T@x)/n-np.outer(m,m))/np.sqrt(np.outer(1-m*m,1-m*m)+1e-12)*np.sqrt(n)
    return S,t,ref,C
if __name__=='__main__':
    for ch in('kingston','marrakesh'):
        with Pool(6) as p: R=p.map(one,sorted(glob.glob(os.path.expanduser(f'~/repo/darkwave_daily/day_*_ibm_{ch}/raw.npz'))))
        S=R[0][0]; assert all(r[0]==S for r in R); a=np.array([r[1] for r in R]);b=np.array([r[2] for r in R]); g=np.isfinite(b); wd=(a-b+45)%90-45; bad=int((abs(wd[g])>.1).sum()); assert bad<.01*g.sum(),f'{bad} turns do not match the kit table'; print(f'\n{ch}: {len(R)} fires, {len(S)} neighbors; CHECK my turn against the table: {g.sum()-bad} of {g.sum()} the same to .1 deg, whole 90 deg laps allowed')
        D=np.array([[dist(i).get(j,99) for j in S] for i in S]); iu=np.triu(np.ones_like(D),1)>0; Z={k:np.array([r[3][k] for r in R]) for k in R[0][3]}
        print('  links apart: pairs | mean of c in widths, squared (1 = chance): wait, light | same-sign-every-day pairs (22+ of 24): wait, light, chance')
        from math import comb; pc=2*sum(comb(24,k) for k in(22,23,24))/2**24
        for lo,hi in((1,1),(2,2),(3,3),(4,4),(5,7),(8,99)):
            m=iu&(D>=lo)&(D<=hi); q=[np.mean([(Z[x+h][:,m]**2).mean() for h in 'XY']) for x in 'DM']; n=[sum((np.maximum((Z[x+h][:,m]>0).sum(0),(Z[x+h][:,m]<0).sum(0))>=22).sum() for h in 'XY') for x in 'DM']; print(f'   {lo}-{hi}: {m.sum()} | {q[0]:.3f} {q[1]:.3f} | {n[0]} {n[1]} {2*m.sum()*pc:.2f}')
        def grp(m,k):
            v=np.array([np.mean([(Z['M'+h][f][m]**2).mean()-(Z['D'+h][f][m]**2).mean() for h in 'XY']) for f in range(len(R))]); return round(float(v.mean()),3),[np.percentile(np.random.default_rng(s).choice(v,(4000,len(v))).mean(1),[2.5,97.5]).round(3).tolist() for s in(1,2)]
        for lo,hi in((1,1),(2,2),(3,4),(5,99)): print(f'   light less wait, {lo}-{hi} links, over fires:',*grp(iu&(D>=lo)&(D<=hi),0))
        T=[]
        for h in 'XY':
            w=Z['D'+h].mean(0);l=Z['M'+h].mean(0); df=Z['M'+h]-Z['D'+h]; dd=df.mean(0)/(np.maximum(df.std(0,ddof=1),1.0)/np.sqrt(len(R)))
            for i,j in zip(*np.where(iu)): T.append((abs(dd[i,j]),f'q{S[i]}-q{S[j]}',int(D[i,j]),h,round(w[i,j],2),round(l[i,j],2)))
        T.sort(reverse=True); print(f'  LOUDEST CHANGE, light less wait, {len(T)} looked at (widths; pair; links; hand; wait; light in widths a day): over 5 widths {sum(t[0]>5 for t in T)}; by links',{k:sum(t[0]>5 and t[2]==k for t in T) for k in range(1,8)}); print('   ',[(round(float(t[0]),1),)+t[1:4]+(float(t[4]),float(t[5])) for t in T[:16]])
