# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import numpy as np,sys,os
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); from updown_pittsburgh import run,Pool
if __name__=='__main__':
    with Pool(3) as p: X=p.map(run,[901,902,903])
    for nm,reach,ex in(('two links, none wired',2,True),('one link or two',2,False)):
        N={}
        for x in X:
            for j,n in enumerate(x['un']):
                i=np.where(x['dd'][:,j]<=reach)[0]
                if not len(i) or (ex and (x['dd'][i,j]==1).any()) or abs(x['T'][j])>=20: continue
                w=1/(x['e'][i,j]**2).sum(); g=x['g'][i,j].sum(); T=x['T'][j]; v=N.setdefault(n,[0,0,[],[]]); v[0]+=w*g*T; v[1]+=w*T*T; v[2].append(round(float(T),2)); v[3].append(round(float(g),1))
        Q=sorted(N,key=lambda n:-N[n][1]); a=np.array([N[n][0] for n in Q]); c=np.array([N[n][1] for n in Q]); f=lambda I:a[I].sum(-1)/c[I].sum(-1)
        r=[np.percentile(f(np.random.default_rng(s).integers(0,len(Q),(4000,len(Q)))),[2.5,97.5]).round(2).tolist() for s in(1,2)]
        print(f'{nm}: {len(Q)} names, b {a.sum()/c.sum():+.3f}, 95% {r}'); print('  share of the weight:',', '.join(f'q{n} {100*N[n][1]/c.sum():.0f}% (own b {N[n][0]/N[n][1]:+.2f}, turn {N[n][2]}, up-less-down {N[n][3]})' for n in Q[:8]))
        for k in(1,3,5,10): print(f'  without the {k} heaviest: b {a[k:].sum()/c[k:].sum():+.3f}, width {1/np.sqrt(c[k:].sum()):.2f}')
