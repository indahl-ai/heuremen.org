# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
None
import json,os,re,sys,numpy as np
R=os.path.expanduser('~/repo/parallax/out/qubit_fifth_run/data/fire'); sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); from fall import dist
def run(chip,r):
    b=f'{R}/ibm_{chip}/run{r}'; m=json.load(open(b+'_meta.json')); z=np.load(b+'_results.npz'); q=[int(x) for x in m['all_q']]; nl={}
    for f in z.files: a,l=f.rsplit('__L',1); nl[a]=max(nl.get(a,0),int(l))
    f0=z[f'F0__L{nl["F0"]}'];f1=z[f'F1__L{nl["F1"]}'];c=f0.mean(0);d=f1.mean(0)-c;u=lambda a:((a-c)*np.conj(d)).real/abs(d)**2; sep=1/np.sqrt((u(f0).var(0)+u(f1).var(0))/2)
    C=lambda k:(lambda x,y:x+1j*y)(*[(2*u(z[f'{k}|{p}__L{nl[k+"|"+p]}'])-1).mean(0) for p in 'XY'])
    A={k.split('|')[0] for k in nl if '|' in k}; ks=[k for k in(1,2,3,4,6) if {f'K{k}',f'S1{k}',f'D0{k}',f'D1{k}'}<=A]; n=len(f0)
    S=[]
    def slope(a,b):
        P=[];W=[]
        for k in ks: x,y=C(f'{a}{k}'),C(f'{b}{k}'); P.append(np.degrees(np.angle(x*np.conj(y)))); W.append(1/(1/np.abs(x)**2+1/np.abs(y)**2))
        S.append(np.minimum.reduce([np.abs(C(f'{p}{k}')) for p in ('K','S1','D0','D1') for k in ks])) if a=='K' else None
        P,W,k=np.array(P),np.array(W),np.array(ks)[:,None]; return (W*k*P).sum(0)/(W*k*k).sum(0),np.degrees(1/np.sqrt(n/1.0*(W*k*k).sum(0)))
    a1=z['K1|X__L1']; rd=[q[i] for i in range(len(q)) if np.isfinite(a1[:,i]).all() and abs(a1[:,i]).sum()>0]
    o=dict(q=q,rd=rd,ks=ks,dark=slope('D1','D0'),lit=slope('S1','K'),turn=slope('K','D0'),sep=sep); o['arrow']=S[0]; return o
if __name__=='__main__':
    S={'kingston':([1191,1192,1193,1201,1202,1203],[65,147,17,18,78,124,69,31,57,105,96,84]),}
    for ch,(rs,names) in S.items():
        X=[run(ch,r) for r in rs]; print(f'\n{ch}, arms',[x['ks'] for x in X]);
        for n in names:
            near={};
            for a in X[0]['rd']: near.setdefault(dist(a).get(n,99),[]).append(a)
            if n in X[0]['rd']: print(f'  q{n}: read in these runs'); continue
            L=min(near); f=lambda k:[round(float(x[k][0][x['q'].index(n)]),2) for x in X]; e=lambda k:float(np.median([x[k][1][x['q'].index(n)] for x in X])); D,I,T=f('dark'),f('lit'),f('turn')
            s=min(x['sep'][x['q'].index(n)] for x in X); dd=np.array(I)-np.array(D); print(f"  q{n}, {L} link(s) from {near[L][:4]}{'  UNREADABLE, separation '+format(s,'.1f') if s<3 else ''}: whole turn {np.mean(T):+.2f}; up less down dark {np.mean(D):+.2f} {D}; lit {np.mean(I):+.2f} {I}; LIGHT'S OWN {dd.mean():+.2f} (run spread {dd.std(ddof=1)/np.sqrt(len(dd)):.2f}, shots {np.hypot(e('dark'),e('lit'))/np.sqrt(len(dd)):.2f})")
        q=X[0]['q']; ok=[i for i in range(len(q)) if q[i] not in X[0]['rd'] and min(x['sep'][i] for x in X)>3]; T=np.mean([x['turn'][0][ok] for x in X],0); l=np.mean([x['lit'][0][ok]-x['dark'][0][ok] for x in X],0); dk=np.mean([x['dark'][0][ok] for x in X],0); se=np.array([np.std([x['lit'][0][i]-x['dark'][0][i] for x in X],ddof=1)/np.sqrt(len(X)) for i in ok]); big=np.where(abs(T)>2)[0]
        print(f'  all names turning over 2 deg a pulse: {len(big)} of {len(ok)}');
        for j in big[np.argsort(-abs(T[big]))]: print(f'    q{q[ok[j]]}: turn {T[j]:+.2f}, dark up-less-down {dk[j]:+.2f}, light\'s own {l[j]:+.2f} ({se[j]:.2f}), share {l[j]/T[j]:+.2f}')
