# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
None
import json,sys,os,pickle,numpy as np
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); from fall import R,dist
from multiprocessing import Pool
def run(r):
    b=f'{R}/data/fire/ibm_fez/run{r}'; m=json.load(open(b+'_meta.json')); z=np.load(b+'_results.npz'); q=np.array(m['all_q']); f0=z['F0__L1'];f1=z['F1__L1'];c0=f0.mean(0);d=f1.mean(0)-c0;u=lambda a:((a-c0)*np.conj(d)).real/abs(d)**2; s=np.sqrt(u(f0).var(0)/2+u(f1).var(0)/2); a1=z['A128__L1']; rd=[i for i in range(len(q)) if np.isfinite(a1[:,i]).all() and abs(a1[:,i]).sum()>0 and s[i]<1/3]; H={}
    for k,n in(('A64',65),('A96',97),('A128',129)):
        up=np.stack([u(z[f'{k}__L{l}'])[:,rd]>.5 for l in range(1,n+1)]); al=np.cumprod(up,0).astype(bool); F=al[:-3]&~up[1:-2]&~up[2:-1]&~up[3:]; F=F.astype(np.int32); L=F.shape[0]
        for lag in range(-10,11):
            a=F[max(0,-lag):L-max(0,lag)]; c=F[max(0,lag):L-max(0,-lag)]; H[lag]=H.get(lag,0)+np.einsum('lsi,lsj->ij',a,c)
    return [int(q[i]) for i in rd],H
if __name__=='__main__':
    with Pool(3) as p: X=p.map(run,[901,902,903])
    for lo,hi in((1,1),(2,2),(3,4),(5,8),(9,99)):
        c0=[];cb=[];l1=[]
        for rd,H in X:
            D=np.array([[dist(a).get(b,99) for b in rd] for a in rd]); M=np.triu((D>=lo)&(D<=hi),1); c0.append(H[0][M].sum()); l1.append((H[1][M].sum()+H[-1][M].sum())/2); cb.append(np.mean([H[l][M].sum() for l in H if abs(l)>2]))
        print(f'  {lo} to {hi} links: same look {c0} against {np.round(cb,1).tolist()} expected; ratio {sum(c0)/sum(cb):.2f} (chance width {1/np.sqrt(sum(cb)):.2f}); one look apart {sum(l1)/sum(cb):.2f}')
    P=pickle.load(open('fall.pkl','rb'))
    for n in(58,45,116): print(f'  q{n} before its fall, looks -8 to -1, x1000:',[np.round(1000*np.real(x['own'][n][0][:8])).astype(int).tolist() for x in P],'width',[round(1000*x['own'][n][2]/np.sqrt(x['own'][n][1]),1) for x in P])
