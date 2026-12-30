# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

import numpy as np,json,os,sys
O=os.path.dirname(os.path.abspath(__file__)); B=os.path.expanduser('~/repo/'); KD=B+'the_show/runs/2026-10-31-keystone/'
T=json.load(open(KD+'committed_kicks_ibm_marrakesh.json')); E_=T.get('E');
rk=lambda v:np.argsort(np.argsort(v)).astype(float); rho=lambda a,b:np.corrcoef(rk(a),rk(b))[0,1]
def perm(a,b,s): g=np.random.default_rng(s); r=rho(a,b); return r,(1+sum(abs(rho(a,g.permutation(b)))>=abs(r) for _ in range(10000)))/10001
def load(ch): d=np.load(O+f'/cut_{ch}.npz'); return d['t'],d['measure'],d['measure_2']
def win(t,v,a,b): k=(t>=a)&(t<b); return np.nanmedian(v[k],0),k.sum()
if E_ is None:
    print('keys',list(T));
lit=[int(q) for q in (E_ or [])]
def line(nm,a,b,idx):
    a,b=a[idx],b[idx]; ok=np.isfinite(a)&np.isfinite(b); a,b=a[ok],b[ok]; o=[]
    for s in (1,2):
        g=np.random.default_rng(s); i=g.integers(0,len(a),(4000,len(a))); o.append(np.percentile(np.median(np.abs(b)[i],1)/np.median(np.abs(a)[i],1),[2.5,97.5]).round(2).tolist())
    same=np.sign(a)==np.sign(b); print(f'   {nm}: {len(a)} qubits | middle size after/before {np.median(np.abs(b))/np.median(np.abs(a)):.2f} {o} | rms after/before {np.sqrt((b**2).mean()/(a**2).mean()):.2f} | same sign {same.sum()} | name-by-name match (rank) {rho(a,b):+.2f} | by name, size ratio 25/50/75: {np.percentile(np.abs(b/a)[same&(a!=0)],[25,50,75]).round(2)}')
print('lit on marrakesh',len(lit),lit)
for ch in ('marrakesh','kingston','fez','boston','pittsburgh','phoenix'):
    t,m,m2=load(ch); a,na=win(t,m,'2026-10-20','2026-10-22 13:50'); b,nb=win(t,m,'2026-10-28','2026-11-01'); print(ch,'stamps',na,nb)
    line('all',a,b,np.arange(len(a)))
    if ch=='marrakesh': line('lit',a,b,np.array(lit)); A,Bb=a,b
    a2,_=win(t,m2,'2026-10-20','2026-10-22 13:50'); b2,_=win(t,m2,'2026-10-28','2026-11-01')
    if np.isfinite(a2).any(): line('second readout',a2,b2,np.arange(len(a)))
    c,nc=win(t,m,'2026-10-13','2026-10-15'); line('a quiet week earlier, 13-14 Oct to 20-22 Oct',c,a,np.arange(len(a)))

for ch in ('marrakesh','kingston','fez','boston','pittsburgh','phoenix'):
    t,m,_=load(ch); d=np.array([x[:10] for x in t]); D=sorted(set(d)); s=np.array([np.nanmedian(np.abs(np.nanmedian(m[d==x],0))) for x in D]); r=np.log(s[7:]/s[:-7]); j=np.argsort(r)[:4]
    print(ch,'middle size every 14 days:',[(D[i][5:],f'{s[i]/1e7:.1f}') for i in range(0,len(D),14)],'| last 14 days',(s[-14:]/1e7).round(1).tolist(),'| biggest 7-day falls',[(D[i+7][5:],round(float(np.exp(r[i])),2)) for i in j])
F=json.load(open(KD+'fresh_kicks_ibm_marrakesh.json')); K=T['kicks_deg_per_readout']; print('kick entry',K[str(list(T['S'])[0])],list(F),list(F['kicks'].values())[0])
