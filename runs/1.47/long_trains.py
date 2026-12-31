# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import glob,re,json,os
import numpy as np
B=os.path.expanduser('~/repo/'); D=B+'parallax/out/qubit_fifth_run/data/fire/'; C=json.load(open(B+'checks/layout_catalog.json')); C=C if isinstance(C,list) else C.get('layouts',C.get('rows')); g=np.random.default_rng(47)
FEZ=[2, 9, 16, 20, 27, 28, 30, 36, 40, 44, 45, 50, 51, 55, 58, 59, 68, 72, 76, 79, 80, 94, 106, 108, 109, 114, 116, 126, 132, 140, 152]
def pulsed(chip,run):
    if chip=='fez' and run in (901,902,903): return FEZ
    for x in C:
        if 'ibm_'+chip in x['chips'] and run in x['runs']: return sorted(set(x['looked_at']))
def fit(p):
    n=np.arange(16); y=np.log(np.maximum(p[:16],.01)); s=np.minimum(((n-n.mean())[:,None]*y).sum(0)/((n-n.mean())**2).sum(),0); return s,y.mean(0)-s*n.mean()
for chip,length in (('kingston',33),('fez',129)):
    R=[]
    for f in sorted(glob.glob(D+'ibm_%s/run*_results.npz'%chip),key=lambda f:int(re.search(r'run(\d+)_',f).group(1))):
        run=int(re.search(r'run(\d+)_',f).group(1)); Q=pulsed(chip,run)
        if not Q: continue
        z=np.load(f); T={}
        for k in z.files:
            m=re.fullmatch(r'(A\d+)__L(\d+)',k)
            if m: T.setdefault(m.group(1),{})[int(m.group(2))]=k
        if not T or max(map(len,T.values()))!=length: continue
        t=T[max(T,key=lambda b:len(T[b]))]; c={k.split('__')[0]:k for k in z.files if k.split('__')[0] in('F0','F1')}; a,b=z[c['F0']][:,Q],z[c['F1']][:,Q]; c0=a.mean(0); d=b.mean(0)-c0; one=lambda v:((v-c0)*np.conj(d)).real/abs(d)**2>.5; sep=abs(d)/np.sqrt((abs(a-c0)**2).mean(0)/2)
        X=np.stack([one(z[t[i]][:,Q]) for i in sorted(t)]); R.append((run,Q,X[:,1::2].mean(1),X[:,0::2].mean(1),sep>3))
    print('%s: %d runs with %d readings in a train: %s'%(chip,len(R),length,', '.join(str(r[0]) for r in R)))
    for nm,all_in in (('qubits whose 0 and 1 stand well apart',0),('every pulsed qubit in',1)):
        a=np.concatenate([r[2][:,r[4]|bool(all_in)] for r in R],1); b=np.concatenate([r[3][:,r[4]|bool(all_in)] for r in R],1); names=[(r[0],q) for r in R for q,o in zip(r[1],r[4]|bool(all_in)) if o]; s,u=fit(a); out=[]
        for N in (16,24,32,64,96,128):
            if N<=length: call=np.exp(u+s*(N-1)); x=b[N-1]-call; e=np.percentile([x[g.integers(0,len(x),len(x))].mean() for _ in range(4000)],[2.5,97.5]); out.append('%d called %.3f seen %.3f (off %.3f to %.3f), below the call on %d of %d'%(N,call.mean(),b[N-1].mean(),e[0],e[1],(x<0).sum(),len(x)))
        print('  %s: '%nm+' | '.join(out))
        if length>100 and not all_in: x=b[127]-np.exp(u+s*127); o=np.argsort(x); print('  farthest below the call at 128: '+', '.join('q%d in run %d, %.2f under %.2f'%(names[i][1],names[i][0],b[127][i],b[127][i]-x[i]) for i in o[:5]))
