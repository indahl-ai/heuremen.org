# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

import json,os,re,glob,collections,multiprocessing as mp,numpy as np,warnings; warnings.filterwarnings('ignore')
import equation as E; P=E.P
RO=json.load(open(os.path.expanduser('~/repo/parallax/out/qubit_fifth_run/data/reads/lookwide_roles_ibm_fez.json')))
E.CAT.append(dict(chips=['ibm_fez'],runs=[901,902,903],looked_at=RO['far'],clock_to_witness=RO['witness_of']))
MK=(16,24,32,64,96,128)
def one(a):
    chip,run=a; e=[x for x in E.CAT if 'ibm_'+chip in x['chips'] and int(run) in x['runs']]
    if not e: return None
    z=np.load(f'{P}ibm_{chip}/run{run}_results.npz'); g=collections.defaultdict(dict); last={}
    for k in z.files:
        b,r=k.split('__'); i=int(r[1:])
        if re.fullmatch(r'A\d+',b): g[b][i]=k
        if b in('F0','F1') and i>last.get(b,(0,))[0]: last[b]=(i,k)
    if not g or len(last)<2: return None
    b=max(g,key=lambda x:len(g[x])); n=len(g[b]);
    if n<24: return None
    Q=sorted(set(e[0]['looked_at'])); f0,f1=z[last['F0'][1]][:,Q],z[last['F1'][1]][:,Q]; c0=f0.mean(0); d=f1.mean(0)-c0; ok=abs(d)/np.sqrt((abs(f0-c0)**2).mean(0)/2)>3
    a=np.stack([z[g[b][i]][:,Q] for i in sorted(g[b])]); B=((((a-c0)*np.conj(d)).real/abs(d)**2)>.5)[:,:,ok]
    tr,te=B[:16,1::2],B[:,0::2]; w1=tr[:-3]&tr[1:-2]; w0=~tr[:-3]&~tr[1:-2]; dn=(w1&~tr[2:-1]&~tr[3:]).sum((0,1))/np.maximum(w1.sum((0,1)),1); up=(w0&tr[2:-1]&tr[3:]).sum((0,1))/np.maximum(w0.sum((0,1)),1)
    P1=tr[0].mean(0); inf=up/np.maximum(up+dn,1e-9); pred=lambda N:float(np.mean(inf+(P1-inf)*(1-dn-up)**(N-1)));
    fl=lambda N:float(np.mean(P1*(1-dn)**(N-1)))
    return dict(chip=chip,run=run,n=n,q=int(ok.sum()),d=float(np.median(dn)),u=float(np.median(up)),r={N:(pred(N),fl(N),float(te[N-1].mean())) for N in MK if N<=n})
if __name__=='__main__':
    todo=[(f.split('/')[-2][4:],re.search(r'run(\d+)_',f).group(1)) for f in sorted(glob.glob(P+'*/run*_results.npz')) if f.split('/')[-2][4:] in E.L]
    with mp.Pool(6) as p: R=[r for r in p.map(one,todo,chunksize=4) if r]
    json.dump(R,open('energy_equation_rows.json','w'))
    for key in sorted({(r['chip'],r['n']) for r in R}):
        v=[r for r in R if (r['chip'],r['n'])==key]; print(f"{key[0]:10s} train {key[1]:3d} runs {len(v):2d} qubits {np.median([r['q'] for r in v]):.0f} | fall/pulse {np.median([r['d'] for r in v]):.4f} rise/pulse {np.median([r['u'] for r in v]):.4f} | "+'  '.join(f"N={N}: predicted {np.median([r['r'][N][0] for r in v]):.3f} seen {np.median([r['r'][N][2] for r in v]):.3f} (off {np.median([r['r'][N][2]-r['r'][N][0] for r in v]):+.3f}, range {min(r['r'][N][2]-r['r'][N][0] for r in v):+.3f} to {max(r['r'][N][2]-r['r'][N][0] for r in v):+.3f})" for N in MK if N<=key[1]))
