# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

import numpy as np,re,json,collections,multiprocessing as mp,attack as T
E=T.E
def lev(a):
    c,run=a; e=[x for x in E.CAT if 'ibm_'+c in x['chips'] and int(run) in x['runs']][0]; z=np.load(f'{E.P}ibm_{c}/run{run}_results.npz'); f=set(z.files); last=lambda b:z[max([k for k in f if k.startswith(b+'__')],key=lambda k:int(k.split('__L')[1]))]
    F0,F1=last('F0'),last('F1'); c0=F0.mean(0); d=F1.mean(0)-c0; sep=abs(d)/np.sqrt((abs(F0-c0)**2).mean(0)/2); q=[x for x in sorted(set(e['looked_at'])) if sep[x]>3]
    b=[k for k in ('K9|X__L1','K8|X__L1','K4|X__L1') if k in f]; o=T.one(a)
    if not b or not o: return None
    p=float(np.mean(((z[b[0]][:,q]-c0[q])*np.conj(d[q])).real/abs(d[q])**2>.5)); t=o['turn']; return c,run,p,len(set(e['looked_at'])),(t['byd'],t['n']) if t else None,o['time']['eq'],o['time']['factor']
if __name__=='__main__':
    rows=[(r['chip'],r['run']) for r in json.load(open('turn_equation_rows.json'))]
    with mp.Pool(6) as p: R=[r for r in p.map(lev,rows,chunksize=4) if r]
    g=collections.defaultdict(list)
    for r in R: g[(r[0],'empty' if r[2]<.05 else 'full' if r[2]>.9 else 'mixed')].append(r)
    for k,v in sorted(g.items()):
        d={nm:[1.*x[4][0][nm][2] for x in v if x[4] and nm in x[4][0]] for nm in ('touching','1-2','beyond 2')}
        print(f"{k[0]:10s} {k[1]:5s} runs {len(v):2d} start-1 share {np.median([x[2] for x in v]):.2f} | turn deg/pulse "+'  '.join(f"{nm} {np.median(x):+.2f} (runs {min(x):+.2f} to {max(x):+.2f})" for nm,x in d.items() if x)+f" | time equation miss {np.median([x[5] for x in v]):.3f}")
