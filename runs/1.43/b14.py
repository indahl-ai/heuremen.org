# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
None
import json,glob,os,sys,collections,numpy as np
F=sorted(glob.glob(os.path.expanduser('~/repo/darkwave_daily/day_*_ibm_marrakesh/kick_table_*.json'))); J=[json.load(open(f))['kicks'] for f in F]; Q=[q for q in J[0]]; g=lambda q,k:np.array([np.nan if (v:=j.get(q,{}).get(k)) is None else v for j in J],float)
K={q:g(q,'coherence_kept') for q in Q}; I={q:g(q,'coherence_idle') for q in Q}
low=sorted(Q,key=lambda q:np.nanmedian(K[q][::2]))[:6]; print('picked on odd days:',[(q,'odd %.2f even %.2f'%(np.nanmedian(K[q][::2]),np.nanmedian(K[q][1::2]))) for q in low])
for q in('96','136','88','113'): print('q'+q,'highest day %.2f lowest %.2f | under .9 on %d of %d days | waiting alone keeps %.2f (%.2f to %.2f)'%(np.nanmax(K[q]),np.nanmin(K[q]),(K[q]<.9).sum(),np.isfinite(K[q]).sum(),np.nanmedian(I[q]),np.nanmin(I[q]),np.nanmax(I[q])))
print('names under .9 at the middle:',[(q,round(float(np.nanmedian(K[q])),2)) for q in Q if np.nanmedian(K[q])<.9])
for h in('1','0'):
    import subprocess
    s='''import os,sys,numpy as np,collections
os.environ['HELD']='%s'; sys.argv=['x']; sys.path.insert(0,'~/work/check_c/last_ride/logic/ll87'); import own87 as O
R,nb=O.rows()
def links(c,q,M):
    n=nb[c] if isinstance(nb,dict) and c in nb else nb; seen={q}; f={q}; d=0
    while f and not f&set(M): f={y for x in f for y in n[x]}-seen; seen|=f; d+=1
    return d
for lay in sorted({x[1] for x in R}):
    G=collections.defaultdict(list)
    for x in R:
        if x[1]==lay: G[min(links(x[0],x[2],x[6]),7)].append((abs(x[3]),x[4]))
    print('HELD',os.environ['HELD'],'layout',lay,' | '.join('%%d links: %%d of %%d turn, middle size %%.2f'%%(k,sum(a>3*e for a,e in v),len(v),np.median([a for a,e in v])) for k,v in sorted(G.items())))'''%h
    r=subprocess.run([sys.executable,'-c',s],capture_output=True,text=True); print(r.stdout or r.stderr[-600:])
