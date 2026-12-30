# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
None
import json,sys,numpy as np
H='~/repo/the_show/runs/2026-10-31-keystone'; sys.path.insert(0,H); import keystone as K
for c in('kingston','marrakesh'):
    chip='ibm_'+c; keys=[tuple(k) for k in json.load(open(f'{H}/job_keystone_{chip}.json'))['keys']]; Z={l:np.load(f'{H}/raw_keystone_{chip}_{l}.npz') for l in 'AB'}; T=K.table(chip); g=np.random.default_rng(1); pr=[tuple(p) for p in T['pairs']]
    r=K.read_P({(k[1],k[2]):[Z[l][f'fin_{keys.index(k)}'] for l in 'AB'] for k in keys if k[0]=='P'},pr,g); d,m=r['D']['conc'],r['M']['conc']
    print(c,'pairs',len(pr),'with some to lose',int((d>0).sum()),'lost all of it',[('q%d'%a,'q%d'%b) for (a,b),x,y in zip(pr,d,m) if x>0 and y<=0])
    for (a,b),x,y in sorted(zip(pr,d,m),key=lambda z:z[2]-z[1]): print('  q%d q%d no light %.3f, four pulses %.3f, change %+.3f'%(a,b,x,y,y-x))
