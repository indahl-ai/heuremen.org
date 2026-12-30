# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
None
import json,glob,os,numpy as np
R=os.path.expanduser('~/repo/the_show/runs/2026-10-31-darkwave-clock/')
def pm(a,n): return np.where(np.unpackbits(np.asarray(a,np.uint8),axis=1)[:,::-1][:,:n]==1,-1.,1.)
def arrow(xs,ys,n): return np.hypot(np.concatenate([pm(a,n) for a in xs]).mean(0),np.concatenate([pm(a,n) for a in ys]).mean(0))
k=[(a,s,N) for N in(4,8) for s in 'XY' for a in 'DM']; t=[]
for d in sorted(glob.glob(R+'day_*_ibm_kingston')):
    r=json.load(open(d+'/job_clock.json')); S=r['S']; K=[tuple(x) for x in r['keys']]; m=len(S); j=S.index(147); Z=[np.load(d+f'/raw_{x}.npz') for x in 'AB']; C=np.load(d+'/raw_C.npz')
    ab=[[arrow([z[f'fin_{K.index((a,"X"))}']],[z[f'fin_{K.index((a,"Y"))}']],m)[j] for a in 'MD'] for z in Z]
    both=[arrow([z[f'fin_{K.index((a,"X"))}'] for z in Z],[z[f'fin_{K.index((a,"Y"))}'] for z in Z],m)[j] for a in 'MD']
    c={N:[arrow([C[f'fin_{k.index((a,"X",N))}']],[C[f'fin_{k.index((a,"Y",N))}']],m)[j] for a in 'MD'] for N in(4,8)}
    v=[both[0]/both[1]]+[x[0]/x[1] for x in ab]+[c[4][0]/c[4][1],c[8][0]/c[8][1]]; t.append(v)
    print(os.path.basename(d).split('_')[1],'kingston q147 kept over an equal wait: eight pulses %.2f (jobs A %.2f, B %.2f) | job C, four pulses %.2f, eight pulses %.2f | wait signal %.2f'%(*v,both[1]))
t=np.array(t); print('runs',len(t),'| eight pulses %.2f to %.2f, above 1 on %d | job C eight %.2f to %.2f, above 1 on %d | job C four, middle %.2f'%(t[:,0].min(),t[:,0].max(),(t[:,0]>1).sum(),t[:,4].min(),t[:,4].max(),(t[:,4]>1).sum(),np.median(t[:,3])))
