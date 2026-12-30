# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

import json,glob,os,numpy as np
H=os.path.expanduser('~/repo/'); g=np.random.default_rng(7); med=np.median
HELD={'ibm_kingston':{84,86,144},'ibm_marrakesh':{84,86,144,13,15,113,115}}; HELD_F={'ibm_fez':{84,86,144},**HELD}
def pm(a,n):
    v=np.where(np.unpackbits(np.asarray(a,np.uint8),axis=1)[:,::-1][:,:n]==1,-1.,1.); assert set(np.unique(v))<={-1.,1.}; return v
def ci(x,f='%.3f'): x=np.asarray(x); b=[med(g.choice(x,len(x))) for _ in range(5000)]; return (f+' ['+f+', '+f+']')%(med(x),*np.percentile(b,[2.5,97.5]))
def arrow(xs,ys,n): return np.hypot(np.concatenate([pm(a,n) for a in xs]).mean(0),np.concatenate([pm(a,n) for a in ys]).mean(0))
def share(s0D,s0M,D,M):
    with np.errstate(all='ignore'): w=np.log(s0D/D); p=np.log(s0M/M)
    ok=np.isfinite(w)&np.isfinite(p); return med((w/p)[ok]), med(w[ok])/(med(w[ok])+med((p-w)[ok])), np.log(med(s0D)/med(D))/np.log(med(s0M)/med(M))
print('### 5.4')
R=H+'the_show/runs/2026-10-31-darkwave-clock/'
for c in('ibm_kingston','ibm_marrakesh'):
    for lab,drop in(('every seat in',set()),('13 held out',HELD[c]),('13 held out, q111 q119 too',HELD[c]|({111,119} if 'marr' in c else set()))):
        rat=[];s18=[];s48=[];days=[];n=0
        for d in sorted(glob.glob(R+'day_*_'+c)):
            r=json.load(open(d+'/job_clock.json')); S=r['S']; m=len(S); K=[tuple(k) for k in r['keys']]; keep=np.array([q not in drop for q in S]); n=keep.sum(); day=os.path.basename(d).split('_')[1]
            Z=[np.load(d+f'/raw_{x}.npz') for x in 'AB']; A={a:arrow([z[f'fin_{K.index((a,"X"))}'] for z in Z],[z[f'fin_{K.index((a,"Y"))}'] for z in Z],m)[keep] for a in 'DM'}
            rat.append(med(A['M']/A['D'])); days.append(day)
            C=np.load(d+'/raw_C.npz'); k=[(a,s,N) for N in(4,8) for s in 'XY' for a in 'DM']
            B={(a,N):arrow([C[f'fin_{k.index((a,"X",N))}']],[C[f'fin_{k.index((a,"Y",N))}']],m)[keep] for a in 'DM' for N in(4,8)}
            s48.append(share(B['D',4],B['M',4],B['D',8],B['M',8]))
            t=glob.glob(H+f'darkwave_daily/day_{day}_*_{c}')
            if t and os.path.exists(t[0]+'/raw.npz'):
                z=np.load(t[0]+'/raw.npz'); assert json.load(open(t[0]+'/job_daily_table.json'))['S']==S
                o={a:arrow([z[f'1|{a}|X']],[z[f'1|{a}|Y']],m)[keep] for a in 'DM'}; s18.append(share(o['D'],o['M'],A['D'],A['M']))
        rat=np.array(rat); s18=np.array(s18); s48=np.array(s48)
        print(f'{c} | {lab} | seats {n} | runs {len(rat)} | kept {ci(rat)} | within 2 in 100: {(abs(rat-1)<=.02).sum()} | {rat.min():.3f} to {rat.max():.3f} | outside: '+', '.join('%s %.3f'%x for x in zip(days,rat) if abs(x[1]-1)>.02))
        for nm,s in(('1 to 8, start from the same day\'s other run',s18),('4 to 8, all in this run\'s job C',s48)): print('    share,',nm,len(s),'days | by name',ci(s[:,0]),'| middle losses',ci(s[:,1]),'| middle neighbor',ci(s[:,2]))
print('### 5.10'); Q=H+'arxiv_one_readout/reach_run/'
for c in('ibm_fez','ibm_kingston','ibm_marrakesh'):
    J=json.load(open(Q+f'job_reach_{c}.json')); z=np.load(Q+f'raw_reach_{c}.npz'); I=J['info']['layouts']
    def arm(l,mode,N):
        f=lambda s:[z[f'fin_{i}'] for i,k in enumerate(J['meta']) if (k['layout'],k['mode'],k['N'],k['setting'])==(l,mode,N,s)]
        return arrow(f('XX'),f('YY'),len(I[l]['S'])) if f('XX') else None
    z0={(l,mo):arm(l,mo,0) for l in range(3) for mo in 'DM'}; have=[k for k,v in z0.items() if v is not None]; start={}
    for l,mo in have:
        for q,v in zip(I[l]['S'],z0[l,mo]): start.setdefault(q,[]).append(v)
    if c=='ibm_fez': print('start arms, layout and mode',have)
    q=np.concatenate([I[l]['S'] for l in range(3)]); d=np.concatenate([I[l]['d'] for l in range(3)]); D=np.concatenate([arm(l,'D',8) for l in range(3)]); M=np.concatenate([arm(l,'M',8) for l in range(3)]); st=np.array([np.mean(start.get(x,[np.nan])) for x in q])
    for lab,drop in(('every seat in',set()),('held out',HELD_F[c]|({111,119} if 'marr' in c else set()))):
        k=np.array([x not in drop for x in q])
        for nm,b in(('3 links',d==3),('8 or more',(d>=8)&(d<99))):
            i=np.where(k&b)[0]; own=i[np.isfinite(st[i])]
            def ways(i,own):
                w=np.log(med(st[own])/med(D[i])); e=-np.log(med(M[i]/D[i])); a=np.log(st[own]/D[own]); p=np.log(st[own]/M[own]); return med(a/p), med(a)/(med(a)+med(p-a)), w/(w+e)
            v=ways(i,own); bs=np.array([ways(g.choice(i,len(i)),g.choice(own,len(own))) for _ in range(3000)]); lo,hi=np.nanpercentile(bs,[2.5,97.5],axis=0)
            print(f'{c} | {lab} | {nm} | readings {len(i)}, own start on {len(own)} | kept {med(M[i]/D[i]):.3f} | share by name %.2f [%.2f, %.2f] | middle losses %.2f [%.2f, %.2f] | common start %.2f [%.2f, %.2f]'%tuple(x for t in zip(v,lo,hi) for x in t))
