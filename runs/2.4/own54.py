# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

import json,os,glob,numpy as np
R=os.path.expanduser('~/repo/the_show/runs/2026-10-31-darkwave-clock/'); out={}
for d in sorted(glob.glob(R+'day_*')):
    try: rec=json.load(open(d+'/job_clock.json')); Z=[np.load(d+'/raw_%s.npz'%l) for l in 'AB']
    except Exception as e: print('NOT READ',os.path.basename(d),type(e).__name__); continue
    keys=[tuple(k) for k in rec['keys']]; n=len(keys); S=rec['S']
    def val(key):
        i=keys.index(key); one=0; sh=0
        for z,j in ((Z[0],i),(Z[1],i)):
            a=z['fin_%d'%j]; b=np.unpackbits(a.astype(np.uint8),axis=1)[:,::-1][:,:len(S)]; one=one+b.sum(0,dtype=np.int64); sh+=len(b)
        return 1-2*one/sh

    D=np.hypot(val(('D','X')),val(('D','Y'))); M=np.hypot(val(('M','X')),val(('M','Y')))
    out.setdefault(rec['chip'],[]).append((os.path.basename(d),S,D,M))
rng=np.random.default_rng(6)
for c,v in out.items():
    for nm,rule in (('every seat',lambda D:D>-1),('wait above .15',lambda D:D>.15),('wait above .15, held seats out',None)):
        m=[]
        for _,S,D,M in v:
            ok=(D>.15) if rule is None else rule(D)
            if rule is None: ok=ok&~np.isin(S,[84,86])
            m.append(np.median(M[ok]/D[ok]))
        m=np.array(m); b=np.median(rng.choice(m,(5000,len(m))),axis=1)
        print(c,'|',nm,'| middle of %d runs %.4f [%.4f, %.4f] | within 2 in 100: %d | days %.3f to %.3f'%(len(m),np.median(m),*np.percentile(b,[2.5,97.5]),(abs(m-1)<=.02).sum(),m.min(),m.max()))
print('-- held seats out, as the page has it (84, 86, 144; and on marrakesh 13, 15, 111, 113, 115, 119)')
for c,v in out.items():
    h=[84,86,144]+([13,15,111,113,115,119] if 'marrakesh' in c else []); m=[]
    for _,S,D,M in v:
        S=np.array(S); ok=(D>.15)&~np.isin(S,h); m.append(np.median(M[ok]/D[ok]))
    m=np.array(m); b=np.median(rng.choice(m,(5000,len(m))),axis=1)
    print(c,'left out:',sorted(set(h)&set(S.tolist())),'of',len(S),'| %.4f [%.4f, %.4f] | within 2 in 100: %d'%(np.median(m),*np.percentile(b,[2.5,97.5]),(abs(m-1)<=.02).sum()))
    for q in sorted(set(h)&set(S.tolist())):
        i=S.tolist().index(q); r=[M[i]/D[i] for _,_,D,M in v if D[i]>.15]; print('   q%d: middle %.3f over %d runs with a wait signal above .15'%(q,np.median(r) if r else np.nan,len(r)))
