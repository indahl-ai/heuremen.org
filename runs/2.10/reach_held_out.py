# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.


import os,sys,io,contextlib,numpy as np
R=os.path.expanduser('~/repo/arxiv_one_readout/reach_run'); sys.path.insert(0,os.path.join(R,'..','deciding_runs')); os.chdir(R)
_a=sys.argv; sys.argv=sys.argv[:1]
with contextlib.redirect_stdout(io.StringIO()): import analyze as A
sys.argv=_a
rng=np.random.default_rng(20261220); allp={}
for chip in ('ibm_fez','ibm_kingston','ibm_marrakesh'):
    with contextlib.redirect_stdout(io.StringIO()): J=A.Job('reach',chip,R)
    I=J.info; lays=I['layouts']; shots=J.rec['shots']
    d=np.concatenate([np.array(l['d']) for l in lays])
    OUT={84,86}|({13,15,111,113,115,119} if 'marrakesh' in chip else set()); names=np.concatenate([np.array(l['S']) for l in lays]); keep=~np.isin(names,list(OUT)); print(chip,'readings left out',int((~keep).sum()))
    arr=lambda mode,st: np.concatenate([J.mean_pm((0,1),'fin',len(l['S']),layout=k,mode=mode,N=I['N'],setting=st) for k,l in enumerate(lays)])
    coD=np.hypot(arr('D','XX'),arr('D','YY')); coM=np.hypot(arr('M','XX'),arr('M','YY'))
    ok=coD>=5/np.sqrt(2*shots); ok&=keep; r=coM/coD
    line=[]
    for lo_,hi_,lab in [(3,4,'d=3'),(4,5,'d=4'),(5,6,'d=5'),(6,7,'d=6'),(7,8,'d=7'),(8,99,'d>=8')]:
        s=ok&(d>=lo_)&(d<hi_); v=r[s]
        if len(v)<5: continue
        b=[np.median(rng.choice(v,len(v))) for _ in range(5000)]; l,h=np.percentile(b,[2.5,97.5])
        line.append('%s %.3f [%.3f,%.3f] n%d'%(lab,np.median(v),l,h,len(v))); allp.setdefault(lab,[]).extend(v)
    print('%-14s %s | dropped below floor %d of %d'%(chip,' | '.join(line),int((~ok).sum()),len(ok)))
print('pooled 3 chips:',' | '.join('%s %.3f (n%d)'%(k,np.median(v),len(v)) for k,v in allp.items()))
