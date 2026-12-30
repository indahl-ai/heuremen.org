# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
import sys,json,gzip,zipfile,re,numpy as np
ZIP='~/repo/qia_leads/claims_dl/c31_z24460300/pkg.zip'
P='Vicari_2026_Walsh_codes_v3_1_package/ibm_zz/runs/'
DT=4e-9; TAU=100e-6; SZ_L=0.55; SZ_D=0.05; SZ_C=0.2; NB=2000
def outcome(lo,hi,size):
    if not(np.isfinite(lo) and np.isfinite(hi)): return 'NO_INTERVAL_FORMABLE'
    if lo<=0<=hi and (hi>=size or lo<=-size): return 'CANNOT_TELL(TOO_WIDE)'
    if lo>size: return 'ABOVE'
    if hi<-size: return 'BELOW'
    if lo>=-size and hi<=size: return 'CONSISTENT'
    return 'CANNOT_TELL(STRADDLES_EDGE)'
def table(specs,counts,pairs):
    T={}
    for sp in specs:
        if sp['kind']=='spam': continue
        i=sp['index']; r=sp['role']; out=[]
        for p in range(len(pairs)):
            c=np.zeros(4)
            for bs,n in counts[i].items():
                t=int(bs[-1-(2*p+r)]); s=int(bs[-1-(2*p+(1-r))]); c[2*t+s]+=n
            out.append(c)
        T[i]=np.array(out)
    return T
def load_real():
    z=zipfile.ZipFile(ZIP); names=[i.filename for i in z.infolist()]; jobs=[]
    for camp in ('campaign_2026-11-18T153501Z','campaign2_2026-11-19'):
        for jd in sorted({n.split('/jobs/')[1].split('/')[0] for n in names if camp in n and '/jobs/' in n}):
            b=P+camp+'/jobs/'+jd+'/'
            specs=json.loads(z.read(b+'pub_order.json'))['specs']; counts=json.loads(gzip.decompress(z.read(b+'counts.json.gz')))
            pairs=json.loads(z.read(b+'layout.json'))['pairs']
            bb=json.loads(gzip.decompress(z.read(b+'backend_before.json.gz')))['properties']['general']
            stated={}
            for p in pairs:
                nm='zz_%d%d'%(p[0],p[1]); m=[x for x in bb if x.get('name')==nm]
                stated[tuple(p)]=m[0]['value']*1e9 if len(m)==1 else None
            jobs.append(dict(name=jd,camp=camp,kind=('cal' if jd.startswith('cal') else 'monitor'),specs=specs,T=table(specs,counts,pairs),pairs=pairs,stated=stated))
    return jobs
def arm(job,p,r,kind,s,k_or_delay=None,sel=True,delay=None):

    P=[]; kept=0; tot=0
    for k in range(4):
        c=np.zeros(4)
        for sp in job['specs']:
            if sp['kind']==kind and sp['role']==r and sp['s']==s and sp['k']==k and (delay is None or sp['delay_dt']==delay):
                c+=job['T'][sp['index']][p]
        exp=(1-s if kind=='jazz' else s)^0 if False else ((1-s) if kind=='jazz' else s)
        if sel: n1,n0=c[2*1+exp],c[2*0+exp]
        else: n1,n0=c[2]+c[3],c[0]+c[1]
        kept+=n1+n0; tot+=c.sum(); P.append(n1/(n1+n0) if n1+n0>0 else np.nan)
    v=(P[0]-P[2])-1j*(P[1]-P[3]); return v,abs(v),kept,tot
def dphi(job,p,r,kind,sel=True,delay=None):
    v1=arm(job,p,r,kind,1,sel=sel,delay=delay)[0]; v0=arm(job,p,r,kind,0,sel=sel,delay=delay)[0]
    return np.angle(v1*np.conj(v0))
def cal_fit(job,p,r,sel=True):
    ds=sorted({sp['delay_dt'] for sp in job['specs'] if sp['kind']=='jazz' and sp['delay_dt']>0})
    taus=np.array([2*d*DT for d in ds]); ph=[dphi(job,p,r,'jazz',sel,d) for d in ds]; u=[]
    for x in ph:
        prev=u[-1] if u else 0.0; u.append(x+2*np.pi*np.round((prev-x)/(2*np.pi)))
    u=np.array(u); slope=(taus*u).sum()/(taus**2).sum(); dev=np.abs(u-slope*taus).max()
    ctrl=[dphi(job,p,r,'ctrl',sel,d) for d in ds]
    return taus,u,slope,dev,ctrl[-1]
def per_job_values(job,p,r,pred,sel=True):
    x=dphi(job,p,r,'jazz',sel); x=x+2*np.pi*np.round((pred-x)/(2*np.pi))
    xc=dphi(job,p,r,'ctrl',sel)
    Dj=arm(job,p,r,'jazz',1,sel=sel)[1]-arm(job,p,r,'jazz',0,sel=sel)[1]
    Dc=arm(job,p,r,'ctrl',1,sel=sel)[1]-arm(job,p,r,'ctrl',0,sel=sel)[1]
    return x,xc,Dj,Dc
def boot(v,seed):
    r=np.random.default_rng(seed); v=np.array(v); n=len(v)
    m=np.array([v[r.integers(0,n,n)].mean() for _ in range(NB)]); return np.percentile(m,[2.5,97.5])
def analyze(jobs,sel=True,verbose=True):
    cal={j['camp']:j for j in jobs if j['kind']=='cal'}; mon=[j for j in jobs if j['kind']=='monitor']
    res={}
    pairs_all=sorted({tuple(p) for j in mon for p in j['pairs']})
    for pr in pairs_all:
        for r in (0,1):
            kg=[];vals=[]
            for j in mon:
                if list(pr) not in j['pairs']: continue
                p=j['pairs'].index(list(pr)); cj=cal[j['camp']]; pc=cj['pairs'].index(list(pr))
                taus,u,slope,dev,c100=cal_fit(cj,pc,r,sel); pred=slope*TAU
                kg_ok=(dev<=SZ_C and abs(c100)<=SZ_C)
                vals.append((j['name'],)+per_job_values(j,p,r,pred,sel)+(pred,j['stated'][pr],kg_ok,dev,c100))
            res[(pr,r)]=vals
    return res
def summarize(res,label=''):
    rows={}
    for (pr,r),vals in sorted(res.items()):
        x=np.array([v[1] for v in vals]); xc=np.array([v[2] for v in vals]); Dj=np.array([v[3] for v in vals]); Dc=np.array([v[4] for v in vals])
        st=np.array([v[6] if v[6] else np.nan for v in vals]); zeta=x/(2*np.pi*TAU); R=np.abs(zeta)/st
        kgs=set((v[7]) for v in vals)
        out={}
        for nm,a,sz in (('dphi_jazz',x,SZ_L),('dphi_ctrl',xc,SZ_C),('D_jazz',Dj,SZ_D),('D_ctrl',Dc,SZ_D)):
            o=[];iv=[]
            for sd in (1,2): lo,hi=boot(a,sd); o.append(outcome(lo,hi,sz)); iv.append((lo,hi))
            out[nm]=(a.mean(),iv[0],o[0],o[0]==o[1])
        lo,hi=boot(R,1); out['R']=(np.nanmean(R),(lo,hi))
        out['zeta_kHz']=np.mean(zeta)/1e3
        out['kg']=(sum(v[7] for v in vals),len(vals)); out['n']=len(vals)
        rows[(pr,r)]=out
    return rows
