# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
None
import os,sys
for _k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','VECLIB_MAXIMUM_THREADS','MKL_NUM_THREADS'): os.environ[_k]='1'
import csv,json,zlib,hashlib
from concurrent.futures import ProcessPoolExecutor
import multiprocessing as mp
import numpy as np
D=os.path.dirname(os.path.abspath(__file__))+'/'; H=os.path.expanduser('~/repo/DISCO/holes'); ten=lambda v:10.**np.asarray(v); CPU=int(os.environ.get('CPU',4)); num=float; FORK=mp.get_context('spawn' if os.name=='nt' else 'fork')
seal=open(D+'CLIMBS_UP_RULE.sha256').read()
for f in ('CLIMBS_UP_RULE.md','CLIMBS_UP_NOTE1.md','CLIMBS_UP_NOTE2.md','CLIMBS_UP_NOTE3.md','CLIMBS_UP_NOTE4.md','CLIMBS_UP_NOTE5.md'): assert hashlib.sha256(open(D+f,'rb').read()).hexdigest() in seal,f
SET=os.environ.get('SET',''); MODE=(sys.argv[1:] or ['none'])[0]; sys.argv=['x','none']
def ex(f,sub=()):
    s=open(H+'/'+f).read()
    for a,b in sub: assert s.count(a)==1,(f,a); s=s.replace(a,b)
    d={'__file__':H+'/'+f,'__name__':'x'}; exec(compile(s,f,'exec'),d); return d
PK=list(csv.DictReader(open(D+'pick'+SET+'.tsv'),delimiter='\t')); CL=list(dict.fromkeys(r['climb'] for r in PK))
P=ex('ah35_pitch.py'); BAND=(P['FB'],P['LB'],P['CUM']); _f=np.geomspace(1/256,64,400); WIDE=(_f,np.log10(_f),np.array([2/np.pi*(np.arctan(_f/10**v)-np.arctan(_f[0]/10**v)) for v in P['G']])); WHALF=json.load(open(H+'/ah35_pitch_widen.json')).get('half') or 1; G,I=P['G'],P['I']
NAMES=('all the power','in my band','lower hump')
def beats(Q,M,L,seed):
    F=P['fit'](Q,M,L); T,none,A,E,V=F; out=[]
    for z in (WIDE,BAND): P['FB'],P['LB'],P['CUM']=z; q=P['read'](F,WHALF,np.random.default_rng(seed))[0]; out+=[q[0],max(q[2]-q[1],.04)/3.92]
    P['FB'],P['LB'],P['CUM']=BAND; w=np.exp(T-T.max()); w/=w.sum(); u=w*((A>0)&(E>0)); u=u/u.sum() if u.sum()>0 else w; v=G[I]; m=(u*v).sum(); return np.array(out+[m,np.sqrt((u*(v-m)**2).sum()+.04**2/12)]),2*max(T.max()-none,0)
def line(x,y,e):
    s=np.full(y.shape[:-1]+(1,),.08); n=y.shape[-1]
    for _ in range(12):
        w=1/(e**2+s**2); W=w.sum(-1,keepdims=True); xm,ym=(w*x).sum(-1,keepdims=True)/W,(w*y).sum(-1,keepdims=True)/W; S=(w*(x-xm)**2).sum(-1,keepdims=True); b=(w*(x-xm)*(y-ym)).sum(-1,keepdims=True)/np.maximum(S,1e-12); r=y-ym-b*(x-xm); s=np.sqrt(np.maximum((w*(r**2-e**2)).sum(-1,keepdims=True)/W,1e-4))
    return b[...,0],s[...,0],(1/np.sqrt(np.maximum(S,1e-12))*np.sqrt(n/max(n-2,1)))[...,0]
def make1(r):
    if 'B' not in make1.__dict__: make1.B=ex('ah35_spectra.py',[("(num('TIME_SINCE_SAA') > 30)","(num('TIME_SINCE_SAA') > 5)")]); make1.B['D']=D
    c=sum(num(r[k]) for k in ('l24','l49','l920')); return r['pointing'],make1.B['one'](r['pointing'],not c>40),c
if MODE=='make':
    U=list({r['pointing']:r for r in PK}.values()); S,M={},[]
    with ProcessPoolExecutor(CPU,mp_context=FORK) as p:
        for o,s,c in p.map(make1,U,chunksize=4):
            if s is not None: S['P_'+o]=s[2]; M.append((o,s[0],s[1],s[3],s[4],c))
    np.savez_compressed(D+'spec'+SET+'.npz',obs=np.array([m[0] for m in M]),meta=np.array([m[1:] for m in M],float),**S); k={m[0]:m for m in M}; print('MADE. Nothing about any beat is printed here')
    for c in CL:
        v=[r for r in PK if r['climb']==c]; g=[k[r['pointing']] for r in v if r['pointing'] in k]; print('  %-26s %2d of %2d pointings give a spectrum | seconds %d to %d, middle %d | without: %s'%(c,len(g),len(v),min(a[1]*a[2] for a in g),max(a[1]*a[2] for a in g),np.median([a[1]*a[2] for a in g]),[r['pointing'] for r in v if r['pointing'] not in k] or 'none'))
    sys.exit()
Z=np.load(D+'spec'+SET+'.npz'); OB=list(map(str,Z['obs'])); META=dict(zip(OB,Z['meta'])); P['META']=META; P['frac']=lambda o: float(np.clip(META[o][4]/max(META[o][2]/META[o][3],1e-9),.02,.99))
R_={c:[r for r in PK if r['climb']==c and r['pointing'] in META and r['state']!='none' and num(r['l49'])>0 and np.isfinite(num(r['color']))] for c in CL}; X=lambda v:np.log10([num(r['l49']) for r in v])
def sets(c):
    up=[r for r in R_[c] if r['part']=='up']; dn=[r for r in R_[c] if r['part']=='down']; m=np.median(X(up)); out={'full climb':up,'fainter half':[r for r in up if num(r['l49'])<=10**m*1.00001],'brighter half':[r for r in up if num(r['l49'])>10**m*1.00001]}
    if dn: lo,hi=min(X(dn))-1e-9,max(X(dn))+1e-9; s=[r for r,x in zip(up,X(up)) if lo<=x<=hi]; out.update({'up, same light':s,'down, same light':dn})
    return out
NS,BB=30,np.linspace(-2.1,.9,14)
def shape(k):
    g=np.random.default_rng([k,2512]); fam=P['FAM'][k%3]; gp,kk,v,q,vq=g.uniform(.6,1.4),g.uniform(.35,.65),g.uniform(.2,.45)**2,g.uniform(4,14),g.uniform(.04,.12)**2; lor=P['lor']
    def at(cen):
        a,b=ten(cen-gp/2),ten(cen+gp/2)
        if fam=='twice bent': bent=lambda f:1/(1+(f/a)**4)**.25/(1+(f/b)**4)**.25; y=np.geomspace(1e-4,200,4000); ar=np.trapezoid(bent(y),y); return lambda f:v*bent(f)/ar
        two=lambda f:v*(kk*lor(f,a)+(1-kk)*lor(f,b))
        if fam=='two humps': return two
        f0=b*.9; u=f0/2/q; return lambda f:two(f)+vq*u/np.pi/((f-f0)**2+u*u)
    return at
def bank1(o):
    part=D+'bankparts/%s%s.npy'%(o,SET); u=P['frac'](o); assert np.isfinite(u),(o,'no light on file, so nothing to plant')
    if os.path.exists(part): return o,np.load(part)
    out=np.zeros((NS,len(BB),6))
    for k in range(NS):
        g=np.random.default_rng([k,zlib.crc32(o.encode())]); at=shape(k)
        for j,b in enumerate(BB): Q,M,L=P['plant'](o,at(b),g); out[k,j]=beats(Q,M,L,k)[0]
    np.save(part,out); return o,out
if MODE=='bank':
    os.makedirs(D+'bankparts',exist_ok=True); use=sorted({r['pointing'] for c in CL for r in R_[c] if r['part'] in('up','down')}); print('planted at %d pointings; on file but on no line, so not planted: %s'%(len(use),[o for o in OB if o not in use]),flush=True)
    with ProcessPoolExecutor(CPU,mp_context=FORK) as p: B=dict(p.map(bank1,use))
    np.savez_compressed(D+'bank'+SET+'.npz',**B); print('bank: %d pointings x %d shapes x %d beats, numbers missing: %d'%(len(B),NS,len(BB),sum((~np.isfinite(b)).sum() for b in B.values())))
SC=(.03,.07,.15)
def worlds(rows,pw,pl,s,half,n,seed,cen):
    g=np.random.default_rng([seed,half,int(pw*10),int(100*s),pl=='light']); x=X(rows); m=x.mean(); sd=max(x.std(),1e-6); t=np.broadcast_to(x,(n,len(x))).copy()
    if pl=='light': z=min(s,.7*sd); lam=1-(z/sd)**2; t=m+lam*(x-m)+g.normal(0,z*np.sqrt(lam),t.shape)
    b=cen[:,None]+(t-m)/pw+(g.normal(0,s,t.shape) if pl=='beat' else 0); b=np.clip(b,BB[0],BB[-1]); k=g.integers(NS//2,size=n)*1+half*(NS//2); q=(b-BB[0])/(BB[1]-BB[0]); j=np.minimum((q+g.random(b.shape)).astype(int),len(BB)-1); B=np.stack([BK[r['pointing']] for r in rows]); v=B[np.arange(len(rows)),k[:,None],j]; return v[...,::2]+(b-BB[j])[...,None],v[...,1::2],x
def slopes(rows,*a):
    y,e,x=worlds(rows,*a); return [line(x,y[...,j],e[...,j]) for j in range(3)]
if MODE in ('score','read'):
    BK=np.load(D+'bank'+SET+'.npz'); BK={k:BK[k] for k in BK.files}
def said(b,h): lo,hi=b-h,b+h; two=(lo<=.5)&(.5<=hi); one=(lo<=1)&(1<=hi); return two,one
if MODE=='score':
    n=1500; OUT={}; cen=lambda s:np.random.default_rng(s).uniform(-1.3,0,n)
    print('PLANTED WORLDS, %d a box. Widening set on shapes 0-14, all counts on shapes 15-29. In 100, at scatter .03 / .07 / .15, the worse of scatter in the beat and in the light:'%n)
    print('a planted 2 called TOWARD, a planted 1 called STRAIGHT, a planted 1 wrongly called TOWARD, planted power held by the range; * = READABLE')
    for i,c in enumerate(CL):
        OUT[c]={}; ss=sets(c)
        for nm,rows in ss.items():
            if len(rows)<3: OUT[c][nm]=None; print('  %-24s %-17s %2d rows: too few for a line'%(c,nm,len(rows))); continue
            OUT[c][nm]={}
            for j,ru in enumerate(NAMES):
                t=[]; OUT[c][nm][ru]={}
                for s in SC:
                    a={(pw,pl):slopes(rows,pw,pl,s,0,n,i,cen(1))[j] for pw in(1,2) for pl in('beat','light')}; wd=max(1.,max(np.quantile(abs(b-1/k[0])/(1.96*e),.95) for k,(b,_,e) in a.items())); a={(pw,pl):slopes(rows,pw,pl,s,1,n,i+50,cen(2))[j] for pw in(1,2) for pl in('beat','light')}; w={k:said(b,1.96*wd*e) for k,(b,_,e) in a.items()}
                    T=min((w[2,p][0]&~w[2,p][1]).mean() for p in('beat','light')); O=min((w[1,p][1]&~w[1,p][0]).mean() for p in('beat','light')); F=max((w[1,p][0]&~w[1,p][1]).mean() for p in('beat','light')); cv=min((abs(b-1/k[0])<=1.96*wd*e).mean() for k,(b,_,e) in a.items()); own=np.median(np.concatenate([a[k][1] for k in a])); ok=bool(T>=.8 and O>=.8); OUT[c][nm][ru][str(s)]=dict(widen=float(wd),two=100*T,one=100*O,wrong=100*F,held=100*cv,own=float(own),readable=ok); t.append('%3.0f %3.0f %2.0f %3.0f%s x%.1f'%(100*T,100*O,100*F,100*cv,'*' if ok else ' ',wd))
                if j==0 or nm=='full climb': print('  %-24s %-17s %2d rows x%-5.2f %-13s '%(c if nm=='full climb' and j==0 else '',nm if j==0 else '',len(rows),10**np.ptp(X(rows)),ru)+' | '.join(t))
        if 'down, same light' in ss and min(len(ss['up, same light']),len(ss['down, same light']))>=5:
            u,d=ss['up, same light'],ss['down, same light']; OUT[c]['gap']={}
            for j,ru in enumerate(NAMES):
                t=[]; OUT[c]['gap'][ru]={}
                for s in SC:
                    def gap(pu,pd,pl,h,q): a,b=slopes(u,pu,pl,s,h,n,q,cen(3+h))[j],slopes(d,pd,pl,s,h,n,q+7,cen(3+h))[j]; return b[0]-a[0],np.hypot(a[2],b[2])
                    wd=max(1.,max(np.quantile(abs(v-t0)/(1.96*e),.95) for pl in('beat','light') for pu,pd,t0 in((1,1,0),(2,2,0),(2,1,.5)) for v,e in[gap(pu,pd,pl,0,i+100)])); f=min(((v-1.96*wd*e)>0).mean() for pl in('beat','light') for v,e in[gap(2,1,pl,1,i+200)]); z=max(((v-1.96*wd*e)>0).mean() for pl in('beat','light') for k in(1,2) for v,e in[gap(k,k,pl,1,i+300)]); OUT[c]['gap'][ru][str(s)]=dict(widen=float(wd),found=100*f,wrong=100*z,readable=bool(f>=.8)); t.append('found %3.0f, wrong %2.0f%s x%.1f'%(100*f,100*z,'*' if f>=.8 else ' ',wd))
                if j==0: print('  %-24s GAP at the same light, up 2 and down 1 planted: '%''+' | '.join(t))
    json.dump(OUT,open(D+'score'+SET+'.json','w'),indent=1)
