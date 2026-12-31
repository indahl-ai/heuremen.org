# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import numpy as np,json,glob,os,re
from concurrent.futures import ProcessPoolExecutor
B=os.path.expanduser('~/repo/'); P=B+'parallax/out/qubit_fifth_run/data/fire/'; CAT=json.load(open(B+'checks/layout_catalog.json')); FILL=('straight in the log','curve','stretched','straight')
L={'fez':1.66,'kingston':2.18,'pittsburgh':2.18,'boston':2.18,'marrakesh':2.684,'aachen':2.18,'phoenix':1.94}
TAU,BET=[v.ravel() for v in np.meshgrid(np.exp(np.linspace(np.log(3),np.log(6000),120)),np.linspace(.4,4,37))]
def fills(t,ts,c):
    c=np.maximum(c,1e-3); y=np.log(c); hi=int(np.clip(np.searchsorted(ts,t),1,len(ts)-1)); lo=hi-1; x=[lo-1,lo,hi] if lo else ([lo,hi,hi+1] if hi+1<len(ts) else [lo,hi]); f=(t-ts[lo])/(ts[hi]-ts[lo]); m=np.exp(-(ts[:,None]/TAU)**BET); i=((c[:,None]-m)**2).sum(0).argmin()
    return [np.exp(y[lo]+f*(y[hi]-y[lo])),np.exp(sum(y[n]*np.prod([(t-ts[k])/(ts[n]-ts[k]) for k in x if k!=n]) for n in x)),np.exp(-(t/TAU[i])**BET[i]),c[lo]+f*(c[hi]-c[lo])]
def one(f):
    chip=f.split('/')[-2][4:]; run=int(re.search(r'run(\d+)_',f).group(1)); e=[x for x in CAT if 'ibm_'+chip in x['chips'] and run in x['runs']]
    if chip not in L or not e or not e[0].get('clock_to_witness'): return None
    z=np.load(f); last={}
    for k in z.files:
        b,r=k.split('__'); r=int(re.sub(r'\D','',r))
        if r>last.get(b,(-1,))[0]: last[b]=(r,k)
    if not {'F0','F1','T0|X','T0|Y'}<=set(last): return None
    A=lambda b:np.asarray(z[last[b][1]]); F0,F1=A('F0'),A('F1'); c0=F0.mean(0); u=F1.mean(0)-c0; sep=abs(u)/np.sqrt((abs(F0-c0)**2).mean(0)/2); C={}
    def lv(b): q=2*np.real((A(b)-c0)*np.conj(u))/abs(u)**2-1; return q.mean(0),q.var(0)/len(q)
    def pw(a):
        if a not in C: (x,ex),(y,ey)=lv(a+'|X'),lv(a+'|Y'); C[a]=x*x+y*y-ex-ey,np.hypot(x,y)
        return C[a][0]
    lab={}
    for c in json.load(open(f.replace('results.npz','meta.json'))).get('circuits',[]):
        m=re.match(r'^K(\d+)\|X$',c.get('key',''))
        if m and 'n_looks' in c: lab.setdefault(int(c['n_looks'])-1,'K'+m.group(1))
    w=e[0]['clock_to_witness']; near=[int(q) for q in w if int(q) not in e[0]['looked_at']]; p0=pw('T0'); clear=[q for q in near if C['T0'][1][q]>.15 and sep[q]>3 and sep[w[str(q)]]>3]; ts=np.array([t for t in(0,10,20,30,60,120) if f'T{t}|X' in last],float); o={}
    if len(clear)<5 or len(ts)<3: return None
    for nm,W in(('clear neighbors',clear),('every neighbor, faint ones too',near)):
        g=lambda a:np.sqrt(max(pw(a)[W].mean(),1e-6)/max(p0[W].mean(),1e-6)); y=np.array([g('T%d'%t) for t in ts])
        for n in(9,24,32):
            if n in lab and lab[n]+'|X' in last and ts[-1]>=n*L[chip]: o[nm,n]=[g(lab[n])/v for v in fills(n*L[chip],ts,y)]
        if 9 in lab and 20 in ts and 0<20-9*L[chip]<1: o[nm,'over the 20 wait']=[g(lab[9])/g('T20')]
        for t in(20,30):
            if t in ts and ts[-1]>t and any(('clear neighbors',n) in o for n in(9,24,32)): k=ts!=t; o[nm,'plant %d'%t]=[y[~k][0]/v for v in fills(t,ts[k],y[k])]
    return chip,run,len(clear),len(near),o
def ci(v): v=np.array(v); r=[np.percentile(np.median(v[np.random.default_rng(s).integers(0,len(v),(4000,len(v)))],1),[2.5,97.5]) for s in(1,2)]; return '%.3f (%.3f to %.3f) seed 2 (%.3f to %.3f)'%(np.median(v),*r[0],*r[1])
if __name__=='__main__':
    assert abs(fills(15.,np.array([0,10,20,30.]),np.exp(-np.array([0,10,20,30.])/40))[1]-np.exp(-15/40))<1e-9
    with ProcessPoolExecutor(5) as ex: R=[r for r in ex.map(one,sorted(glob.glob(P+'*/run*_results.npz')),chunksize=8) if r]
    for nm in('clear neighbors','every neighbor, faint ones too'):
        print('\n'+nm.upper())
        for n in(9,24,32):
            six=[r for r in R if r[0]!='phoenix' and (nm,n) in r[4]]; print(' %d pulses. Runs below the wait on six processors: '%n+', '.join('%s %d of %d'%(FILL[j],sum(r[4][nm,n][j]<1 for r in six),len(six)) for j in range(4)))
            for c in L:
                v=[r for r in R if r[0]==c and (nm,n) in r[4]]
                if v: print('   %-10s %2d runs, %d neighbors a run'%(c,len(v),np.median([r[2 if nm[0]=='c' else 3] for r in v])),'| curve',ci([r[4][nm,n][1] for r in v]),'below in',sum(r[4][nm,n][1]<1 for r in v),'| other fills %.3f %.3f %.3f'%tuple(np.median([r[4][nm,n] for r in v],0)[[0,2,3]]))
        v=[r for r in R if (nm,'over the 20 wait') in r[4]]; x=[r[4][nm,'over the 20 wait'][0] for r in v]; print(' NO FILL: nine pulses, 19.62 microseconds, over the longer 20 microsecond wait: %s, below in %d of %d runs; by processor'%(ci(x),sum(q<1 for q in x),len(x)),{c:'%.3f, %d of %d'%(np.median(y),sum(q<1 for q in y),len(y)) for c in L for y in [[q for q,r in zip(x,v) if r[0]==c]] if y})
        for t in(20,30):
            v=[r for r in R if r[0]!='phoenix' and (nm,'plant %d'%t) in r[4]]; print(' PLANT: the %d microsecond wait left out and read as if it were pulses, %d runs (1 is right):'%(t,len(v)),', '.join('%s %.3f'%(FILL[j],np.median([r[4][nm,'plant %d'%t][j] for r in v])) for j in range(4)),'| curve by processor',{c:'%.3f'%np.median([r[4][nm,'plant %d'%t][1] for r in v if r[0]==c]) for c in L if any(r[0]==c for r in v)})
