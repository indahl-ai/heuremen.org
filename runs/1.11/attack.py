# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
import json,os,re,glob,collections,multiprocessing as mp,numpy as np,warnings; warnings.filterwarnings('ignore')
from scipy.optimize import least_squares
import turn_equation as Q; E=Q.E; L=E.L; P=E.P; wr=Q.wr
def xy(q,c):
    if c=='phoenix': return divmod(q,12)
    r,k=divmod(q,20); return (2*r,k) if k<16 else (2*r+1,(3 if r%2==0 else 1)+4*(k-16))
def one(a):
    chip,run=a
    try: o=E.true_looks.ours(chip,run); cp=set(E.true_looks.copies(chip,run))
    except Exception: return None
    e=[x for x in E.CAT if 'ibm_'+chip in x['chips'] and int(run) in x['runs']]
    if not e or not e[0].get('clock_to_witness'): return None
    e=e[0]; z=np.load(f'{P}ibm_{chip}/run{run}_results.npz'); A={}
    for k in z.files:
        b,reg=k.split('__'); i=int(reg[1:])
        if b[0] in 'FTK' and (b not in A or i>A[b][0]): A[b]=(i,k)
    if any(k not in A for k in ('F0','F1','T0|X','T10|X','T20|X','T30|X')): return None
    F0,F1=z[A['F0'][1]],z[A['F1'][1]]; c0=F0.mean(0); d=F1.mean(0)-c0; sep=abs(d)/np.sqrt((abs(F0-c0)**2).mean(0)/2)
    D={}
    def H(b,s=slice(None)):
        if b not in D: D[b]=[2*np.real((z[A[b+q][1]]-c0)*np.conj(d))/abs(d)**2-1 for q in ('|X','|Y')]
        v=[u[s] for u in D[b]]; return v[0].mean(0)-1j*v[1].mean(0),v[0].var(0)/len(v[0])+v[1].var(0)/len(v[1])
    T0=H('T0')[0]; W=[w for w in sorted(int(k) for k in e['clock_to_witness']) if abs(T0[w])>.15 and sep[w]>3 and w not in e['looked_at']]
    N={n:k for k,n in o.items() if k not in cp and f'K{k}|X' in A}; S0=[q for q in sorted(set(e['looked_at'])) if sep[q]>3]
    if len(W)<10 or not N: return None

    S=lambda b:np.mean((abs(H(b)[0])**2-H(b)[1])[W]); s0=S('T0'); ts=np.array([t for t in (10,20,30,60,120) if f'T{t}|X' in A],float); y=np.array([np.sqrt(max(S(f'T{int(t)}')/s0,1e-5)) for t in ts]); f=lambda t,p:np.exp(-(t/p[0])**p[1])
    r=least_squares(lambda p:f(ts,p)-y,[60,1.1],bounds=([5,.4],[3000,3]),x_scale=[50,1]).x; ns=np.array([n for n in sorted(N) if 2<=n<=16],float); se=np.array([np.sqrt(max(S(f'K{N[int(n)]}')/s0,1e-5)) for n in ns])
    lf=least_squares(lambda q:f(ns*L[chip]*q[0]+q[1],r)-se,[1,.1],bounds=([.2,0],[3,20])).x if len(ns)>=3 else [np.nan]*2
    rms=lambda p:float(np.sqrt(np.mean((p-se)**2))); tm=dict(factor=lf[0],offset=lf[1],eq=rms(f(ns*L[chip],r)),nocost=rms(np.ones(len(ns))),half=rms(f(ns*L[chip]*.5,r)),dbl=rms(f(ns*L[chip]*2,r)))

    def turn(s):
        ph=lambda b:np.angle(H(b,s)[0][W]*np.conj(H('T0',s)[0][W])); ea=sorted(n for n in N if n<=6); la=sorted(n for n in N if 8<=n<=12 and n*L[chip]<=30.5)
        if len(ea)<2 or not la: return None
        q=ph(f'K{N[ea[0]]}')/ea[0]
        for n in ea[1:]: q=(q*n+wr(ph(f'K{N[n]}')-q*n))/n
        w=q/L[chip]; rt=w.copy(); u=[]
        for t in (10,20,30): u.append(rt*t+wr(ph(f'T{t}')-rt*t)); rt=u[-1]/t
        co=np.linalg.lstsq(np.array([[t,t*t] for t in (10,20,30)],float),np.array(u),rcond=None)[0]; tn={n:np.degrees(wr(ph(f'K{N[n]}')-co[0]*n*L[chip]-co[1]*(n*L[chip])**2)) for n in ea+la}
        return np.sum([n*tn[n] for n in ea],0)/sum(n*n for n in ea),la[-1],tn[la[-1]],np.degrees(co[0]),tn
    full,a1,b1=turn(slice(None)),turn(slice(0,None,2)),turn(slice(1,None,2)); tu=None
    if full and a1 and b1:
        dm=np.array([min(np.hypot(*(np.array(xy(w,chip))-xy(q,chip))) for q in e['looked_at']) for w in W]); k,n,late,om,tn=full
        sl=lambda p,s:float(np.sum(p*s)/np.sum(p*p)); cr=lambda p,s:float(np.corrcoef(p,s)[0,1]); m=abs(k*n)<120; m2=abs(a1[0]*n)<120
        tu=dict(n=n,same=(sl(k[m]*n,late[m]),cr(k[m],late[m])),split=(sl(a1[0][m2]*n,b1[2][m2]),cr(a1[0][m2],b1[2][m2])),rel=cr(a1[0],b1[0]),omega=cr(om,k),timing=float(np.polyfit(om,k,1)[0]/L[chip]),
          byd={nm:(int(g.sum()),float(np.median(late[g])),float(np.median(k[g]))) for nm,g in (('touching',dm<=1.01),('1-2',(dm>1.01)&(dm<=2.01)),('beyond 2',dm>2.01)) if g.sum()>=4},shape={int(q):float(np.median(v)) for q,v in tn.items()})
    lv=lambda b:float(np.mean((np.mean(D[b][0][:,S0],0)+1)/2)); st={}
    for t in (0,10,20,30): H(f'T{t}'); st[f'T{t}']=lv(f'T{t}')
    for n in sorted(N):
        if n<=16: H(f'K{N[n]}'); st[f'{n} pulses']=lv(f'K{N[n]}')
    return dict(chip=chip,run=run,time=tm,turn=tu,state=st)
if __name__=='__main__':
    todo=[(f.split('/')[-2][4:],re.search(r'run(\d+)_',f).group(1)) for f in sorted(glob.glob(P+'*/run*_results.npz')) if f.split('/')[-2][4:] in L]
    with mp.Pool(6) as p: R=[r for r in p.map(one,todo,chunksize=4) if r]
    md=lambda x:float(np.nanmedian(x)) if len(x) else np.nan
    for c in L:
        v=[r for r in R if r['chip']==c]; t=[r['turn'] for r in v if r['turn']]; tm=[r['time'] for r in v]
        fa=np.array([x['factor'] for x in tm]); fa=fa[np.isfinite(fa)]; g=np.random.default_rng(1); ci=np.percentile([np.median(g.choice(fa,len(fa))) for _ in range(2000)],[2.5,97.5])
        print(f"{c}\n  1 length the data picks / stated: {np.median(fa):.2f} [{ci[0]:.2f}, {ci[1]:.2f}], fixed extra {md([x['offset'] for x in tm]):.1f} us\n  2 typical miss: equation {md([x['eq'] for x in tm]):.3f}, no cost {md([x['nocost'] for x in tm]):.3f}, half length {md([x['half'] for x in tm]):.3f}, double {md([x['dbl'] for x in tm]):.3f}")
        if t:
            print(f"  3 kappa vs own idle rate: corr {md([x['omega'] for x in t]):+.2f}, timing error it implies {100*md([x['timing'] for x in t]):+.2f}% of a pulse\n  4 same shots slope {md([x['same'][0] for x in t]):.2f} corr {md([x['same'][1] for x in t]):.2f} | split shots slope {md([x['split'][0] for x in t]):.2f} corr {md([x['split'][1] for x in t]):.2f}, kappa repeat across halves {md([x['rel'] for x in t]):.2f}")
            print('  5 turn at last N by distance:',{nm:f"{md([x['byd'][nm][1] for x in t if nm in x['byd']]):+.1f} deg ({md([x['byd'][nm][0] for x in t if nm in x['byd']]):.0f} nbrs)" for nm in ('touching','1-2','beyond 2') if any(nm in x['byd'] for x in t)},'| shape',{n:round(md([x['shape'][n] for x in t if n in x['shape']]),1) for n in (1,2,3,4,6,8,9,12) if any(n in x['shape'] for x in t)})
        print('    hit qubits reading 1 at end:',{k:round(md([r['state'][k] for r in v if k in r['state']]),2) for k in ('T0','T10','T20','T30','1 pulses','4 pulses','8 pulses','12 pulses') if any(k in r['state'] for r in v)})
