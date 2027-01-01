# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
import json,os,re,numpy as np
from collections import deque
F=os.path.expanduser('~/repo/parallax/out/qubit_fifth_run/'); B=F+'data/fire/ibm_kingston/run'
ro=json.load(open(F+'data/reads/lookwide_roles_ibm_kingston.json')); nb={}
for a,b in ro['edges']: nb.setdefault(a,set()).add(b); nb.setdefault(b,set()).add(a)
def hop(src):
    d={s:0 for s in src}; Q=deque(src)
    while Q:
        x=Q.popleft()
        for v in nb[x]:
            if v not in d: d[v]=d[x]+1; Q.append(v)
    return d
UP=[1051,1052,1071,1053,1072,1073,1101,1102,1171,1103,1191,1172,1192,1173,1201,1193,1202,1211,1203,1212,1213,1241,1242,1243]; BAD=[1171,1103,1191,1172,1192,1173,1201,1193,1202,1203,1211,1212,1213,1241]
class Run:
    def __init__(s,r):
        s.r=r; m=json.load(open(f'{B}{r}_meta.json')); s.z=np.load(f'{B}{r}_results.npz'); s.when=(m.get('job_running_at') or m['start_time'])[11:16]; s.L={}
        for f in s.z.files:
            a,l=f.rsplit('__L',1); s.L[a]=max(s.L.get(a,0),int(l))
        f0,f1=s.raw('F0'),s.raw('F1'); s.c=f0.mean(0); s.d=f1.mean(0)-s.c
    def raw(s,k): return np.asarray(s.z[f'{k}__L{s.L[k]}'])
    def u(s,k): return ((s.raw(k)-s.c)*np.conj(s.d)).real/abs(s.d)**2
    def p(s,a): x=[s.u(f'{a}|{h}') for h in 'XY']; return np.mean([y.mean(0) for y in x],0),np.sqrt(sum(y.var(0)/len(y) for y in x))/2
    def read(s):
        k=next((k for k in s.L if re.match(r'^(K|S1|P0|G0)\d',k) and s.L[k]>1),None)
        if not k: return []
        a=np.asarray(s.z[f'{k}__L1']); return [i for i in range(a.shape[1]) if np.isfinite(a[:,i]).all() and abs(a[:,i]).sum()>0]
R={r:Run(r) for r in UP}
print('A. WHO ELSE. Left at 30 and 60 us, good hours (11:35-13:00 and 14:33-14:44) against the bad stretch (13:09-14:21). Every qubit that starts up in every one of these runs.')
E=[q for q in range(156) if all(R[r].p('T0')[0][q]>.8 for r in UP)]; good=[r for r in UP if r not in BAD]; tab=[]
for q in E:
    g=[np.array([R[r].p(t)[0][q] for r in good]) for t in('T30','T60')]; b=[np.array([R[r].p(t)[0][q] for r in BAD]) for t in('T30','T60')]
    z=[(y.mean()-x.mean())/np.sqrt(x.var(ddof=1)/len(x)+y.var(ddof=1)/len(y)) for x,y in zip(g,b)]; tab.append((q,g[0].mean(),b[0].mean(),z[0],g[1].mean(),b[1].mean(),z[1]))
for t in sorted(tab,key=lambda t:t[6]): print('  q%d  30us %.2f -> %.2f (%+.1f)   60us %.2f -> %.2f (%+.1f)'%t)
print('  worse in the bad stretch at 60 us:',sum(t[6]<0 for t in tab),' better:',sum(t[6]>0 for t in tab))
print('\nB. WHO READS. Kept beside readouts against a plain wait of the same time (17 to 20 us trains), share more left. h = links to nearest read qubit')
def interp(run,t):
    W=[x for x in(0,10,20,30,60,120) if f'T{x}|X' in run.L]; P=[run.p(f'T{x}') for x in W]; j=max(i for i in range(len(W)-1) if W[i]<=t); a=(t-W[j])/(W[j+1]-W[j]); A,B2=P[j],P[j+1]
    v=np.exp((1-a)*np.log(np.clip(A[0],.01,2))+a*np.log(np.clip(B2[0],.01,2))); return v,v*np.hypot((1-a)*A[1]/A[0],a*B2[1]/B2[0])
for r in UP:
    run=R[r]; rd=run.read(); h=hop(rd) if rd else {}
    out=[]
    for a in sorted({k.split('|')[0] for k in run.L if re.match(r'^(K|S1|SH|G0|G1|GH|P0|PH|P1)\d+\|',k)}):
        mm=re.match(r'^(K|S1|SH|G0|G1|GH|P0|PH|P1)(\d+)$',a)
        if not mm: continue
        n=int(mm[2]); t=n*2.18+(3*(n-1) if a[0]=='G' else 0)
        if not 17<=t<=27: continue
        v,e=interp(run,t); p,s=run.p(a); out.append((a,t,*[(100*(p[q]/v[q]-1),100*np.hypot(s[q]/v[q],p[q]*e[q]/v[q]**2)) for q in(47,145)]))
    print(f'  {r} {run.when} {"BAD " if r in BAD else "good"} h47 {h.get(47)} h145 {h.get(145)} | '+' | '.join(f'{a} {t:.0f}us q47 {x[0]:+.0f}±{x[1]:.0f} q145 {y[0]:+.0f}±{y[1]:.0f}' for a,t,x,y in out))
print('\nC. PARTNER. In shots where the qubit was found down less shots where it was found up: every other qubit, its up share. Plain waits 30 and 60 us, bad stretch, with good hours beside. S = starts down (can show a gain), U = starts up, c = clock (half-way, only phase)')
Z0={r:R[r].p('T0')[0] for r in UP}
for q in(47,145):
    for nm,rs in(('bad',BAD),('good',good)):
        N=np.zeros(156);V=np.zeros(156)
        for r in rs:
            for t in('T30','T60'):
                for hnd in 'XY':
                    x=R[r].u(f'{t}|{hnd}'); dn=x[:,q]<.5;
                    if dn.sum()<5: continue
                    D=x[dn].mean(0)-x[~dn].mean(0); v=x[dn].var(0)/dn.sum()+x[~dn].var(0)/(~dn).sum(); N+=D/v; V+=1/v
        D=N/V; s=1/np.sqrt(V); z=D/s; kind=lambda j:'U' if j in E else 'S' if Z0[BAD[0]][j]<.2 else 'c'
        o=[j for j in np.argsort(-abs(z)) if j!=q][:7]; hq=hop([q])
        print(f'  q{q} {nm}: '+', '.join(f'q{j}{kind(j)} {hq[j]} links {100*D[j]:+.1f}% ({z[j]:+.1f})' for j in o)+' | wired: '+', '.join(f'q{j}{kind(j)} {100*D[j]:+.1f}±{100*s[j]:.1f}' for j in nb[q]))
