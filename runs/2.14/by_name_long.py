# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
"""by_name_long.py: finding 2.14, the middle neighbor after 9, 24 and 32 pulses over the same wait, at IBM's stated pulse length, on six processors.
The group number weighs strong signals and moves with a few neighbors. The middle neighbor does not. Both are printed. The matching wait is filled with a curve through three measured waits; clear neighbors as in by_name.py.
Time alone: what the 0.38 microsecond gap between nine pulses and the 20 microsecond wait is worth, from the same neighbors' measured waits at 10, 20 and 30. Range = middle run, 4,000 redraws of whole runs, 95 in 100, seeds 1 and 2."""
import numpy as np,json,glob,os,re,collections
from concurrent.futures import ProcessPoolExecutor
from by_name import P,CAT,mid
L={'fez':1.66,'kingston':2.18,'pittsburgh':2.18,'boston':2.18,'marrakesh':2.684,'aachen':2.18}
def curve(t,ts,c):
    y=np.log(np.maximum(c,1e-3)); h=int(np.clip(np.searchsorted(ts,t),1,len(ts)-1)); l=h-1; x=[l-1,l,h] if l else [l,h,h+1]; return np.exp(sum(y[n]*np.prod([(t-ts[k])/(ts[n]-ts[k]) for k in x if k!=n]) for n in x))
def one(f):
    chip=f.split('/')[-2][4:]; run=int(re.search(r'run(\d+)_',f).group(1)); e=[x for x in CAT if 'ibm_'+chip in x['chips'] and run in x['runs']]
    if chip not in L or not e or not e[0].get('clock_to_witness'): return []
    z=np.load(f); last={}; o=[]
    for k in z.files:
        b,r=k.split('__'); r=int(re.sub(r'\D','',r))
        if r>last.get(b,(-1,))[0]: last[b]=(r,k)
    if not {'F0','F1','T0|X','T0|Y'}<=set(last): return []
    lab={c['n_looks']-1:m.group(1) for c in json.load(open(f.replace('results.npz','meta.json'))).get('circuits',[]) for m in [re.match(r'^(K\d+)\|X$',c.get('key',''))] if m and 'n_looks' in c}; ts=np.array([t for t in(0,10,20,30,60,120) if f'T{t}|X' in last and f'T{t}|Y' in last],float)
    A=lambda b:np.asarray(z[last[b][1]]); F0,F1=A('F0'),A('F1'); c0=F0.mean(0); u=F1.mean(0)-c0; sep=abs(u)/np.sqrt((abs(F0-c0)**2).mean(0)/2); s=lambda b:2*np.real((A(b)-c0)*np.conj(u))/abs(u)**2-1
    def pw(b): x,y=s(b+'|X'),s(b+'|Y'); return x.mean(0)**2+y.mean(0)**2-x.var(0)/len(x)-y.var(0)/len(y)
    w=e[0]['clock_to_witness']; p0=pw('T0'); q=np.array([int(x) for x in w if int(x) not in e[0]['looked_at'] and p0[int(x)]>.15**2 and sep[int(x)]>3 and sep[w[x]]>3])
    if len(q)<10 or len(ts)<3: return []
    W=np.array([pw('T%d'%t)[q] for t in ts])
    if {10,20,30}<=set(ts): a=np.sqrt(np.maximum(W,1e-6)); i=list(ts).index(20); g=np.exp((np.log(a[i-1])-np.log(a[i+1]))/20*.38); o.append((chip,run,0,np.median(g),0))
    for n in(9,24,32):
        if n in lab and lab[n]+'|Y' in last and ts[-1]>=n*L[chip]: k=pw(lab[n])[q]; m=curve(n*L[chip],ts,np.sqrt(np.maximum(W,1e-6))); u2=m>.15; o.append((chip,run,n,np.median(np.sqrt(np.maximum(k[u2],0))/m[u2]),np.sqrt(max(k.mean(),0))/curve(n*L[chip],ts,np.sqrt(np.maximum(W.mean(1),1e-6))[:,None])[0]))
    return o
if __name__=='__main__':
    print(__doc__)
    with ProcessPoolExecutor(6) as X: R=[r for v in X.map(one,sorted(glob.glob(P+'ibm_*/run*_results.npz')),chunksize=8) for r in v]
    v=[r[3] for r in R if r[2]==0 and r[0] in('kingston','pittsburgh','boston','aachen')]; print(f'\nTime alone over 0.38 microseconds: the middle neighbor would read {np.median(v):.4f} beside the 20 microsecond wait ({len(v)} runs)')
    for n in(9,24,32):
        print(f'\n{n} pulses'); a=[]
        for c in L:
            r=[x for x in R if x[0]==c and x[2]==n]; m=[x[3] for x in r]; g=[x[4] for x in r]; a+=m
            print(f'  {c:11}{len(r):3} runs | middle neighbor {np.median(m):.3f} ({mid(m,1)[0]:.3f} to {mid(m,1)[1]:.3f}) seed 2 ({mid(m,2)[0]:.3f} to {mid(m,2)[1]:.3f}), below 1 in {sum(x<1 for x in m)} | whole group {np.median(g):.3f}, below 1 in {sum(x<1 for x in g)}')
        print(f'  all six: middle neighbor {np.median(a):.3f} ({mid(a,1)[0]:.3f} to {mid(a,1)[1]:.3f}) seed 2 ({mid(a,2)[0]:.3f} to {mid(a,2)[1]:.3f}), below 1 in {sum(x<1 for x in a)} of {len(a)} runs')
