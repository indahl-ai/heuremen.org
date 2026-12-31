# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
"""by_name.py: finding 2.14, neighbor by neighbor. Nine pulses take 19.62 microseconds on kingston, pittsburgh, boston and aachen. Each neighbor's signal after them is set over the same neighbor's signal after a plain 20 microsecond wait in the same run.
Nothing is filled in and the wait is the longer one, so a neighbor that pays only for time reads a little OVER 1. Every neighbor the run read is in; the clear ones (signal over .15 at the start, 0 and 1 three widths apart) are printed beside.
A neighbor's number is the middle of its runs. Shot noise: the squared signal has its own shot noise taken off. The same count is made with the 20 microsecond wait halved at random against itself, to show what noise alone gives. Defined after the data. Seeds 1 and 2, 4,000 redraws of whole runs, 95 in 100."""
import numpy as np,json,glob,os,re,collections
from concurrent.futures import ProcessPoolExecutor
B=os.path.expanduser('~/repo/'); P=B+'parallax/out/qubit_fifth_run/data/fire/'; CAT=json.load(open(B+'checks/layout_catalog.json')); CH=('kingston','pittsburgh','boston','aachen')
def one(f):
    chip=f.split('/')[-2][4:]; run=int(re.search(r'run(\d+)_',f).group(1)); e=[x for x in CAT if 'ibm_'+chip in x['chips'] and run in x['runs']]
    if chip not in CH or not e or not e[0].get('clock_to_witness'): return None
    z=np.load(f); last={}
    for k in z.files:
        b,r=k.split('__'); r=int(re.sub(r'\D','',r))
        if r>last.get(b,(-1,))[0]: last[b]=(r,k)
    if not {'F0','F1','T0|X','T0|Y','T20|X','T20|Y'}<=set(last): return None
    lab=[m.group(1) for c in json.load(open(f.replace('results.npz','meta.json'))).get('circuits',[]) for m in [re.match(r'^(K\d+)\|X$',c.get('key',''))] if m and c.get('n_looks')==10]
    if not lab or lab[0]+'|Y' not in last: return None
    A=lambda b:np.asarray(z[last[b][1]]); F0,F1=A('F0'),A('F1'); c0=F0.mean(0); u=F1.mean(0)-c0; sep=abs(u)/np.sqrt((abs(F0-c0)**2).mean(0)/2); g=np.random.default_rng(run)
    s=lambda b:2*np.real((A(b)-c0)*np.conj(u))/abs(u)**2-1; pw=lambda x,y:x.mean(0)**2+y.mean(0)**2-x.var(0)/len(x)-y.var(0)/len(y)
    T0,K,W=[(s(b+'|X'),s(b+'|Y')) for b in('T0',lab[0],'T20')]; i=g.permutation(len(W[0])); h=len(i)//2; a,b=[pw(W[0][j],W[1][j]) for j in(i[:h],i[h:2*h])]; w=e[0]['clock_to_witness']; q=np.array([int(x) for x in w if int(x) not in e[0]['looked_at']]); p0,k,t=pw(*T0),pw(*K),pw(*W)
    ok=np.array([p0[x]>.15**2 and sep[x]>3 and sep[w[str(x)]]>3 for x in q]); r=lambda n,d:np.sqrt(np.maximum(n[q],0)/np.maximum(d[q],1e-6)); return chip,run,q,r(k,t),r(a,b),ok&(t[q]>.15**2)
def mid(v,seed): v=np.array(v); g=np.random.default_rng(seed); return np.percentile(np.median(v[g.integers(0,len(v),(4000,len(v)))],1),[2.5,97.5])
if __name__=='__main__':
    print(__doc__)
    with ProcessPoolExecutor(6) as X: R=[r for r in X.map(one,sorted(glob.glob(P+'ibm_*/run*_results.npz')),chunksize=8) if r]
    for nm,use in(('CLEAR NEIGHBORS',True),('EVERY NEIGHBOR, FAINT ONES TOO',False)):
        print('\n'+nm); tot=[0,0,0,0]; runs=[]
        for c in CH:
            N=collections.defaultdict(list); H=collections.defaultdict(list); m=[]
            for ch,run,q,r,h,ok in R:
                if ch!=c: continue
                u=ok if use else np.isfinite(r); m.append(np.median(r[u]))
                for x,a,b in zip(q[u],r[u],h[u]): N[x].append(a); H[x].append(b)
            v={x:np.median(a) for x,a in N.items()}; many={x:a for x,a in N.items() if len(a)>=6}; lo=sum(x<1 for x in v.values()); s=[x for x,a in many.items() if (np.array(a)<1).sum()>=.8*len(a)]; hi=[x for x,a in many.items() if (np.array(a)>1).sum()>=.8*len(a)]; hh=[np.median(a) for a in H.values()]
            runs+=m; tot=[tot[0]+lo,tot[1]+len(v),tot[2]+len(s),tot[3]+len(hi)]
            print(f'  {c:11}{len(m):3} runs, middle neighbor {np.median(m):.3f} ({mid(m,1)[0]:.3f} to {mid(m,1)[1]:.3f}) seed 2 ({mid(m,2)[0]:.3f} to {mid(m,2)[1]:.3f}), below 1 in {sum(x<1 for x in m)} runs | {len(v)} neighbors: {lo} kept less, {len(v)-lo} kept more | read 6 times or more {len(many)}: less in 8 of 10 runs {len(s)}, more in 8 of 10 runs {len(hi)} | the wait against itself {sum(x<1 for x in hh)} less, {sum(x>1 for x in hh)} more')
            print('      lost most: '+', '.join(f'q{x} {v[x]:.2f} ({(np.array(N[x])<1).sum()} of {len(N[x])} runs)' for x in sorted(s,key=v.get)[:8])+' | gained most: '+(', '.join(f'q{x} {v[x]:.2f} ({(np.array(N[x])>1).sum()} of {len(N[x])})' for x in sorted(hi,key=v.get)[::-1][:5]) or 'none'))
        print(f'  all four: middle run {np.median(runs):.3f} ({mid(runs,1)[0]:.3f} to {mid(runs,1)[1]:.3f}) seed 2 ({mid(runs,2)[0]:.3f} to {mid(runs,2)[1]:.3f}), below 1 in {sum(x<1 for x in runs)} of {len(runs)} runs | {tot[0]} of {tot[1]} neighbors kept less | steady losers {tot[2]}, steady gainers {tot[3]}')
    print('\nCHOSEN IN ONE HALF, READ IN THE OTHER. Runs of a processor are split into odd and even by order. A neighbor is named in one half if it was read there 3 times or more, kept less in 8 of 10 of those readings, and its middle is under .95. Its number then comes from the other half, both ways round.')
    allv=[]; ctl=[]
    for c in CH:
        rr=sorted([r for r in R if r[0]==c],key=lambda r:r[1]); names=collections.defaultdict(list); rest=[]; G=[]; more=set()
        for a,b in((rr[::2],rr[1::2]),(rr[1::2],rr[::2])):
            N=collections.defaultdict(list)
            for _,run,q,r,h,ok in a:
                for x,y in zip(q[ok],r[ok]): N[x].append(y)
            pick={x for x,v in N.items() if len(v)>=3 and (np.array(v)<1).mean()>=.8 and np.median(v)<.95}; up={x for x,v in N.items() if len(v)>=3 and (np.array(v)>1).mean()>=.8 and np.median(v)>1.05}
            for _,run,q,r,h,ok in b:
                for x,y in zip(q[ok],r[ok]):
                    if x in pick: names[x].append(y)
                    if x in up: more.add(x); ctl.append(y)
                rest.append(np.median([y for x,y in zip(q[ok],r[ok]) if x not in pick]))
        s=sorted(names,key=lambda x:np.median(names[x])); allv+=[np.median(names[x]) for x in s]
        print(f'  {c:11} named {len(s)}: '+', '.join(f'q{x} {np.median(names[x]):.2f} ({(np.array(names[x])<1).sum()} of {len(names[x])} runs)' for x in s)+f' | middle of the rest {np.median(rest):.3f} ({mid(rest,1)[0]:.3f} to {mid(rest,1)[1]:.3f}), below 1 in {sum(x<1 for x in rest)} of {len(rest)} | named the other way (over 1.05): {len(more)}')
    print(f'  all four: {len(allv)} named, {sum(x<1 for x in allv)} of them kept less again in the other half, middle {np.median(allv):.2f} | named the other way: {len(ctl)} readings, {sum(x>1 for x in ctl)} over 1 again')
