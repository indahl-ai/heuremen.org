# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import json,os,re,sys,glob,collections,numpy as np
from scipy.stats import t as T
np.seterr(all='ignore'); D=os.path.join(sys.argv[1],'data/fire/ibm_kingston')
def place(q):
    r,k=divmod(q,20); return (k,2*r) if k<16 else ((3 if r%2==0 else 1)+4*(k-16),2*r+1)
AT={place(q):q for q in range(156)}
def over(q,n): c,y=place(q); return [AT[c+d,y] for d in(-n,n) if (c+d,y) in AT]
def load(r,k):
    z=np.load(os.path.join(D,'run%d_results.npz'%r)); A=collections.defaultdict(dict)
    for n in z.files: b,g=n.split('__'); A[b][int(g[1:])]=n
    G=lambda b:np.asarray(z[A[b][max(A[b])]]).astype(complex); m=A['K%d|X'%k]
    lit=frozenset(np.where(sum((abs(z[m[g]])>0).any(0) for g in sorted(m)[:-1]))[0].tolist())
    a=G('F0').mean(0); d=G('F1').mean(0)-a; one=lambda b:(np.real((G(b)-a)*np.conj(d))/abs(d)**2>.5).mean(0); e0,e1=one('F0'),one('F1')
    h=lambda b:np.hypot(*[2*(one(b+'|'+x)-e0)/(e1-e0)-1 for x in'XY']); w1,w2=h('T10'),h('T20')
    wait=w2 if k==9 else np.exp(np.log(w1)+(np.log(w2)-np.log(w1))*(2.18*k-10)/10)
    return lit,-np.log(h('K%d'%k)/wait),~((h('T0')>=1.2)&(e1-e0>=.5)),e1-e0<.5
def steps(r):
    z=np.load(os.path.join(D,'run%d_results.npz'%r)); A=collections.defaultdict(dict)
    for n in z.files: b,g=n.split('__'); A[b][int(g[1:])]=n
    G=lambda b:np.asarray(z[A[b][max(A[b])]]).astype(complex); a=G('F0').mean(0); d=G('F1').mean(0)-a
    one=lambda b:(np.real((G(b)-a)*np.conj(d))/abs(d)**2>.5).mean(0); e0,e1=one('F0'),one('F1'); h=lambda b:np.log(np.hypot(*[2*(one(b+'|'+x)-e0)/(e1-e0)-1 for x in'XY']))
    w={t:h('T%d'%t) for t in(0,10,20)}; o={}
    for n in range(1,9):
        if not {'K%d|X'%n,'K%d|Y'%n}<=set(A): continue
        t=2.18*n; lo=0 if t<10 else 10; o[n]=w[lo]+(w[lo+10]-w[lo])*(t-lo)/10-h('K%d'%n)
    return o
def group(k):
    G=collections.defaultdict(list)
    for p in sorted(glob.glob(os.path.join(D,'run*_results.npz'))):
        r=int(re.search(r'run(\d+)_',p)[1]); n={x.split('__')[0] for x in np.load(p).files}
        if not {'K%d|%s'%(k,x) for x in'XY'}|{'T%s|%s'%(a,x) for a in('0','10','20') for x in'XY'}|{'F0','F1'}<=n or (k!=9 and 'K9|X' in n): continue
        if json.load(open(p.replace('_results.npz','_meta.json'))).get('complete') is not True: continue
        lit,L,w,faint=load(r,k); G[lit].append([r,L,w,faint])
    return G
names={}
for k in(9,8):
    G=sorted(group(k).items(),key=lambda g:-len(g[0])); print('\n%d PULSES, %d runs'%(k,sum(len(v) for _,v in G))); R=[]
    for lit,v in G:
        fam=collections.defaultdict(list)
        for r,L,w,_ in v: fam[r//10].append(w)
        free={f:{q for q in range(156) if q not in lit and np.mean([w[q] for w in x])>.5} for f,x in fam.items()}
        print(' %d pulsed, runs and how many wait:'%len(lit),[(x[0],len(free[x[0]//10])) for x in v],'too faint for the start test in some run, kept in:',['q%d'%q for q in range(156) if q not in lit and any(x[3][q] and q in free[x[0]//10] for x in v)])
        print('   waiting by the test in some runs but not in most, so left out of those:',{f*10:['q%d'%q for q in range(156) if q not in lit and q not in free[f] and any(w[q] for w in x)] for f,x in fam.items()})
        for q in range(156):
            a=np.array([L[q] for r,L,_,_ in v if q in free[r//10]])
            if len(a)<2: continue
            ok=np.isfinite(a).all(); m=a.mean(); h=T.ppf(.975,len(a)-1)*a.std(ddof=1)/len(a)**.5
            R.append(dict(s=len(lit),q=q,lit=lit,n=len(a),kept=np.exp(-m),lost=bool(ok and np.exp(-m)<.9 and m-h>0),ok=ok,row=q%20<16))
    for lab,f in(('row partner pulsed',lambda x:any(p in x['lit'] for p in over(x['q'],4))),('partner not pulsed',lambda x:not any(p in x['lit'] for p in over(x['q'],4)))):
        g=[x for x in R if f(x)]; l=[x for x in g if x['lost']]
        print(' %s: lost %d of %d: %s'%(lab,len(l),len(g),' '.join('q%d%s(%d set, %d runs, kept %.2f)'%(x['q'],'' if x['row'] else ' bridge',x['s'],x['n'],x['kept']) for x in l)))
        print('   kept under 0.90 whatever the range: %d; no reading formed in some run: %s'%(sum(x['ok'] and x['kept']<.9 for x in g),['q%d(%d set)'%(x['q'],x['s']) for x in g if not x['ok']]))
        names[k,lab]={(x['s'],x['q']) for x in l}
    on=lambda x,n=4:any(p in x['lit'] for p in over(x['q'],n))
    print(' other distances along the row, leaving out neighbors whose partner four over is pulsed')
    for n in(1,2,3,5,6,7,8):
        g=[x for x in R if not on(x) and on(x,n)]; print('   %d over pulsed: lost %d of %d %s'%(n,sum(x['lost'] for x in g),len(g),['q%d'%x['q'] for x in g if x['lost']]))
    b=collections.defaultdict(lambda:{True:[],False:[]})
    for x in R: b[x['q']][on(x)].append(x['lost'])
    b={q:v for q,v in b.items() if v[True] and v[False]}; print(' same neighbor, partner pulsed in one set and not in another: %d; lost only when pulsed %s, only when not %s, both %s'%(len(b),[q for q,v in b.items() if any(v[True]) and not any(v[False])],[q for q,v in b.items() if any(v[False]) and not any(v[True])],[q for q,v in b.items() if any(v[True]) and any(v[False])]))
print('\nlost in both groups of runs, same set')
for t in('row partner pulsed','partner not pulsed'): print(' '+t+':',['q%d(%d set)'%(q,s) for s,q in sorted(names[9,t]&names[8,t])])
print('\nLOSS BY NUMBER OF PULSES, eight-pulse runs, percent lost beyond the wait (waits filled in between 0, 10 and 20 microseconds), average of the runs and lowest to highest run')
show={x for t in('row partner pulsed','partner not pulsed') for x in names[8,t]}; G=group(8); show|={(len(l),q) for l in G for _,q in names[8,'partner not pulsed']}|{(len(l),97) for l in G}
for lit,v in sorted(G.items(),key=lambda g:-len(g[0])):
    lad=collections.defaultdict(list)
    for r,_,w,_ in v:
        for n,L in steps(r).items(): lad[n].append((r,L,w))
    for s,q in sorted(show):
        if s!=len(lit) or q in lit: continue
        o=[]
        for n in sorted(lad):
            a=[100*(1-np.exp(-L[q])) for r,L,w in lad[n] if w[q]]
            if len(a)>1: o.append('%d: %.0f (%.0f to %.0f)'%(n,100*(1-np.exp(-np.mean([L[q] for r,L,w in lad[n] if w[q]]))),min(a),max(a)))
        if o: print(' %d set q%d, partner %s%s | %s'%(s,q,'pulsed' if any(p in lit for p in over(q,4)) else 'not pulsed',', lost' if (s,q) in names[8,'row partner pulsed']|names[8,'partner not pulsed'] else '',' | '.join(o)))
