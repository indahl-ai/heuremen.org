# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
None
s=open('fresh.py').read().split("for lab,fl in (")[0]; exec(s)
P,_=pairs(D,N.FAINT); new=('aachen','boston','pittsburgh'); go('three new chips',{k:v for k,v in P.items() if k[0] in new}); go('without aachen',{k:v for k,v in P.items() if k[0]!='aachen'}); go('fez kingston marrakesh',{k:v for k,v in P.items() if k[0] not in new})
bl=collections.defaultdict(lambda:[0,0]); T=collections.defaultdict(lambda:[0,0,0,0]); nm=[]
for c,Ls in D.items():
    if c=='phoenix': continue
    for E,s_ in Ls.items():
        for q,v in s_.items():
            if hold(c,q) or min(x[2] for x in v)<N.FAINT: continue
            x=[a[0] for a in v]; t=np.median(x); lit=any(B[i]==B[q] for i in E); d=min(np.abs(np.hypot(*(XY[q]-XY[i]))) for i in E); rep=len(x)>1 and abs(np.sum(np.sign(x)))==len(x) and min(map(abs,x))>=3
            T[c][0 if lit else 2]+=len(x)>1; T[c][1 if lit else 3]+=rep
            if not lit and rep: nm.append((round(-abs(t),1),c,q,len(E),round(d,1),len(x)))
print('loud in EVERY job of a layout (two jobs or more), one sign:'); [print('  %-10s lit in patch %d of %d | patch dark %d of %d'%(c,v[1],v[0],v[3],v[2])) for c,v in T.items()]; print('  all: lit %d of %d, dark %d of %d'%tuple(sum(v[i] for v in T.values()) for i in (1,0,3,2))); print('  dark ones:',', '.join('%s q%d %.1f (%d lit, nearest %.1f, %d jobs)'%(c,q,-t,n,d,j) for t,c,q,n,d,j in sorted(nm)))
