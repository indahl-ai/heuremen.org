# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
"""How often does one run alone show a dark neighbor turning, and does a repeat run keep it? 2 January 2027, defined after seeing the data.
Patches of ten, own patch dark. Every single run of the layouts run more than once is read as if it were the only one. Turned: 3 degrees or more and three errors."""
import sys,collections
from math import comb
src=open('both_ways_1_18.py' if __import__('os').path.exists('both_ways_1_18.py') else 'both_ways_1_18.py').read(); exec(src[:src.index("\nfor w in TAB:\n")].replace('print(__doc__); ',''))
one=lambda x:abs(x[0])>=3 and abs(x[0])>3*x[1]
def along(q):
    r=q%20; return [p for p in((q-1,q+1) if r>=16 else (q-4,q+4)) if 0<=p<156 and p//20==q//20 and (p%20>=16)==(r>=16)]
def fisher(a,n,b,m): return sum(comb(n,i)*comb(m,a+b-i) for i in range(a,min(n,a+b)+1) if a+b-i<=m)/comb(n+m,a+b)
for w in('cubic','bend'):
    a=count(TAB[w],True); print('\n'+w); S=collections.defaultdict(lambda:[0,0]); N=collections.defaultdict(lambda:[0,0]); f=collections.defaultdict(lambda:[0,0])
    for (c,l,q),v in a[False,True]:
        for x in v:
            for k in(c,'all'): S[k][0]+=one(x); S[k][1]+=1
            b='signal left under 0.15' if x[2]<.15 else 'signal left 0.15 or more'; f[b][0]+=one(x); f[b][1]+=1
        N[c,q,l]=[sum(map(one,v)),len(v)]
    print(' single dark runs that turn, layouts run more than once:',{k:'%d of %d'%tuple(x) for k,x in S.items()}); print('  ',{k:'%d of %d'%tuple(x) for k,x in f.items()})
    h=sorted(((x[0]/x[1],k,x) for k,x in N.items() if x[0]),reverse=True,key=lambda y:y[0]); print(' neighbors with any such run: %d of %d; in every run: %d'%(len(h),len(N),sum(y[0]==1 for y in h)))
    print('  ',', '.join('%s q%d L%d %d/%d'%(k+tuple(x)) for _,k,x in h))
    T=collections.defaultdict(lambda:[0,0])
    for (c,l,q),v in a[False,False]:
        b=any(p in LAY[c,l][2] for p in along(q));
        for k in(c,'all'): T[k,b][0]+=one(v[0]); T[k,b][1]+=1
    print(' layouts run once: next along the row pulsed / not:',{k:'%d of %d / %d of %d'%(tuple(T[k,True])+tuple(T[k,False])) for k in('marrakesh','aachen','pittsburgh','all')},'one-sided chance, all %.2f, marrakesh %.2f'%(fisher(*T['all',True],*T['all',False]),fisher(*T['marrakesh',True],*T['marrakesh',False])))
    print(' the six in other layouts of the same processor, own patch dark:')
    for c,q in(('aachen',19),('marrakesh',33),('marrakesh',39),('marrakesh',133),('pittsburgh',57),('pittsburgh',113)):
        print('   %s q%d'%(c,q),'; '.join('layout %d, row neighbor %s: %s'%(k[1],'pulsed' if any(p in LAY[c,k[1]][2] for p in along(q)) else 'dark',' '.join('%.1f(%.1f)'%x[:2] for x in v)) for k,v in sorted(a[False,True]) if k[0]==c and k[2]==q) or 'none')
