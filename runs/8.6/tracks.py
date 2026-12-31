# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import random,os
H=os.path.dirname(os.path.abspath(__file__)); T={};O={};amb=0
for l in open(os.path.join(H,'tracks_points.txt')):
    if l[0]=='#': continue
    k,d,b,h,e,s=l.split()
    if k=='theirs':
        t,o,a=e.split(','); T.setdefault((d,t),[]).append((float(b),float(h))); amb+=float(a)>.01
    else: O.setdefault(d,[]).append((float(b),float(h)))
def rank(v):
    s=sorted(v); return [(s.index(x)+len(s)-1-s[::-1].index(x))/2 for x in v]
def sign(v):
    a=rank([x for x,_ in v]);b=rank([y for _,y in v]);m=(len(v)-1)/2; c=sum((x-m)*(y-m) for x,y in zip(a,b)); return (c>1e-9)-(c<-1e-9)
def show(nm,D):
    s=[sign(v) for v in D]; print('%-46s days %3d  harder when slower %3d  other way %2d  level %2d'%(nm,len(s),s.count(-1),s.count(1),s.count(0)))
A=[v for v in T.values() if len(v)>1]
print('THEIRS: %d watches on %d dates; %d dots could be swapped with a neighbor by more than .01'%(sum(map(len,T.values())),len({d for d,t in T}),amb))
show('two or more watches',A); show('three or more',[v for v in A if len(v)>2])
for t in('track1','track2'): show(t,[v for (d,k),v in T.items() if k==t and len(v)>1])
for c in(5,5.5,6):
    show('no beat at %.1f or over'%c,[v for v in A if max(v)[0]<c]); show('a beat at %.1f or over'%c,[v for v in A if max(v)[0]>=c])
print('other way:',[(d,t,v) for (d,t),v in T.items() if len(v)>1 and sign(v)>0])
print('level:',[(d,t,v) for (d,t),v in T.items() if len(v)>1 and sign(v)==0])
for s in(1,2):
    g=random.Random(s);c=[]
    for _ in range(4000):
        c.append(sum(sign(list(zip([x for x,_ in v],g.sample([y for _,y in v],len(v)))))<0 for v in A))
    c.sort(); print('colors dealt again inside each day, 4,000 times, seed',s,': middle',c[2000],'most',c[-1])
print('OURS'); show('two or more stretches',[v for v in O.values() if len(v)>1]); show('five or more',[v for v in O.values() if len(v)>4])
for c in(5,5.5,6,7):
    for nm,f in(('under',lambda x:x<c),('at or over',lambda x:x>=c)):
        show('five or more, beats %s %.1f only'%(nm,c),[w for w in ([p for p in v if f(p[0])] for v in O.values()) if len(w)>4])
dd={d for (d,t),v in T.items() if len(v)>1}; both=sorted(d for d in dd if len(O.get(d,[]))>1)
print('their days that are also ours: %d of %d'%(len(both),len(dd)))
for d in both: print('  ',d,'theirs',[sign(v) for (e,t),v in T.items() if e==d and len(v)>1],'ours',sign(O[d]),'from',len(O[d]))
