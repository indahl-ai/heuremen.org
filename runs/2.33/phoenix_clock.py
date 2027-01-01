# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import os,math
here=os.path.dirname(os.path.abspath(__file__))
f=next(p for p in (os.path.join(here,'phoenix_clock_points'+e) for e in ('.txt','.text')) if os.path.exists(p))
d={}
for l in open(f):
    if l[0]!='#': q,t,a,s,m=l.split('\t'); d.setdefault(q,[]).append((float(t),a,s,float(m)))
G=180/math.pi; back={}
print('arXiv:2612.34673, PDF pages 20 and 21, figure 7')
def line(o):
    w=[1/s**2 for _,_,s in o]; W=sum(w); x=sum(k*t for k,(t,_,_) in zip(w,o))/W; y=sum(k*a for k,(_,a,_) in zip(w,o))/W
    b=sum(k*(t-x)*(a-y) for k,(t,a,_) in zip(w,o))/sum(k*(t-x)**2 for k,(t,_,_) in zip(w,o)); return b,y-b*x
for q,v in d.items():
    p=[(t,float(a)*G,float(s)*G) for t,a,s,_ in v if a!='none']; z=p[0]
    for t,a,s in p[1:]: print('%s after %2g microseconds: turned %4.0f degrees, one standard error %.0f'%(q,t,a-z[1],math.hypot(s,z[2])))
    for t,a,s,m in v:
        if a=='none': print('%s after %2g microseconds: too faint to read, signal %.3f'%(q,t,m))
    for i,(t,a,s) in enumerate(p):
        b,c=line([x for j,x in enumerate(p) if j!=i]); back.setdefault(t,[]).append((q,(a-c)/b))
print('\nEach wait left out and read back from the others')
for t in sorted(back): print('  true wait %2g microseconds:'%t,', '.join('%s %.1f'%x for x in back[t]))
