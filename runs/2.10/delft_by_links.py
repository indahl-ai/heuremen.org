# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import os,math,random
here=os.path.dirname(os.path.abspath(__file__))
f=next(p for p in (os.path.join(here,'delft_by_links_points'+e) for e in ('.txt','.text')) if os.path.exists(p))
M={'square':{},'rounded':{}}; line={}; E={}
for l in open(f):
    w=l.split()
    if not w or w[0][0]=='#': continue
    if w[0]=='line':
        for q in w[2:]: line[q]=w[1]
    elif w[0]=='wired':
        for p in w[1:]: a,b=p.split('-'); E.setdefault(a,set()).add(b); E.setdefault(b,set()).add(a)
    else: M[w[0]][w[1]]=[int(v) for v in w[2:]]
D=['D%d'%i for i in range(1,10)]
def links(a,b):
    s={a};f={a};k=0
    while b not in s: f={y for x in f for y in E[x]}-s; s|=f; k+=1
    return k
def med(v): v=sorted(v); return (v[len(v)//2]+v[(len(v)-1)//2])/2
def keep(x): return math.exp(-x*420e-6)
def show(n,v): print('  %-34s %2d pairs, middle %5.1f thousand a second, keeps %.3f of the wait, %d lost extra, %d did not'%(n,len(v),med(v),keep(med(v)),sum(x>0 for x in v),sum(x<=0 for x in v)))
print('arXiv:2504.17082, PDF pages 91 and 125, figures 4.1 and 4.25')
print('wired pairs:',sum(len(v) for v in E.values())//2)
for nm,T in M.items():
    R=[(links(q,d),line[q]==line[d],T[q][i],q,d) for q in T for i,d in enumerate(D)]
    print('\n%s pulse, %d pairs'%(nm,len(R)))
    for k in (1,3,5): show('%d link%s away'%(k,'s'*(k>1)),[r[2] for r in R if r[0]==k])
    for w in (True,False):
        for s in (True,False): show(('wired' if w else 'not wired')+(', same readout line' if s else ', other readout line'),[r[2] for r in R if (r[0]==1)==w and r[1]==s])
    n=0
    for d in D:
        a=[r[2] for r in R if r[4]==d and r[0]==1]; b=[r[2] for r in R if r[4]==d and r[0]>1]; n+=med(a)>med(b)
        print('   ',d,'middle when a wired qubit is read %.1f, when a farther one is %.1f'%(med(a),med(b)))
    print('  lost more beside a wired qubit: %d of 9 unread qubits'%n)
    for r in sorted((r for r in R if r[0]>1),key=lambda r:-r[2])[:2]: print('  largest far pair: reading %s, loss on %s, %d links, keeps %.3f'%(r[3],r[4],r[0],keep(r[2])))
    obs=med([r[2] for r in R if r[0]==1])-med([r[2] for r in R if r[0]>1])
    for seed in (1,2):
        g=random.Random(seed); c=0
        for _ in range(20000):
            p=D[:]; g.shuffle(p); m=dict(zip(D,p)); a=[];b=[]
            for r in R: (a if m[r[4]] in E[r[3]] else b).append(r[2])
            c+=med(a)-med(b)>=obs
        print('  unread qubits shuffled: a gap this big %d times in 20,000 (seed %d)'%(c,seed))
