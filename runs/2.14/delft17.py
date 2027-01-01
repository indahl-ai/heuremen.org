# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import sys,math,random
R={'square':[],'rounded':[]}; line={}
for l in open(sys.argv[1]):
    w=l.split()
    if not w or w[0]=='#': continue
    if w[0]=='line':
        for q in w[2:]: line[q]=w[1]
    else: R[w[0]]+=[(int(v),w[1],'D%d'%(i+1)) for i,v in enumerate(w[2:])]
print('arXiv:2504.17082, figure 4.25, PDF page 125')
for k,P in R.items():
    P.sort(reverse=True); v=[p[0] for p in P]; same=[line[a]==line[b] for _,a,b in P]
    print('\n%s pulse: %d pairs, lowest %d, middle %.1f, below zero %d, above %d, at zero %d'%(k,len(P),v[-1],(sorted(v)[35]+sorted(v)[36])/2,sum(x<0 for x in v),sum(x>0 for x in v),sum(x==0 for x in v)))
    for (x,a,b),s in list(zip(P,same))[:6]: print('  reading %s, loss on %s: %d thousand a second, keeps %.3f of the wait, %s'%(a,b,x,math.exp(-x*1e3*420e-9),'same readout line' if s else 'different line'))
    print('  the other %d run from %d to %d'%(len(v)-4,v[-1],v[4]))
    obs=sum(same[:4])
    for seed in (1,2):
        r=random.Random(seed); q=list(line); lab=list(line.values()); c=0
        for _ in range(20000):
            r.shuffle(lab); m=dict(zip(q,lab)); c+=sum(m[a]==m[b] for _,a,b in P[:4])>=obs
        print('  pairs on one line: %d of %d; of the four largest, %d; shuffled lines do that %.3f of the time (seed %d)'%(sum(same),len(P),obs,c/20000,seed))
