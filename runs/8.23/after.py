# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
# One line is changed for posting: this reads its rows from beats.tsv, plain text. Ours reads the same rows from beats.npy.
"""DEFINED AFTER THE 2019 BEATS WERE SEEN. Which way did the beat go? Slope of log beat with days and with light, in each brightening, against 2018's. Every timed visit first, then those whose light less background is over half the background, then the ones left out, alone.
Range: 95%, whole 5-day stretches redrawn, 4,000 draws, plain and weighed by each visit's own error. Three rulers of the beat: all the power, 1/256 to 64 a second (8.23's); in the reader's own band; lower hump.
REPRODUCE: ~/repo/qvenv/bin/python -I -W ignore scripts/after.py > run/after_out.txt"""
import os,numpy as np
print(__doc__); A=[l.rstrip('\n').split('\t') for l in open(os.path.expanduser('~/repo/papers/findings/disco_holes/j1820/beats.tsv'))]; BG=.0104; ob=np.array([int(r[0][-3:]) for r in A]); T=np.array([r[1] for r in A],float); raw=np.array([r[2] for r in A],float); L=np.log10(np.where(raw-BG<=0,.1*BG,np.maximum(raw-BG,1e-9)))
def sl(v,y,W): m=(W*v).sum()/W.sum(); return (W*(v-m)*y).sum()/max((W*(v-m)**2).sum(),1e-12)
br=raw-BG>.5*BG
SET=[('spring, every timed visit',ob<=343),('spring, light over half the background',(ob<=343)&br),('spring, the rest alone',(ob<=343)&~br),('autumn, every timed visit',ob>=344),('autumn, light over half the background',(ob>=344)&br),('autumn, the rest alone',(ob>=344)&~br),('autumn, light rising, to 357',(ob>=344)&(ob<=357)&br),('autumn, light falling, from 357',(ob>=357)&br)]
for j,rn in((4,'ALL THE POWER'),(8,'IN THE BAND'),(10,'LOWER HUMP')):
    Y=np.array([r[j] for r in A],float); e=np.array([r[j+1] for r in A],float); print('\n'+rn+' | beat times per 10 days (2018, all the power: x1.16) | beat times for ten times the light (2018: x0.66)')
    for nm,q in SET:
        b=((T[q]-T[q][0])//5).astype(int); u=np.unique(b); o=[]
        for wn,W in(('plain',np.ones(q.sum())),('weighed',1/(e[q]**2+.05**2))):
            for v,k in((T[q],10),(L[q],1)):
                g=np.random.default_rng(1); d=[]
                for _ in range(4000): i=np.concatenate([np.where(b==a)[0] for a in g.choice(u,len(u))]); d.append(sl(v[i],Y[q][i],W[i]) if np.ptp(v[i])>0 else np.nan)
                lo,hi=np.nanpercentile(d,[2.5,97.5]); o.append('x%.2f [%.2f, %.2f]'%(10**(k*sl(v,Y[q],W)),10**(k*lo),10**(k*hi)))
        print('  %-40s %2d visits, %2d stretches | days plain %s, weighed %s | light plain %s, weighed %s'%(nm,q.sum(),len(u),o[0],o[2],o[1],o[3]))
