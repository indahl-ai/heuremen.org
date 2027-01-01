# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import sys,os;sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from first_count import *
d=load(sys.argv[1],sys.argv[2:]);x=run(d,'',True)[2];Tc,Eb,sg,chip,pat,K=[x[k] for k in('Tc','Eb','sg','chip','pat','K')]
v={}
for i,(c,r,q) in enumerate(K):v.setdefault((c,r//10,q),[]).append(i)
p=np.zeros(len(K));s=np.full(len(K),np.inf)
for g in v.values():
    for i in g:
        o=[j for j in g if j!=i]
        if o:p[i]=Eb[o].mean();s[i]=np.sqrt((sg[o]**2/2).sum())/len(o)
for lo,hi in((1,3),(3,5),(5,10),(10,20),(3,20),(20,999),(3,999)):
    w=np.sign(p)*((np.abs(p)>=lo)&(np.abs(p)<hi)&(np.abs(p)>3*s));S=np.stack([w*Tc[:,5],w*9*Eb,w*(Tc[:,5]-Tc[:,4])/3,w*Eb]);b=boot(S,chip,pat)['pooled'];l=low(S.sum(1))
    print('  %3g to %3g deg a pulse  at nine %5.1f%% (%5.1f to %5.1f)  last three %5.1f%% (%5.1f to %5.1f)  %d readings'%(lo,hi,l[0],*np.nanpercentile(b[0],[2.5,97.5]),l[1],*np.nanpercentile(b[1],[2.5,97.5]),(w!=0).sum()))
lo,hi=3,20
print(' 3 to 20 deg by chip:')
w=np.sign(p)*((np.abs(p)>=3)&(np.abs(p)<20)&(np.abs(p)>3*s));S=np.stack([w*Tc[:,5],w*9*Eb,w*(Tc[:,5]-Tc[:,4])/3,w*Eb]);b=boot(S,chip,pat)
for c in sorted(set(chip)):print('   %-11s at nine %5.1f%% (%5.1f to %5.1f) %d'%(c,low(S[:,chip==c].sum(1))[0],*np.nanpercentile(b[c][0],[2.5,97.5]),(w[chip==c]!=0).sum()))
