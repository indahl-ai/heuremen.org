# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
from link_1_62 import *
import glob
def lev(c,r):
    z,L,q=load(c,r); f0,f1=(z['%s__L%d'%(f,L[f])] for f in('F0','F1')); d=f1.mean(0)-f0.mean(0); u=lambda k:((z['%s__L%d'%(k,L[k])]-f0.mean(0))*d.conj()).real/abs(d)**2; sep=1/np.sqrt((u('F0').var(0)+u('F1').var(0))/2); return q,u,sep,L
PAIR=(('K','D0','read qubits in 0'),('S1','D1','read qubits in 1'),('SH','DH','read qubits half and half'))
for n in (43,47):
    print('\nq%d'%n)
    for r in RUNS['kingston'][:3]:
        q,u,sep,L=lev('kingston',r); i=q.index(n); m=lambda k:float(u(k)[:,i].mean())
        print(' run %d: separation %.1f, starts X %.3f Y %.3f (error %.3f), set to 0 reads as 1 %.3f, set to 1 reads as 0 %.3f | waits X %s Y %s'%(r,sep[i],m('T0|X'),m('T0|Y'),u('T0|X')[:,i].std()/20,(u('F0')[:,i]>.5).mean(),(u('F1')[:,i]<.5).mean(),[round(m('T%d|X'%t),2) for t in(10,20,30,60,120)],[round(m('T%d|Y'%t),2) for t in(10,20,30,60,120)]))
        for k in (3,4,6,9):
            print('   %d readouts, %.1f us:'%(k,k*2.18),' | '.join('%s: X %.2f less %.2f = %+.1f, Y %.2f less %.2f = %+.1f'%(t,m('%s%d|X'%(a,k)),m('%s%d|X'%(b,k)),100*(m('%s%d|X'%(a,k))-m('%s%d|X'%(b,k))),m('%s%d|Y'%(a,k)),m('%s%d|Y'%(b,k)),100*(m('%s%d|Y'%(a,k))-m('%s%d|Y'%(b,k)))) for a,b,t in PAIR))
    o=[]
    for f in sorted(glob.glob(R+'ibm_kingston/run*_results.npz')):
        r=int(re.search(r'run(\d+)_',f).group(1))
        try: q,u,sep,L=lev('kingston',r); i=q.index(n); x,y=[u('T0|'+h)[:,i].mean() for h in 'XY']
        except Exception: continue
        o.append((r,round(float(x),2),round(float(y),2)))
    print(' start reading X, Y in every kingston run that has one:',o)
