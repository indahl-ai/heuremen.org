# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
from link_1_62 import *
rs=RUNS['kingston'][:3]; T=[]
for r in rs:
    z,L,q=load('kingston',r); f0,f1=(z['%s__L%d'%(f,L[f])] for f in('F0','F1')); d=f1.mean(0)-f0.mean(0); u=lambda k:((z['%s__L%d'%(k,L[k])]-f0.mean(0))*d.conj()).real/abs(d)**2; T.append([u('T0|X').mean(0),u('T0|Y').mean(0),1/np.sqrt((u('F0').var(0)+u('F1').var(0))/2)])
T=np.array(T); pulsed=angles('kingston',1191)[1]; x,y=T[:,0].mean(0),T[:,1].mean(0); sep=T[:,2].min(0); g={'both over .8':[],'X near 1, Y near a half':[],'both near 0':[],'anything else':[]}
for i,n in enumerate(q):
    if n in pulsed: continue
    k='both over .8' if min(x[i],y[i])>.8 else 'X near 1, Y near a half' if x[i]>.8 and .3<y[i]<.7 else 'both near 0' if max(x[i],y[i])<.2 else 'anything else'; g[k].append((n,x[i],y[i],sep[i]))
print('pulsed qubits',len(pulsed))
for k,v in g.items(): print(k,len(v),'lowest Y %.2f highest Y %.2f'%(min(a[2] for a in v),max(a[2] for a in v)) if v else '',', '.join('q%d %.2f %.2f sep %.1f'%a for a in v) if k=='anything else' else ', '.join('q%d'%a[0] for a in v))
