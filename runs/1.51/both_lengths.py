# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
from second_reader import *
med=np.median; g=np.random.default_rng(51); ci=lambda v:tuple(np.percentile([med(g.choice(v,len(v))) for _ in range(4000)],[2.5,97.5]))
for d,c in (('length_run','fez'),('length_repeat/r2/fez','fez'),('length_run','marrakesh'),('length_run','kingston'),('length_repeat','kingston'),('length_repeat/r2/kingston','kingston')):
    j,z=load(d,'ibm_'+c); E=j['E']; r={}
    for i,m in enumerate(j['meta']):
        if m['arm']=='B' and m['N']==8: b=bits(z['efin_%d'%i],39); o=r.setdefault((m['length'],m['mode']),[0,0]); o[0]=o[0]+b.sum(0); o[1]+=len(b)
    for L,nm in (('L1','longer pulse'),('L2','shorter pulse')):
        (a,n),(b,k)=r[L,'D'],r[L,'M']; p,q=a/n,b/k; x=p-q; er=np.sqrt(p*(1-p)/n+q*(1-q)/k); o=np.argsort(-x); print('%s, %s, %s: the middle one lost %.3f more (%.3f to %.3f). More than the wait on %d of 39, by over three errors on %d. Most: %s'%((c,d,nm,med(x))+ci(x)+((x>0).sum(),(x>3*er).sum(),', '.join('q%d %.2f'%(E[i],x[i]) for i in o[:4]))))
