# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import numpy as np
import j_foretell as J
T=np.load('j_128_l210.npy',allow_pickle=True); X=T[:,1:].astype(float); k=(X[:,0]<58303)&(X[:,1]>0); ids=T[k,0].astype(str); X=X[k]; t=X[:,0]; y=np.log(X[:,1]); cl=J.clean_table(); c=np.array([cl[i] for i in ids])
print('first five beats, middle %.3f; last five %.3f; brightness %.2f to %.2f with particles out'%(np.exp(np.median(y[:5])),np.exp(np.median(y[-5:])),c[:,0].min(),c[:,0].max()))
for lab,q in(('all 91',t>0),('from 21 March on, 86',t>58197)):
    tt,yy=t[q],y[q]; V={'days':tt,'color 6-9/4-6':np.log(c[q,1]),'brightness':np.log(c[q,0])}; b=((tt-tt.min())//10).astype(int); u=np.unique(b)
    for gap in(0,10):
        for how in('line','cubic','local'):
            R={n:yy-J.out(x,yy,tt,how,gap) for n,x in V.items()}; F=lambda r:np.exp(np.sqrt((r**2).mean())); s=[]
            for seed in(1,2): rng=np.random.default_rng(seed); s.append('[%.2f, %.2f]'%tuple(np.percentile([F(R['brightness'][i])/F(R['days'][i]) for i in (np.concatenate([np.where(b==j)[0] for j in rng.choice(u,len(u))]) for _ in range(2000))],(2.5,97.5))))
            print('%-22s %s %-5s '%(lab,'one out ' if gap==0 else 'ten days',how)+' '.join('%s x%.2f'%(n,F(r)) for n,r in R.items())+' | brightness miss over days miss, 95%%: %s %s'%tuple(s))
four=np.isin(ids,J.FOUR); print('the four, straight line, particles out: '+' | '.join('%s x%.2f'%(n,np.exp(np.sqrt(((y[four]-J.fore(x[~four],y[~four],x[four],'line'))**2).mean()))) for n,x in(('days',t),('color 6-9/4-6',np.log(c[:,1])),('brightness',np.log(c[:,0])))))
