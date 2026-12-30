# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

import io,contextlib,numpy as np
with contextlib.redirect_stdout(io.StringIO()): import roof as F
xy=lambda q:(lambda r,k:np.array((2*r,k) if k<16 else (2*r+1,(3 if r%2==0 else 1)+4*(k-16)),float))(*divmod(q,20)); import json
G=[]
for x in F.L:
    J=json.load(open(f"{F.R}{x['d']}/job_ibm_{x['c']}.json")); P=np.array([[np.hypot(*(xy(e)-xy(s))) for e in J['E']] for s in J['S']]); s=np.sign(x['t39']); G.append(dict(x,P=P,u39=abs(x['t39']),u10=s*F.w180(x['t10']),u1=s*F.w180(x['t1'])))
def fr(x,R,kind): m=(x['D'] if kind=='wire' else x['P'])<=R; n=m.sum(1); return np.where(n>0,m[:,x['K10']].sum(1)/np.maximum(n,1),np.nan),n
def rat(a,b,k,sd=1): g=np.random.default_rng(sd); i=np.where(k)[0]; f=lambda j:a[j].sum()/b[j].sum(); q=np.percentile([f(g.choice(i,len(i))) for _ in range(1000)],[2.5,97.5]) if len(i)>3 else [np.nan]*2; return f'{f(i):.2f} [{q[0]:.2f}, {q[1]:.2f}] n{len(i)}' if len(i) else '-'
for x in G:
    o=x['ok']&(x['u39']>6); print(x['c'],x['d'],'| nearest light kept:',rat(x['u10'],x['u39'],o&(x['D'][:,x['K10']].min(1)==x['D'].min(1))),'| but share of lights within plan distance 3 kept there',round(float(np.nanmean(fr(x,3,'plan')[0][o&(x['D'][:,x['K10']].min(1)==x['D'].min(1))])),2),'| one far light:',rat(x['u1'],x['u39'],o))
    for kind,R in (('plan',2.01),('plan',3.01),('plan',4.01),('plan',6.01)):
        f,n=fr(x,R,kind); print(f'   within {kind} {R:.0f} (typical {np.median(n):.0f} lights) TURN left by share kept:',{nm:rat(x['u10'],x['u39'],o&(f>=l)&(f<=h)) for nm,l,h in (('none',0,0),('1-34%',.01,.34),('35-66%',.35,.66),('67-100%',.67,1))})
print('\nADDITIVE LAW turn10 = f x turn39, weights w=exp(-(plan/xi)), xi and overall gain g from the other chips (g=1 means lights simply add)')
XI=np.arange(.3,8.01,.1); W=lambda x,xi:(lambda w:w[:,x['K10']].sum(1)/w.sum(1))(np.exp(-x['P']/xi)); res=lambda x,xi,g:np.median(abs(x['u10']-g*W(x,xi)*x['u39'])[x['ok']])
def fit(ys): return min(((np.mean([np.mean(np.minimum(abs(y['u10']-g*W(y,xi)*y['u39'])[y['ok']],20)) for y in ys]),xi,g) for xi in XI for g in np.arange(.2,1.61,.1)))
for x in G:
    _,xi,g=fit([y for y in G if y['c']!=x['c']]); o=x['ok']; p=W(x,xi)*x['u39']; sl=np.sum(p[o]*x['u10'][o])/np.sum(p[o]**2); r=np.random.default_rng(1); i=np.where(o)[0]; b=np.percentile([(lambda j:np.sum(p[j]*x['u10'][j])/np.sum(p[j]**2))(r.choice(i,len(i))) for _ in range(1000)],[2.5,97.5]); tr=[]
    for _ in range(200): k=r.choice(39,10,False); w=np.exp(-x['P']/xi); q=w[:,k].sum(1)/w.sum(1)*x['u39']; tr.append(np.corrcoef(q[o],x['u10'][o])[0,1])
    print(f"  {x['c']:9s} {x['d']:11s} reach {xi:.1f} sites, gain from others {g:.1f} | own slope {sl:.2f} [{b[0]:.2f}, {b[1]:.2f}] (1 = adds) corr {np.corrcoef(p[o],x['u10'][o])[0,1]:.2f}, wrong ten {np.mean(tr):.2f} (top {np.percentile(tr,97.5):.2f})")
print('\nSCRAMBLE (cost, ln over 8 pulses, median) and what is left at 10 lit')
for x in G:
    o=x['ok']; g=np.random.default_rng(1); ci=lambda v:np.percentile([np.median(g.choice(v,len(v))) for _ in range(1000)],[2.5,97.5]).round(4).tolist(); a,b=-x['l39'][o],-x['l10'][o]; print(f"  {x['c']:9s} {x['d']:11s} 39 lit {np.median(a):+.4f} {ci(a)} | 10 lit {np.median(b):+.4f} {ci(b)}")
