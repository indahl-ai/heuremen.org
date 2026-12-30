# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
None
import io,contextlib
s=open('~/work/check_c/suspects_ten.py').read() if False else open('~/work/seat/field/suspects.py').read().split("def susp(")[0].split('"""',2)[2]
with contextlib.redirect_stdout(io.StringIO()): exec(s)
RW=dict(OB)
for c in C:
    J=json.load(open(A+'control_run/job_ibm_%s.json'%c)); z=np.load(A+'control_run/raw_ibm_%s.npz'%c); S_=np.array(J['S']); LIT[4]=set(map(int,J['K10'])); LIT[5]={0}
    for p,k in ((4,10),(5,1)):
        t,e=arm(J,z,len(S_),k,(0,1))
        for i,q in enumerate(S_):
            if np.isfinite(t[i]): RW[c,int(q),p]=(float(t[i]),float(e[i]))
def cut(dx,dy):
    f=lambda q:(int((XY[q][0]+dx)//4),int((XY[q][1]/2+dy)//2)); B={}
    for q in range(156):
        if q%20<16: B[q]=f(q)
    for q in range(156):
        if q%20>=16: n={B[m] for m in nb[q]}; B[q]=n.pop() if len(n)==1 else None
    return B
def table(B,skip=()):
    r=[]
    for (c,q,p),(v,e) in RW.items():
        if q in skip or B[q] is None: continue
        d=[D[q,x] for x in LIT[p] if x!=q];
        if not d or min(d)>4.3: continue
        r.append((c,q,p,abs(v),any(B[x]==B[q] for x in LIT[p] if x!=q),round(min(d),2),bool(nb[q]&LIT[p])))
    return r
g=np.random.default_rng(88)
def test(r,n=2000):
    a=np.array([x[3] for x in r]); f=np.array([x[4] for x in r]); cl=np.array(['%s%s%.2f'%(x[0],x[6],x[5]) for x in r]); G=[np.where(cl==k)[0] for k in np.unique(cl)]; st=lambda h:np.mean(np.concatenate([[0]]+[[(a[i][h[i]]>=3).mean()-(a[i][~h[i]]>=3).mean()]*min(h[i].sum(),(~h[i]).sum()) for i in G if 0<h[i].sum()<len(i)]))
    o=st(f); d=[]
    for _ in range(n):
        h=f.copy()
        for i in G: h[i]=f[g.permutation(i)]
        d.append(st(h))
    return o,(np.sum(np.array(d)>=o)+1)/(n+1),a,f
def show(t,r):
    if not 0<sum(x[4] for x in r)<len(r): print('  %s: one-sided'%t); return
    o,p,a,f=test(r); print('  %-26s IN the patch: %d rows, loud %d (%.0f in 100), middle %.1f | nobody in it: %d rows, loud %d (%.0f in 100), middle %.1f | matched gap in loud share %+.2f, dealt %.4f'%(t,f.sum(),(a[f]>=3).sum(),100*(a[f]>=3).mean(),np.median(a[f]),(~f).sum(),(a[~f]>=3).sum(),100*(a[~f]>=3).mean(),np.median(a[~f]),o,p))
B=cut(0,0); r=table(B); print('bridges between patches, left out by name:',' '.join('q%d'%q for q in range(156) if B[q] is None)); show('all',r); [show(c,[x for x in r if x[0]==c]) for c in C]
idea=(1,20,21,23,40,41,43,61,56,91,109,73,80); show('without the idea\'s seats',table(B,idea)); show('nearest lit past 1.5 steps',[x for x in r if x[5]>1.5])
print('SHIFTED CUTS'); [show('columns +%d rows +%d'%(dx,dy),table(cut(dx,dy))) for dy in (0,1) for dx in range(4) if dx or dy]
print('LOUD WITH NOBODY IN THE PATCH:'); L=sorted({(q,p) for c,q,p,a,f,d,w_ in r if not f and a>=3}); print('  '+', '.join('q%d p%d (%s)'%(q,p,' '.join('%s%+.1f'%(c[0],RW[c,q,p][0]) for c in C if (c,q,p) in RW)) for q,p in L))
