# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
"""Two qubits at the left ends of their rows, q40 and q80, in every eight-pulse layout of 21 and 22 October 2026 where they were neighbors. 2 January 2027, defined after seeing the data.
The turn is in degrees a pulse, against an equal wait in the same job, with one standard error. Needs numpy and reach_run.zip (argument 1)."""
import io,json,sys,zipfile,collections,numpy as np
Z=zipfile.ZipFile(sys.argv[1]); N=Z.namelist()
def get(end):
    p=[n for n in N if n.endswith(end)]; assert len(p)==1,(end,p); return Z.read(p[0])
js=lambda p:json.loads(get(p)); raw=lambda p:np.load(io.BytesIO(get(p))); nb=collections.defaultdict(set); R=[]
for a,b in js('reach-run/job_reach_ibm_fez.json')['info']['coupling_edges']: nb[a].add(b); nb[b].add(a)
def patch(q):
    if q%20<16: return (q%20//4,q//40)
    s={patch(m) for m in nb[q]}; return s.pop() if len(s)==1 else None
def add(c,run,lit,S,z,meta,ok):
    for q in (40,80):
        if q not in S: continue
        i=list(S).index(q); a={}
        for mode in 'DM':
            v=[]
            for st in ('XX','YY'):
                b=np.concatenate([np.unpackbits(z['fin_%d'%j],axis=1)[:,::-1][:,i] for j,m in enumerate(meta) if m['mode']==mode and m['setting']==st and m['N']==8 and ok(m)]); v.append(1-2*b.mean()); n=len(b)
            a[mode]=v
        w,p=np.hypot(*a['D']),np.hypot(*a['M']); t=(np.degrees(np.arctan2(a['M'][1],a['M'][0])-np.arctan2(a['D'][1],a['D'][0]))+180)%360-180
        R.append((q,c,run,len(lit),t/8,np.degrees(np.hypot(1/w,1/p)/np.sqrt(n))/8,p,w,[e for e in lit if patch(e)==patch(q)],84 in lit))
for c in ('fez','marrakesh','kingston'):
    for f,keys in (('reach-run/%s_reach_ibm_'+c,None),('deciding-runs/%s_distance_ibm_'+c,('ball','spread'))):
        j=js(f%'job'+'.json'); z=raw(f%'raw'+'.npz')
        if keys is None:
            for i,l in enumerate(j['info']['layouts']): add(c,'around q%d'%l['centre'],l['E'],l['S'],z,j['meta'],lambda m:m['layout']==i)
        else:
            for l in keys: add(c,'third run, '+l,j['info']['E_'+l],j['info']['S_'+l],z,j['meta'],lambda m:m['layout']==l)
    for d in ('control-run',)+(('dose-repeat',) if c=='fez' else ()):
        j=js(d+'/job_ibm_%s.json'%c); z=raw(d+'/raw_ibm_%s.npz'%c)
        for lay,K,arm,lit in (('39',39,'S',j['E']),('ten',10,'C',j['K10']),('one',1,'C',j['K1'])): add(c,d+' '+lay,lit,j['S'],z,j['meta'],lambda m:m['arm']==arm and m['K']==K)
print(__doc__)
for q in (40,80):
    for lit in (True,False):
        V=[r for r in R if r[0]==q and bool(r[8])==lit]; print('\nq%d, own patch %s: %d readings, size %.2f to %.2f, %d of them within 0.4'%(q,'pulsed' if lit else 'dark',len(V),min(abs(r[4]) for r in V),max(abs(r[4]) for r in V),sum(round(abs(r[4]),1)<=.4 for r in V)))
        for r in sorted(V,key=lambda r:r[1]): print('   %-9s %-18s %2d pulsed | turn %6.2f, error %5.2f | signal %.3f of %.3f | own patch %s%s'%(r[1:8]+(r[8] or 'dark',', q84 pulsed' if r[9] else '')))
