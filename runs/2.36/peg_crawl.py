# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.


import os,glob,json,numpy as np,collections,datetime as dt
D=os.path.expanduser('~/repo/qia_cal/data/')
import sys; sys.path.insert(0, os.path.expanduser('~/repo/lib')); import ibm_records as IR
def T(s): return IR.stated_date(s)
rows=collections.defaultdict(list)
for f in glob.glob(D+'res_d*.json'):
    try:
        j=json.load(open(f)); q=j['qubits']; t=T(j['window_utc'][0])
        ds=sorted(T(x['ibm_t1_date']) for x in q if x.get('ibm_t1_date')); age=(t-ds[len(ds)//2]).total_seconds()/3600
        cd=collections.Counter(T(x['ibm_t1_date']) for x in q if x.get('ibm_t1_date')).most_common(1)[0][0]
        gap=np.median([np.log(x['t1']/x['ibm_t1']) for x in q if x.get('t1') and x.get('ibm_t1') and x['t1']>0 and x['ibm_t1']>0])
        p10=np.nanmedian([x['p10'] for x in q if x.get('p10') is not None])
    except Exception: continue
    if 0<=age<200: rows[j['processor'].replace('ibm_','')].append((age,cd,gap,p10))
rho=lambda a,b: np.corrcoef(np.argsort(np.argsort(a)),np.argsort(np.argsort(b)))[0,1]; rng=np.random.default_rng(1)
print('%-11s %5s %8s | %-26s | %-26s | %s'%('chip','jobs','age med','T1 gap vs hours since refresh','dark score vs hours','T1 gap 0-3h vs 12h+'))
sg=[];sd=[]
for c,v in sorted(rows.items()):
    cyc=collections.defaultdict(list)
    for a,cd,g,p in v: cyc[cd].append(p)
    med={k:np.median(x) for k,x in cyc.items()}
    a=np.array([x[0] for x in v]); g=np.array([x[2] for x in v]); dk=np.array([x[3]-med[x[1]] for x in v]); out=[]
    for y in (g,dk):
        r=rho(a,y); nl=np.array([rho(rng.permutation(a),y) for _ in range(2000)]); out.append('%+.3f (|null|>= %.3f)'%(r,(np.abs(nl)>=abs(r)).mean()))
    sg.append(rho(a,g)); sd.append(rho(a,dk))
    early=g[a<3]; late=g[a>=12]
    print('%-11s %5d %7.1fh | %-26s | %-26s | %+.3f (n%d) vs %+.3f (n%d)'%(c,len(v),np.median(a),*out,np.median(early) if len(early) else np.nan,len(early),np.median(late) if len(late) else np.nan,len(late)))
print('T1 gap vs hours: same sign on %d of %d chips (median %+.3f); dark score vs hours: %d of %d positive (median %+.3f)'%(sum(1 for x in sg if x<0) if np.median(sg)<0 else sum(1 for x in sg if x>0),len(sg),np.median(sg),sum(1 for x in sd if x>0),len(sd),np.median(sd)))
