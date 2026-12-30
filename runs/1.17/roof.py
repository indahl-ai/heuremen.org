# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.


import json,re,numpy as np,collections
R='~/repo/arxiv_one_readout/'; w180=lambda x:(x+180)%360-180; cr=lambda a,b:np.corrcoef(a,b)[0,1]
def bits(x):
    x=np.asarray(x);
    return x.reshape(x.shape[0],-1) if x.dtype!=object else np.stack(x)
def load(d,c):
    J=json.load(open(f'{R}{d}/job_ibm_{c}.json')); z=np.load(f'{R}{d}/raw_ibm_{c}.npz',allow_pickle=True); M=J['meta']; S=J['S']; A={}; fin={int(re.search(r'(\d+)$',k).group(1)):k for k in z.files if 'fin' in k and 'efin' not in k}
    for i,m in enumerate(M):
        if m['arm'] not in 'SC' or i not in fin: continue
        b=bits(z[fin[i]])
        if b.shape[1]!=len(S): b=np.unpackbits(b.astype(np.uint8),axis=1)[:,::-1][:,:len(S)]
        A.setdefault((m['arm'],m['mode'],m['N'],m['K']),{}).setdefault(m['setting'][0],[]).append(1-2*b.mean(0))
    H={k:np.mean(v['X'],0)+1j*np.mean(v['Y'],0) for k,v in A.items()}; p=json.load(open(f'{R}pairs_repeat/pairs_backend_properties_ibm_{c}.json')); adj=collections.defaultdict(set)
    for g in p['gates']:
        if len(g['qubits'])==2: a,b=g['qubits']; adj[a].add(b); adj[b].add(a)
    def bfs(s):
        d={s:0}; f=[s]
        while f:
            n=[]
            for u in f:
                for v in adj[u]:
                    if v not in d: d[v]=d[u]+1; n.append(v)
            f=n
        return d
    D=np.array([[bfs(e).get(s,99) for e in J['E']] for s in S]) if len(S)<200 else None
    r={n:H['S','M',n,39]/H['S','D',n,39] for n in (2,4,8)}; a2=np.degrees(np.angle(r[2])); a4=2*a2+w180(np.degrees(np.angle(r[4]))-2*a2); a8=2*a4+w180(np.degrees(np.angle(r[8]))-2*a4); g=lambda K:H['C','M',8,K]/H['C','D',8,K]; t10=np.degrees(np.angle(g(10))); ok=(abs(H['S','D',0,39])>.7)&(abs(H['S','D',8,39])>.25)&(abs(H['C','D',8,10])>.25); t10=t10+360*np.round((np.clip(a8,-1e3,1e3)*0-0)/360)
    return dict(c=c,d=d,D=D,E=J['E'],K10=[J['E'].index(q) for q in J['K10']],t39=a8,t10=t10,t1=np.degrees(np.angle(g(1))),l39=np.log(abs(r[8])),l10=np.log(abs(g(10))),ok=ok,h0=abs(H['S','D',0,39]))
L=[load('control_run',c) for c in ('fez','kingston','marrakesh')]+[load('dose_repeat','fez')]
XI=np.arange(.2,6.01,.1)
def share(x,xi,K): W=np.exp(-(x['D']-1)/xi); return W[:,K].sum(1)/W.sum(1)
def pre(x,xi,K=None):
    s=share(x,xi,x['K10'] if K is None else K); return s*x['t39']
miss=lambda x,p:np.median(abs(w180(x['t10']-p))[x['ok']])
for x in L:
    oth=[y for y in L if y['c']!=x['c']]; xi=XI[np.argmin([np.mean([np.mean(np.minimum(abs(w180(y['t10']-pre(y,q)))[y['ok']],30)) for y in oth]) for q in XI])]; p=pre(x,xi); o=x['ok']; g=np.random.default_rng(1); tr=[(miss(x,pre(x,xi,g.choice(39,10,False))),cr(pre(x,xi,g.choice(39,10,False))[o],(p+w180(x['t10']-p))[o])) for _ in range(300)]; y=p+w180(x['t10']-p); sl=lambda i:np.sum(p[i]*y[i])/np.sum(p[i]**2); ix=np.where(o)[0]; b=np.percentile([sl(g.choice(ix,len(ix))) for _ in range(2000)],[2.5,97.5]); s=share(x,xi,x['K10'])
    print(f"{x['c']:9s} {x['d']:11s} spectators {o.sum()}, known-good hand {np.median(x['h0']):.2f} | reach xi {xi:.1f} couplings (from the other chips) | 10-lit turn: corr {cr(p[o],y[o]):.2f}, slope {sl(ix):.2f} [{b[0]:.2f}, {b[1]:.2f}], miss {miss(x,p):.1f} deg | wrong ten: corr {np.mean([t[1] for t in tr]):.2f}, miss {np.mean([t[0] for t in tr]):.1f} | everyone 10/39: miss {miss(x,x['t39']*10/39):.1f} | light does nothing {np.median(abs(x['t10'][o])):.1f}")
    for nm,k in (('all near lights kept (share>.9)',s>.9),('half',(s>.25)&(s<=.9)),('near lights off (share<.1)',s<.1)): k=k&o; print(f"      {nm:32s} n {k.sum():3d}: 39 lit {np.median(abs(x['t39'][k])) if k.any() else np.nan:.1f} deg, 10 lit {np.median(abs(x['t10'][k])) if k.any() else np.nan:.1f}, predicted {np.median(abs(p[k])) if k.any() else np.nan:.1f}")
    kap=np.median(abs(x['t39'][o]))/8; c=-np.median(x['l39'][o])/8; print(f"      steady turn {kap:.2f} deg/pulse, random kick from the cost {np.degrees(np.sqrt(max(2*c,0))):.2f} deg/pulse; one far light: {np.median(abs(x['t1'][o])):.1f} deg after 8")
