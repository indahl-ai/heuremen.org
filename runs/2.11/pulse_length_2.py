# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

import json,glob,re,os,numpy as np
P=os.path.expanduser('~/repo/parallax/out/qubit_fifth_run/data/fire/'); ST={'fez':1.66,'kingston':2.18,'pittsburgh':2.18,'boston':2.18,'phoenix':1.94,'marrakesh':2.684,'aachen':2.18}; out={}
for c in ST:
    X=[];Y=[];drop=0
    for f in sorted(glob.glob(f'{P}ibm_{c}/run*_payload_meta.json')):
        if re.search(r'run(90[123])_',f): continue
        try:
            p=json.load(open(f)); l=json.load(open(f.replace('payload_meta','look_ledger'))); m=json.load(open(f.replace('payload_meta','meta'))); E=p['job_metrics']['circuits_execution_time_ns']/1e3/m['shots']; rep=float(m['rep_delay_us'])
            ci=l['circuits']; n=sum(q['n_looks'] for q in ci); w=sum(sum(q.get('pre_waits_realized_us') or q['pre_waits_us']) for q in ci)
        except Exception: drop+=1; continue
        X.append((len(ci),n,w)); Y.append(E-rep*len(ci))
    X,Y=np.array(X,float),np.array(Y)
    if len(Y)<6: print(c,'too few',len(Y),'unread',drop); continue
    sol=lambda i:np.linalg.lstsq(X[i],Y[i],rcond=None)[0]; al=np.arange(len(Y)); s=sol(al); res=Y-X@s; keep=abs(res-np.median(res))<6*1.4826*np.median(abs(res-np.median(res)))+1e-9; k=al[keep]; s=sol(k); B=[]
    for sd in (1,2): g=np.random.default_rng(sd); B.append(np.percentile([sol(g.choice(k,len(k))) for _ in range(2000)],[2.5,97.5],axis=0))
    cond=np.linalg.cond(X[k]/X[k].max(0)); fx=np.linalg.lstsq(X[k][:,:2],Y[k]-X[k][:,2],rcond=None)[0]
    print(f'{c:10s} jobs {len(k)} of {len(Y)} (unread {drop}) | per circuit {s[0]:7.2f} us | per pulse {s[1]:.3f} [{B[0][0][1]:.3f}, {B[0][1][1]:.3f}] seed 2 [{B[1][0][1]:.3f}, {B[1][1][1]:.3f}] us, stated {ST[c]} | wait factor {s[2]:.4f} [{B[0][0][2]:.4f}, {B[0][1][2]:.4f}] | fit miss {np.median(abs((Y-X@s)[k])):.2f} us of {np.median(Y):.0f} | wait fixed at 1: per pulse {fx[1]:.3f} | cond {cond:.0f}'); out[c]=dict(L=float(s[1]),lo=float(B[0][0][1]),hi=float(B[0][1][1]),w=float(s[2]),Lfix=float(fx[1]))
json.dump(out,open('pulse_length.json','w'))
