# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
import sys; sys.path.insert(0,'~/work/check_f/logic'); import held

import json,os,numpy as np
R=os.path.expanduser('~/repo/arxiv_one_readout/'); wr=lambda x:(np.asarray(x)+180)%360-180; bit=lambda a,k:(a[:,a.shape[1]-1-k//8]>>(k%8))&1; TOT=[]
for c in('fez','kingston','marrakesh'):
    S1={}; E1={}
    for run in('control_run','dose_repeat'):
        f=R+run+'/job_ibm_%s.json'%c
        if not os.path.exists(f): continue
        J=json.load(open(f)); z=np.load(R+run+'/raw_ibm_%s.npz'%c); M=J['meta']; S=J['S']; n=len(S); H={}
        for md in 'MD':
            v=[]
            for st in('XX','YY'):
                ii=[i for i,m in enumerate(M) if m['arm']=='C' and m.get('K')==1 and m.get('N')==8 and m['mode']==md and m['setting']==st]
                if not ii: break
                a=np.concatenate([z['fin_%d'%i] for i in ii]); v.append(np.array([1-2*bit(a,k).mean() for k in range(n)])); ns=len(a)
            if len(v)==2: H[md]=v[0]+1j*v[1]
        if len(H)<2: continue
        t=np.degrees(np.angle(H['M']*np.conj(H['D']))); e=np.degrees(np.hypot(1/abs(H['M']),1/abs(H['D']))/np.sqrt(ns)); S1[run]=dict(zip(S,t)); E1[run]=dict(zip(S,e)); print(c,run,'singles from',ns,'shots; biggest over 8 pulses:',sorted([(q,round(float(x),1)) for q,x in zip(S,t) if not held.out(c,q)],key=lambda y:-abs(y[1]))[:8])
    P={}
    for d in('control_run','pairs_repeat'):
        for k in(0,1):
            J=json.load(open(R+d+'/pairsjob_ibm_%s_copy%d.json'%(c,k))); z=np.load(R+d+'/pairsraw_ibm_%s_copy%d.npz'%(c,k)); M=J['meta']; prs=J['pairs']
            order=[q for p in prs for q in p]+list(J['singles']); sq=lambda x:x.reshape(len(x),-1); cal={m['state']:sq(z['c_%d'%i]) for i,m in enumerate(M) if m['arm']=='CAL'}; m0,m1=cal['0'].mean(0),cal['1'].mean(0)
            sg=lambda x,q:1-2.*(abs(x-m1[q])<abs(x-m0[q])); Q=np.array(prs); r0=np.array([sg(cal['0'][:,q],q).mean() for q in range(156)]); r1=np.array([sg(cal['1'][:,q],q).mean() for q in range(156)]); lean=(r0+r1)/2; gain=(r0-r1)/2
            def phase(md,K):
                g={}
                for i,m in enumerate(M):
                    if m['arm']=='P' and m['mode']==md and m['N']==4 and m['K']==K and m['setting']!='ZZ':
                        a=sq(z['fin_%d'%i]); assert a.shape[1]==len(order); A=(sg(a[:,0:2*len(prs):2],Q[:,0])-lean[Q[:,0]])/gain[Q[:,0]]; B=(sg(a[:,1:2*len(prs):2],Q[:,1])-lean[Q[:,1]])/gain[Q[:,1]]; g[m['setting']]=((A*B).mean(0),(A*B).std(0)/np.sqrt(len(a)))
                w=(g['XX'][0]-g['YY'][0])/2+1j*(g['XY'][0]+g['YX'][0])/2; return w,np.sqrt(sum(g[s][1]**2 for s in g))/2/np.sqrt(2)
            (a,ea),(b,eb)=phase('M',1),phase('D',39); t=np.degrees(np.angle(a*np.conj(b))); e=np.degrees(np.hypot(ea/abs(a),eb/abs(b)))
            for p,x,y,l in zip(prs,t,e,abs(b)): P.setdefault(tuple(p),[]).append((x,y,l,d,k))
    s=S1['control_run']; es=E1['control_run']; rows=[]
    P={p:v for p,v in P.items() if not any(held.out(c,q) for q in p)}; held.stop(c,[q for p in P for q in p])
    for p,v in P.items():
        v=np.array([(x[0],x[1]) for x in v]); w=1/v[:,1]**2; mean=(v[:,0]*w).sum()/w.sum(); err=1/np.sqrt(w.sum()); f=(s[p[0]]+s[p[1]])/2; ef=np.hypot(es[p[0]],es[p[1]])/2; rows.append((p,f,ef,float(np.median(v[:,0])),mean,err,s[p[0]]/2,s[p[1]]/2,v[:,0].round(1).tolist()))
    A=np.array([[r[1],r[2],r[4],r[5],r[6],r[7]] for r in rows]); sig=np.hypot(A[:,1],A[:,3]); land=abs(A[:,2]-A[:,0])<2*sig; zero=abs(A[:,2])<2*sig
    print('%s: %d pairs | sum lands within 2 errors %d | if the pair did not turn %d | first qubit alone %d | second alone %d | called to turn by over 2 errors: %d, landed %d, if no turn %d'%(c,len(rows),land.sum(),zero.sum(),(abs(A[:,2]-A[:,4])<2*sig).sum(),(abs(A[:,2]-A[:,5])<2*sig).sum(),(abs(A[:,0])>2*sig).sum(),(land&(abs(A[:,0])>2*sig)).sum(),(zero&(abs(A[:,0])>2*sig)).sum()))
    for i in np.argsort(-np.maximum(abs(A[:,0]),abs(A[:,2]))):
        r=rows[i]
        if max(abs(r[1]),abs(r[4]))>6 or not land[i]: print('   q%d-q%d: each %.1f and %.1f, sum %.1f (%.1f) | pair: middle %.1f, mean %.1f (%.1f), readings %s %s'%(*r[0],r[6],r[7],r[1],r[2],r[3],r[4],r[5],r[8],'' if land[i] else 'MISSES by %.1f errors'%(abs(r[4]-r[1])/sig[i])))
