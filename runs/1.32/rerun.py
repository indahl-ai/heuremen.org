"""H-4. Each qubit measured alone gives q = exp(-c + i kappa). A linked pair after N pulses is called as (q_a q_b)^N. Same reader and same cuts as the scorer sealed before
the pairs were scored (score.py; hash in HASHES_1.txt), put in one file with its data beside it. Prints calls 1 to 4, and how many of the 48 pairs could be read.
python3 rerun.py"""
import os,json,numpy as np
D=os.path.join(os.path.dirname(os.path.abspath(__file__)),'data',''); O=D; R=D+'control_run/'; w=lambda x:(x+180)%360-180
def singles(c):
    J=json.load(open(f'{R}iqjob_ibm_{c}.json')); z=np.load(f'{R}iqraw_ibm_{c}.npz'); M=J['meta']; S=J['S']; sq=lambda x:x.reshape(x.shape[0],-1); cal={'0':[],'1':[]}
    for i,m in enumerate(M):
        if m['arm']=='CAL': cal[str(m['state'])].append(sq(z[[k for k in z.files if k.endswith(f'_{i}') and not k.startswith('m')][0]]))
    c0,c1=[np.concatenate(cal[s]) for s in '01']; m0=c0.mean(0); d=c1.mean(0)-m0; sep=abs(d)/np.sqrt((abs(c0-m0)**2).mean(0)/2); q=np.array(S); A={}
    for i,m in enumerate(M):
        if m['arm']!='S': continue
        x=sq(z[f'fin_{i}']); assert x.shape[1]==len(S),x.shape; b=np.where(((x-m0[q])*np.conj(d[q])).real/abs(d[q])**2>.5,-1.,1.).mean(0); A.setdefault((m['mode'],m['N']),{}).setdefault(m['setting'][0],[]).append(b)
    H={k:np.mean(v['X'],0)+1j*np.mean(v['Y'],0) for k,v in A.items()}; r={n:H['M',n]/H['D',n] for n in (2,4,8)}; p2=np.angle(r[2]); p4=2*p2+np.angle(r[4]*np.exp(-2j*p2)); p8=2*p4+np.angle(r[8]*np.exp(-2j*p4)); kap=(2*p2+4*p4+8*p8)/84; cost=-(2*np.log(abs(r[2]))+4*np.log(abs(r[4])))/20; ok=(abs(H['D',0])>.7)&(sep[q]>3)&(abs(H['D',8])>.15); fade=np.log(abs(H['D',4])/abs(H['D',0]))
    return {s:(np.degrees(kap[i]),cost[i],fade[i]) for i,s in enumerate(S) if ok[i]}
BITS=lambda a,n:np.unpackbits(np.asarray(a,np.uint8),axis=1)[:,::-1][:,:n]
def table(par):
    """par[(mode,N)][setting] = parity mean per pair -> M/D ratio and D hand, sign as analyze_pairs_iq.py"""
    H_={k:(e['XX']-e['YY'])/2-1j*(e['XY']+e['YX'])/2 for k,e in par.items()}; return H_
def headline(fo,c):
    J=json.load(open(f'{O}{fo}/job_ibm_{c}.json')); z=np.load(f'{O}{fo}/raw_ibm_{c}.npz'); P=J['pairs']; par={}
    n=z['fin_0'].shape[1]*8
    for i,m in enumerate(J['meta']):
        b=BITS(z[f'fin_{i}'],2*len(P)); par.setdefault((m['mode'],m['N']),{})[m['setting']]=((1-2.*b[:,0::2])*(1-2.*b[:,1::2])).mean(0)
    H_=table(par); return P,{N:(H_['M0',N]/H_['D',N],abs(H_['D',N]),abs(H_['D',0])) for N in (8,16,32) if ('M0',N) in H_}
def judge(P,r,d,h0,Q,N,sd=1,nb=2000):
    ok=np.array([(a in Q and b in Q) for a,b in P])&(d>.15)&(h0>.6); ix=np.where(ok)[0]; ka=np.array([-(Q[P[i][0]][0]+Q[P[i][1]][0]) for i in ix]); ca=np.array([Q[P[i][0]][1]+Q[P[i][1]][1] for i in ix]); o=np.degrees(np.angle(r[ix])); g=np.random.default_rng(sd); e=abs(w(o-N*ka)); A=np.array([Q[P[i][0]][0] for i in ix]); B=np.array([Q[P[i][1]][0] for i in ix]); tr=[np.median(abs(w(o+N*(A+B[g.permutation(len(ix))])))) for _ in range(500)]
    md=lambda f:np.percentile([f(g.integers(0,len(ix),len(ix))) for _ in range(nb)],[2.5,97.5]); sig=abs(r[ix]-np.exp(-N*ca+1j*np.radians(N*ka))); return dict(n=len(ix),miss=float(np.median(e)),ci=md(lambda i:np.median(e[i])).tolist(),trap=float(np.median(tr)),trap_lo=float(np.percentile(tr,2.5)),nolight=float(np.median(abs(o))),signal=float(np.median(sig)),signal_none=float(np.median(abs(r[ix]-1))),lost=float(np.median(-np.log(abs(r[ix])))),lost_pred=float(np.median(N*ca)))
def verdict(x,line): return 'NOT READABLE (under 15 pairs)' if x['n']<15 else 'HIT' if x['ci'][1]<line and x['ci'][1]<x['trap_lo'] else 'MISS' if x['ci'][0]>line or x['ci'][0]>x['trap'] else 'CANNOT_TELL'
def show(t,x,line): print(f"{t}: {verdict(x,line)} (line {line} deg) | pairs {x['n']}, turn miss {x['miss']:.1f} deg [{x['ci'][0]:.1f}, {x['ci'][1]:.1f}], swapped partners {x['trap']:.1f} (best 2.5% {x['trap_lo']:.1f}), light does nothing {x['nolight']:.1f} | whole signal miss {x['signal']:.3f} against {x['signal_none']:.3f} | lost {x['lost']:.3f}, predicted {x['lost_pred']:.3f}")

def left(t,P,r,d,h0,Q):
    one=[p for p in P if not (p[0] in Q and p[1] in Q)]; two=[p for i,p in enumerate(P) if p not in one and not (d[i]>.15 and h0[i]>.6)]
    print(f"    {t}: {len(P)} pairs on file, {len(P)-len(one)-len(two)} used | left out, a qubit too faint or too mixed alone: {one} | left out, the pair too faded: {two}")
if __name__=='__main__':
    for c in ('fez','kingston','marrakesh'):
        Q=singles(c); P,R_=headline('headline_run',c)
        for N,line,t in ((8,15,'CALL 1'),(16,30,'CALL 2'),(32,60,'CALL 3')): show(f'{t} {c} N={N}',judge(P,*R_[N],Q,N),line); left(f'N={N}',P,*R_[N],Q)
    P,R_=headline('entangle_run','marrakesh'); Q=singles('marrakesh')
    for N,line in ((8,15),(16,30)): show(f'CALL 4 marrakesh, other account, N={N}',judge(P,*R_[N],Q,N),line); left(f'N={N}',P,*R_[N],Q)
