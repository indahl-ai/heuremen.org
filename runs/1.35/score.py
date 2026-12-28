"""score.py: scores CALLS_1.md. One pulse on one qubit, q = exp(-c + i kappa), from the 21 Oct ~21:10 single-spectator jobs (control_run/iqraw), builds Bell pairs elsewhere: pair(N) = (q_a q_b)^N.
  python3 score.py known    data already read (22 Oct pairs, N=4) + planted worlds.   python3 score.py open    the called data."""
import sys,json,os,io,contextlib,numpy as np
H=os.environ.get('DATA','.')+'/'  # set DATA to the folder holding the private helper and run files; sys.path.insert(0,H+'helpers/pairs'); O=H+'readout_runs/'; w=lambda x:(x+180)%360-180
_c=os.getcwd(); os.chdir(H+'helpers/pairs')
with contextlib.redirect_stdout(io.StringIO()): import build as BD
os.chdir(_c)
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
def keystone(c,Q21):
    """31 Oct: each qubit alone (setup S, N=8) builds that day's Bell pairs (setup P, N=4). Turns are unwrapped with the 21 Oct value. A = copy 0, B = copy 1, averaged."""
    D=H+'runs/2026-10-31-keystone/'; J=json.load(open(D+f'job_keystone_ibm_{c}.json')); K=J['keys']; S=J['S']; P=J['pairs']; h={}; par={}
    for cp in 'AB':
        z=np.load(D+f'raw_keystone_ibm_{c}_{cp}.npz')
        for i,(a,arm,st) in enumerate(K):
            if arm not in 'MD' or f'fin_{i}' not in z.files: continue
            if a=='S' and st in 'XY': h.setdefault((arm,st),[]).append(1-2.*BITS(z[f'fin_{i}'],len(S)).mean(0))
            if a=='P' and st in ('XX','YY','XY','YX'): b=BITS(z[f'fin_{i}'],2*len(P)); par.setdefault((arm,4),{}).setdefault(st,[]).append(((1-2.*b[:,0::2])*(1-2.*b[:,1::2])).mean(0))
    Hs={a:np.mean(h[a,'X'],0)+1j*np.mean(h[a,'Y'],0) for a in 'MD'}; r=Hs['M']/Hs['D']; ph=np.degrees(np.angle(r)); Q={}
    for i,s_ in enumerate(S):
        if s_ in Q21 and abs(Hs['D'][i])>.25: k=8*Q21[s_][0]; Q[s_]=((k+w(ph[i]-k))/8,-np.log(abs(r[i]))/8,0.)
    H_=table({k:{st:np.mean(v,0) for st,v in e.items()} for k,e in par.items()}); return P,H_['M',4]/H_['D',4],abs(H_['D',4]),np.ones(len(P)),Q
if __name__=='__main__':
    m=sys.argv[1]
    if m=='known':
        X=json.load(open(H+'helpers/pairs/bell_rows.json'))
        for c in ('fez','kingston','marrakesh'):
            Q=BD.singles(c); x=[q for q in X if q['job']==['pairs_repeat',c,0]][0]; P=x['pairs']; r=np.exp(np.array(x['l4'])+1j*np.radians(x['t4'])); one=np.ones(len(P)); show(f'known-good {c} N=4',judge(P,r,one,one,Q,4),12)
            g=np.random.default_rng(3); ka=np.array([-(Q[a][0]+Q[b][0]) if a in Q and b in Q else 0 for a,b in P])
            for nm,f in (('planted law true',1.),('planted turn 20% too small',.8),('planted no turn',0.)):
                for N,line in ((8,15),(16,30)): show(f'   {nm} N={N}',judge(P,np.exp(1j*np.radians(N*ka*f+g.normal(0,4,len(P)))),one,one,Q,N),line)
    if m=='open':
        for c in ('fez','kingston','marrakesh'):
            Q=BD.singles(c); P,R=headline('headline_run',c)
            for N,line,t in ((8,15,'CALL 1'),(16,30,'CALL 2'),(32,60,'CALL 3')): show(f'{t} {c} N={N}',judge(P,*R[N],Q,N),line)
        P,R=headline('entangle_run','marrakesh'); Q=BD.singles('marrakesh')
        for N,line in ((8,15),(16,30)): show(f'CALL 4 marrakesh, other account, N={N}',judge(P,*R[N],Q,N),line)
        for c in ('kingston','marrakesh'):
            P,r,d,h0,Q=keystone(c,BD.singles(c)); show(f'CALL 5 {c}, 31 Oct qubits alone -> 31 Oct Bell pairs, N=4',judge(P,r,d,h0,Q,4),12)
