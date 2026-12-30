# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
None
import os,sys,json,math,random,hashlib
H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,os.path.dirname(H))
import numpy as np, kick_lib as K
D0=json.load(open(os.path.join(os.path.dirname(H),'design.json'))); T0={t['name']:t for t in D0['targets']}
CP=['15-16','95-104']; DEP=[10,45]; SEQ=6; SHOTS=500; ARMS=['nobar_A','nobar_E','bar_A','bar_E']; SEED=20261221; PS,PT=.000425,.30; CAP=22.0; TF=os.path.join(H,'tasks.json'); SF=os.path.join(H,'sent.json')
def build():
    r=random.Random(SEED); out=[]
    for c in CP:
        t=T0[c]; P=[]
        for s in range(SEQ):
            for m in DEP:
                g,b,n=K.sequence(m,r); assert K.simulate(g)[2*b[0]+b[1]]>1-1e-9
                for a in ARMS: P.append(dict(arm=a,seq=s,depth=m,n_cz=n,expected=list(b),gates=g,measured=list(t['pair'])+(list(t['E']) if a.endswith('E') else [])))
        r.shuffle(P); out.append(dict(name='bar21_'+c,target=c,pair=t['pair'],spectators=t['E'],shots=SHOTS,programs=P))
    json.dump(out,open(TF,'w')); print(sum(len(x['programs']) for x in out),'programs, est $%.2f'%cost(out))
def cost(o): return sum(PT+len(x['programs'])*x['shots']*PS for x in o)
def circ(T,p):
    from braket.circuits import Circuit
    c=Circuit(); a,b=T['pair']
    for q in T['spectators']: c.rx(q,math.pi/2)
    for g in p['gates']:
        if g[0]=='cz': c.cz(a,b)
        elif g[0]=='rx': c.rx((a,b)[g[1]],g[2])
        else: c.rz((a,b)[g[1]],g[2])
    if p['arm'].startswith('bar'): c.barrier([a,b]+list(T['spectators']))
    o=Circuit().add_verbatim_box(c)
    for q in p['measured']: o.measure(q)
    return o
def read(C,seed=1,n=2000):
    None
    g=np.random.default_rng(seed); k={(c['target'],c['arm'],c['seq'],c['depth']):c['success']/c['shots'] for c in C}; tg=sorted({c['target'] for c in C})
    def one(b):
        o={}; S={}
        for t in tg:
            pk=range(SEQ) if not b else g.integers(0,SEQ,SEQ)
            for a in ARMS:
                for m in DEP: v=np.array([k[t,a,s,m] for s in pk]); S[t,a,m]=np.mean(g.binomial(SHOTS,v)/SHOTS if b else v)
        for w in tg+['pooled']:
            q=lambda a,m:np.mean([S[t,a,m] for t in (tg if w=='pooled' else [w])])
            for v in ('nobar','bar'):
                for m in DEP: o[w,f'gap_{v}_{m}']=q(v+'_E',m)-q(v+'_A',m); o[w,f'G_{v}_{m}']=-math.log(max(q(v+'_E',m)-.25,.005)/max(q(v+'_A',m)-.25,.005))
            for m in DEP: o[w,f'effect_{m}']=o[w,f'gap_nobar_{m}']-o[w,f'gap_bar_{m}']
            o[w,'growth']=o[w,'G_nobar_45']-o[w,'G_nobar_10']*4.5
        return o
    p=one(False); B=[one(True) for _ in range(n)]; return {x:(p[x],*np.percentile([b[x] for b in B],[2.5,97.5])) for x in p}
def verdict(R):
    P=lambda x:R['pooled',x]; e,b,n,gr=P('effect_10'),P('gap_bar_10'),P('gap_nobar_10'),P('growth')
    a='LIGHT EARLY DAMAGES, BARRIER REMOVES IT' if n[2]<0 and e[2]<0 and b[1]>-.05 else 'DAMAGE WITH AND WITHOUT BARRIER' if n[2]<0 and b[2]<0 else 'NO DAMAGE WITHOUT BARRIER: F456 FAILS' if n[1]>-.05 else 'CANNOT_TELL'
    s='STOPS (below light-all-along)' if n[2]<0 and gr[2]<0 else 'KEEPS GROWING (reaches or passes light-all-along)' if n[2]<0 and gr[1]>0 else 'CANNOT_TELL'; return a,s
def synthetic():
    T=json.load(open(TF));
    for w in ('null','early then stops','early never stops','damage both'):
        o={}
        for i in range(30):
            g=np.random.default_rng([7,i]); C=[]
            for t in T:
                for p in t['programs']:
                    m=p['depth']; s=.5868*math.exp(-.0195*m)*math.exp(.06*np.random.default_rng([i,p['seq'],m]).normal()); lit=p['arm'].endswith('E'); nb=p['arm'].startswith('nobar'); d=0
                    if lit and w!='null' and (nb or w=='damage both'): d=.0425*(m if w=='early never stops' else min(m,19))
                    C.append(dict(target=t['target'],arm=p['arm'],seq=p['seq'],depth=m,shots=SHOTS,success=int(g.binomial(SHOTS,.25+s*math.exp(-d)))))
            v=verdict(read(C,n=300)); o[v]=o.get(v,0)+1
        print(w,o)
if __name__=='__main__':
    c=sys.argv[1]
    if c=='build': build()
    elif c=='synthetic': synthetic()
    elif c in('dry','send'):
        T=json.load(open(TF)); assert cost(T)<=CAP; from braket.program_sets import ProgramSet; PS_=[ProgramSet([circ(t,p) for p in t['programs']]) for t in T]; print('circuits built',[len(t['programs']) for t in T],'est $%.2f'%cost(T))
        if c=='send':
            import boto3; from braket.aws import AwsDevice,AwsSession; S=json.load(open(SF)) if os.path.exists(SF) else {}
            ss=AwsSession(boto3.Session(region_name='us-west-1')); dv=AwsDevice(D0['device'],aws_session=ss); pr=dv.properties.service.deviceCost
            if dv.status not in ('ONLINE','PAUSED'): raise SystemExit(f'NOT SENT: device {dv.status}, available {dv.is_available}')
            if abs(pr.price-PS)>1e-9: raise SystemExit(f'NOT SENT: price {pr.price}')
            for t,ps in zip(T,PS_):
                if t['name'] in S: print('already sent',t['name']); continue
                S[t['name']]='SENDING'; json.dump(S,open(SF,'w')); q=dv.run(ps,shots=t['shots']*len(t['programs']),disable_qubit_rewiring=True,s3_destination_folder=('amazon-braket-us-west-1-%s'%ss.account_id,'tasks')); S[t['name']]=q.id; json.dump(S,open(SF,'w')); print('SENT',t['name'],q.id.split('/')[-1])
    elif c in('collect','analyze'):
        import boto3; from braket.aws import AwsQuantumTask,AwsSession; S=json.load(open(SF)); T={t['name']:t for t in json.load(open(TF))}; ss=AwsSession(boto3.Session(region_name='us-west-1')); C=[]
        for n,i in S.items():
            q=AwsQuantumTask(i,aws_session=ss); st=q.state(); print(n,st)
            if st!='COMPLETED': raise SystemExit('not complete, nothing read')
            R=q.result(); assert len(R)==len(T[n]['programs'])
            for p,r in zip(T[n]['programs'],R):
                e=r[0]; M=np.array(e.measurements); mq=[int(x) for x in e.measured_qubits]; ix=[mq.index(x) for x in T[n]['pair']]; ok=(M[:,ix]==np.array(p['expected'])).all(1); C.append(dict(target=T[n]['target'],arm=p['arm'],seq=p['seq'],depth=p['depth'],shots=len(M),success=int(ok.sum()),measured=mq,ones=M.sum(0).tolist()))
        json.dump(C,open(os.path.join(H,'cells.json'),'w'))
        for sd in (1,2): r=read(C,sd); print('seed',sd,verdict(r)); [print('  ',k,'%+.3f [%+.3f, %+.3f]'%v) for k,v in r.items()]
