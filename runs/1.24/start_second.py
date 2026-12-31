# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import json,os,numpy as np
B=os.path.expanduser('~/work/check_m/last_ride/h03/data/'); H=os.path.expanduser('~/work/first_day_error_20261231/')
def arrows(job,raw,day):
    J=json.load(open(B+job)); z=np.load(B+raw); S=np.array(J['S']); M=J['meta']; out={}
    if day==2:
        cal={s:np.concatenate([z['c_%d'%i] for i,m in enumerate(M) if m['arm']=='CAL' and m['state']==s])[:,S] for s in '01'}
        c0,c1=cal['0'].mean(0),cal['1'].mean(0); bit=lambda x:(abs(x-c1)<abs(x-c0)); a,b=bit(cal['0']).mean(0),1-bit(cal['1']).mean(0)
    for i,m in enumerate(M):
        if m['arm']!='S': continue
        x=z['fin_%d'%i]
        if day==2: x=x if x.shape[1]==len(S) else x[:,S]; p=bit(x).mean(0); v=1-2*(p-a)/(1-a-b)
        else: v=1-2*np.unpackbits(x,axis=1)[:,::-1][:,:len(S)].mean(0)
        out.setdefault((m.get('mode'),m.get('N')),{}).setdefault(m['setting'],[]).append(v)
    return S,{k:np.mean(d['XX'],0)+1j*np.mean(d['YY'],0) for k,d in out.items() if {'XX','YY'}<=set(d)}
G={}; import io,sys,contextlib
P=os.path.dirname(B[:-1])+'/turns.py'; s=open(P).read(); r="    for a,b_ in x.items(): tot"; s=s.replace(r,"    G[c]=(land.copy(),d.copy(),e.copy())\n"+r); sys.argv=[P,'all']
with contextlib.redirect_stdout(io.StringIO()): exec(compile(s,P,'exec'),{'__name__':'x','__file__':P,'G':G})
wr=lambda x:(x+180)%360-180; T={}
for c in ('fez','kingston','marrakesh'):
    D=[arrows('control_run/job_ibm_%s.json'%c,'control_run/raw_ibm_%s.npz'%c,1),arrows('flipcheck_run2/flipjob_ibm_%s.json'%c,'flipcheck_run2/flipraw_ibm_%s.npz'%c,2)]
    S=D[0][0]; print(c,'arms day 1',sorted(D[0][1],key=str),'day 2',sorted(D[1][1],key=str)); A=[]
    for _,o in D:
        k=[q for q in o if q[1]==0]
        z=np.mean([o[q] for q in k],0); an=np.degrees(np.angle(z)); mid=np.degrees(np.angle(np.median(z.real)+1j*np.median(z.imag))); A.append((wr(an-mid),abs(z),an,mid))
    T[c]=(S,A,G[c]); print('  middle start: day 1 %.0f size %.2f | day 2 %.0f size %.2f'%(A[0][3],np.median(A[0][1]),A[1][3],np.median(A[1][1])))
    for i in np.argsort(-abs(G[c][1])/G[c][2])[:5]: print('   q%d off %+.0f | start day 1 %+.0f size %.2f, day 2 %+.0f size %.2f'%(S[i],G[c][1][i],A[0][2][i],A[0][1][i],A[1][2][i],A[1][1][i]))
for deg,sz in ((20,.8),(10,.85),(30,.7)):
    n=[0,0,0,0]
    for c,(S,A,(land,_,_)) in T.items():
        off=np.zeros(len(S),bool)
        for d,a,_,_ in A: off|=(abs(d)>deg)|(a<sz)
        n[0]+=(land&~off).sum(); n[1]+=(~off).sum(); n[2]+=(land&off).sum(); n[3]+=off.sum()
    print('cut %d deg, %.2f: started right %d of %d land, started off %d of %d land'%(deg,sz,*n))
