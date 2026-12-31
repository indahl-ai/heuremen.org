# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
"""Finding 1.24: how much does it matter that the first day isn't corrected for uneven readout? Written 30 December 2026, after seeing the data.
Same turns.py, all 351 neighbors, run four ways. First day: as posted (no correction); IBM's record saved with that job; the second day's own calibration shots.
Second day: corrected (as posted) or not."""
import os,sys,io,json,contextlib,numpy as np
P=os.path.expanduser('~/work/check_m/last_ride/h03/turns.py'); s=open(P).read()
E=os.path.expanduser('~/repo/heuremen.org/experiments/2026-10-21-control-run/')
def ibm(c,S):
    q=json.load(open(E+f'backend_properties_ibm_{c}.json'))['qubits']; g=lambda i,n:[x['value'] for x in q[i] if x['name']==n][0]
    return 1-np.array([g(i,'prob_meas1_prep0') for i in S]),1-np.array([g(i,'prob_meas0_prep1') for i in S])
def day2(c,S):
    B=os.path.join(os.path.dirname(P),'data/flipcheck_run2/'); J=json.load(open(B+f'flipjob_ibm_{c}.json')); z=np.load(B+f'flipraw_ibm_{c}.npz')
    C=[np.concatenate([z['c_%d'%i] for i,m in enumerate(J['meta']) if m['arm']=='CAL' and m['state']==t])[:,S] for t in '01']; m0,m1=C[0].mean(0),C[1].mean(0); u=m1-m0
    one=lambda x:np.real((x-m0)*np.conj(u))/abs(u)**2>.5; return 1-one(C[0]).mean(0),one(C[1]).mean(0)
line="                if iq: v=[(x-(1-p0-p1))/(p1-p0) for x in v]\n"; assert s.count(line)==1
new="                if iq and CORR2: v=[(x-(1-p0-p1))/(p1-p0) for x in v]\n                if not iq and FIRST: a0,a1=FIRST(c,S); v=[(x-(a0-a1))/(a0+a1-1) for x in v]\n"
row="    for a,b_ in x.items(): tot"; assert s.count(row)==1
s=s.replace(line,new).replace(row,"    ROW[c]=(list(S),d.copy(),e.copy(),land.copy(),k.copy())\n"+row)
v1="V[md,N]=1/np.sqrt(n)/((p1-p0) if iq else 1)"; assert s.count(v1)==1
s=s.replace(v1,"V[md,N]=1/np.sqrt(n)/((p1-p0) if iq and CORR2 else (a0+a1-1) if not iq and FIRST else 1)")
R={}
print(__doc__)
for nm,f,c2 in(('as posted',None,1),('first day by IBM record',ibm,1),('first day by second-day calibration',day2,1),('neither day corrected',None,0)):
    ROW={}; g={'__name__':'x','__file__':P,'FIRST':f,'CORR2':c2,'ROW':ROW}; sys.argv=[P,'all']; b=io.StringIO()
    with contextlib.redirect_stdout(b): exec(compile(s,P,'exec'),g)
    R[nm]=ROW; t=g['tot']; D=np.concatenate([r[1] for r in ROW.values()])
    print('%-38s land %d of %d | nothing %d | shuffled %d | undo %d | middle miss %.2f, rms %.1f | misses fez %d, kingston %d, marrakesh %d'%(nm,t['land'],t['used'],t['nolight'],t['shuffled'],t['back'],np.median(abs(D)),np.sqrt((D**2).mean()),*[int((~ROW[c][3]).sum()) for c in ROW]))
a=R['as posted']
for nm in list(R)[1:]:
    b=R[nm]; print('\n'+nm+', against as posted, by name')
    for c in a:
        S=a[c][0]; x,y=a[c][3],b[c][3]; dk=8*(b[c][4]-a[c][4])
        print('  %s: miss to land %s | land to miss %s | the call for eight pulses moves: middle %.2f degrees, 95 of 100 under %.1f, most %.1f'%(c,['q%d'%S[i] for i in np.flatnonzero(~x&y)],['q%d'%S[i] for i in np.flatnonzero(x&~y)],np.median(abs(dk)),np.percentile(abs(dk),95),abs(dk).max()))
