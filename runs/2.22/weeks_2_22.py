# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
"""Finding 2.22: does each kingston neighbor's turn on 21 October say where it lands on 20 later days? All 117 neighbors, written new on 2 January 2027 after seeing the data, because the script that printed the page's 102 of 108 isn't among the run files.
Called: the angle after eight pulses on 21 October (control run), light less an equal wait. Landed: the same angle on each day. Both are on the whole circle, so no rate is divided out and no circle can be lost. Miss: the middle size of the daily gaps.
Cuts of build.py line 13, which made 110: starting signal .7, separation 3, wait signal after eight pulses .15. The page then asked for a daily signal over .25, which made 108."""
from allcounts import *
import re,glob
H=os.path.expanduser('~/repo/'); s=open(H+'heuremen.org/runs/2.22/score3_lamp.py').read(); F=[x for x in re.findall(r'day_\d+_\d+_ibm_kingston',s.split('FIRES')[1])]; F=sorted(set(F)); S,C=control('kingston'); call,ec=angle(C,8)
def day(d):
    f=H+'the_show/runs/2026-10-31-darkwave-clock/'+d; J=json.load(open(f+'/job_clock.json')); assert list(J['S'])==list(S); K=[tuple(k) for k in J['keys']]; z=[np.load(f+'/raw_%s.npz'%x) for x in 'AB']
    def v(a):
        r=[]
        for h in 'XY': b=np.concatenate([np.unpackbits(x['fin_%d'%K.index((a,h))],axis=1)[:,::-1][:,:len(S)] for x in z]); r.append((1-2.*b).mean(0))
        return r[0]+1j*r[1],len(b)
    return {(a,8):v(a) for a in 'DM'},[8]
V=[day(d) for d in F]; K=V[0][1]; print(__doc__); print(len(F),'days, pulse counts',K); N=max(k for k in K if k<=8); call,ec=angle(C,N)
X=[angle(v,N)[0] for v,_ in V]; same=[np.median(abs(wrap(x-call))) for x in X]; flip=[np.median(abs(wrap(-x-call))) for x in X]; sg=-1 if np.median(flip)<np.median(same) else 1
E_=wrap(sg*np.array(X)-call); miss=np.median(abs(E_),0); sig=np.median([np.minimum(abs(v['M',N][0]),abs(v['D',N][0])) for v,_ in V],0); mid=np.degrees(np.angle(np.exp(1j*np.radians(E_)).mean(0))); start=abs(C['D',0][0]); wait=abs(C['D',8][0])
import importlib.util; sep=None
J=json.load(open(A+'control_run/iqjob_ibm_kingston.json')); z=np.load(A+'control_run/iqraw_ibm_kingston.npz'); sq=lambda x:x.reshape(x.shape[0],-1); cal={'0':[],'1':[]}
for i,m in enumerate(J['meta']):
    if m['arm']=='CAL': cal[str(m['state'])].append(sq(z[[k for k in z.files if k.endswith('_%d'%i) and not k.startswith('m')][0]]))
c0,c1=[np.concatenate(cal[s]) for s in '01']; m0=c0.mean(0); sep=(abs(c1.mean(0)-m0)/np.sqrt((abs(c0-m0)**2).mean(0)/2))[np.array(S)]
print('pulses compared',N,'| all 117: within 5 degrees',int((miss<=5).sum()),'| over 5',int((miss>5).sum()),'over 10',int((miss>10).sum()),'over 20',int((miss>20).sum()),'| middle miss %.2f | if the pulse did nothing %.1f'%(np.median(miss),np.median(abs(call))))
cut={'starting signal under .7':start<=.7,'separation under 3':sep<=3,'wait signal under .15':wait<=.15}; o=np.any(list(cut.values()),0); print('cut before the page\'s count: %d ->'%o.sum(),{k:[S[i] for i in np.where(v)[0]] for k,v in cut.items()}); lo=(~o)&(sig<=.25); print('then daily signal under .25:',[S[i] for i in np.where(lo)[0]]); keep=~o&~lo; print('kept %d: within 5 degrees %d'%(keep.sum(),(miss[keep]<=5).sum()))
for i in np.argsort(-miss):
    if miss[i]>5 or not keep[i]: print('  q%-4d called %7.1f miss %5.1f middle gap %+6.1f daily gaps %s | signal %.2f sep %.1f start %.2f%s'%(S[i],call[i],miss[i],mid[i],E_[:,i].round(0).astype(int).tolist(),sig[i],sep[i],start[i],'' if keep[i] else '  LEFT OUT BEFORE'))

acc={}
for i,m in enumerate(J['meta']):
    if m['arm']!='S': continue
    x=sq(z['fin_%d'%i]); d=c1.mean(0)-m0; qn=np.array(S); b=np.where(((x-m0[qn])*np.conj(d[qn])).real/abs(d[qn])**2>.5,-1.,1.); o=acc.setdefault((m['mode'],m['N'],m['setting'][0]),[0,0]); o[0]=o[0]+b.sum(0); o[1]+=len(b)
I={(a,n):(acc[a,n,'X'][0]/acc[a,n,'X'][1]+1j*acc[a,n,'Y'][0]/acc[a,n,'Y'][1],acc[a,n,'X'][1]) for a,n,h in acc if h=='X'}
st2=abs(I['D',0][0]); wt2=abs(I['D',8][0]); o2=(st2<=.7)|(sep<=3)|(wt2<=.15); print('\nTHE OTHER JOB THAT DAY. cut by build.py: %d, %s'%(o2.sum(),[(S[i],'start %.2f'%st2[i],'sep %.1f'%sep[i],'wait signal %.2f'%wt2[i]) for i in np.where(o2)[0]]))
CALL={'control job, eight pulses':call,'control job, 2 4 8 fitted':wrap(8*fit({n:angle(C,n) for n in(2,4,8)})[0]),'other job, eight pulses':angle(I,8)[0],'other job, 2 4 8 fitted':wrap(8*fit({n:angle(I,n) for n in(2,4,8)})[0])}
Y=sg*np.array(X); M={}
for k,c in CALL.items():
    g=wrap(Y-c); a=np.median(abs(g),0); M[k]=(a,g); kp=~o2; print('  %-26s all 117: within 5 %d, over 5 %d, over 10 %d, over 20 %d | build.py\'s %d: within 5 %d, over 10 %d | middle miss %.2f'%(k,(a<=5).sum(),(a>5).sum(),(a>10).sum(),(a>20).sum(),kp.sum(),(a[kp]<=5).sum(),(a[kp]>10).sum(),np.median(a)))
sd=np.array([np.degrees(np.sqrt(-2*np.log(max(abs(np.exp(1j*np.radians(Y[:,i])).mean()),1e-9)))) for i in range(len(S))]); w0=max(M.values(),key=lambda v:0)[0]
print('BY NAME, over 5 in any call; daily spread is how far apart the 20 days are from each other')
for i in sorted(range(len(S)),key=lambda i:-min(v[0][i] for v in M.values())):
    if max(v[0][i] for v in M.values())>5: print('  q%-4d miss %s | daily spread %.0f signal %.2f sep %.1f%s'%(S[i],[round(float(v[0][i]),1) for v in M.values()],sd[i],sig[i],sep[i],'  cut by build.py' if o2[i] else ''))
print('\nTWO JOBS ON 21 OCTOBER, 19:01 and 21:11 EDT, angle after eight pulses, light less wait. Everyone whose two angles differ by more than 5 errors; then where the 20 later days sit')
a1,e1=angle(C,8); a2,e2=angle(I,8); d=wrap(a2-a1); ed=np.hypot(e1,e2); day=np.degrees(np.angle(np.exp(1j*np.radians(Y)).mean(0))); print('  middle size of the gap, all 117: %.1f; over 5 errors: %d'%(np.median(abs(d)),(abs(d)>5*ed).sum()))
for i in np.argsort(-abs(d/ed)):
    if abs(d[i])>5*ed[i]: print('  q%-4d first %.1f second %.1f gap %+.1f error %.1f | 20 days %.1f, spread %.0f | light %.1f to %.1f, wait alone %.1f to %.1f'%(S[i],a1[i],a2[i],d[i],ed[i],day[i],sd[i],*[np.degrees(np.angle(H['M',8][0][i])) for H in(C,I)],*[np.degrees(np.angle(H['D',8][0][i])) for H in(C,I)]))
