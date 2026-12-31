# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
"""Inside a lit patch, does the turn follow the readout tones? Defined after the data, 30 December 2026. Every qubit in.
Tones are in tones.json: fez and marrakesh from IBM's published settings of January 2025, Cepheus from Braket's records of 7 to 23 December 2026. Kingston's are not published, so it is read with fez's, an assumption.
Closeness in tone = the sum over the pulsed qubits of the same patch of 1 over the tone gap squared. Closeness in place = the same with distance on the plan."""
import os,json,collections,numpy as np
from near_light import *
H=os.path.dirname(os.path.abspath(__file__)); F={}
for c,v in json.load(open(H+'/tones.json')).items():
    if c!='what':
        for q,r in v.items(): F[c,int(q)]=1000*r
for q in range(156): F['kingston',q]=F['fez',q]
def rank(v): u,i,c=np.unique(v,return_inverse=True,return_counts=True); return (np.cumsum(c)-(c-1)/2)[i]
def match(a,b,hold=None):
    a,b=rank(a),rank(b); X=np.column_stack([np.ones(len(a))]+([rank(hold)] if hold is not None else [])); f=lambda v:v-X@np.linalg.lstsq(X,v,rcond=None)[0]; a,b=f(a),f(b); return float(a@b/np.sqrt((a@a)*(b@b)))
if __name__=='__main__':
    print(__doc__); X=[]
    for c,l,lit,T in base:
        c=c.replace('ibm_','')
        for q,(t,e) in T.items():
            p=patch(q)
            if p is None or q in lit: continue
            S=[k for k in lit if patch(k)==p]
            if S: X.append(dict(c=c,q=q,day='22 Oct' if l.startswith('reach') else '21 Oct',size=abs(t),loud=bool(loud(t,e)),tone=sum(1/(F[c,q]-F[c,k])**2 for k in S),near=sum(1/DD[q,k]**2 for k in S),gap=min(abs(F[c,q]-F[c,k]) for k in S)))
    of=lambda V:'%d of %d'%(sum(r['loud'] for r in V),len(V))
    print('\nreadings with their own patch lit: turned',of(X)); print('a pulsed qubit of the patch within 100 MHz: turned',of([r for r in X if r['gap']<100]),'| all further off:',of([r for r in X if r['gap']>=100]))
    print('\nrank match with the size of the turn')
    for c in('fez','marrakesh','kingston'):
        for d in('21 Oct','22 Oct'): Y=[r for r in X if r['c']==c and r['day']==d]; s,t,n=(np.array([r[k] for r in Y]) for k in('size','tone','near')); qs=sorted({r['q'] for r in Y}); at={q:[i for i,r in enumerate(Y) if r['q']==q] for q in qs}; dr=lambda g:[k for q in g.choice(qs,len(qs)) for k in at[q]]; R2=[v for sd in(1,2) for g in [np.random.default_rng(sd)] for v in np.percentile([match(s[j],t[j]) for j in (dr(g) for _ in range(1000))],[2.5,97.5])]; print('   %-9s %s, %3d readings: tone %.2f, place %.2f | tone with place held %.2f, place with tone held %.2f | tone, 95%% range from redrawing qubits, 1,000 draws, seeds 1 and 2: %.2f to %.2f, %.2f to %.2f'%(c,d,len(Y),match(s,t),match(s,n),match(s,t,n),match(s,n,t),*R2))
    print('\nRIGETTI CEPHEUS, 4 October 2026, seven qubits pulsed together, 1 to 6 pulses, 1,500 shots, tone on against the same slot with the tone off'); QS=sorted(q for c,q in F if c=='cepheus'); lit=[7,22,27,57,62,72,104]; L=[q for q in QS if q not in lit]; col=[QS.index(q) for q in L]
    z=np.load(os.path.expanduser('~/repo/parallax/darkwave_disco/pack/data/rigetti_20261004/lookTri2.npz')); m={tuple(json.loads(k)):z[k].mean(0)[col] for k in z.files}; K=np.array([1,2,3,4,6]); th=np.arange(-180,180,.5)
    h=lambda a:np.array([(1-2*m['look',a,int(k),'X'])-1j*(1-2*m['look',a,int(k),'Y']) for k in K]); st=np.array([[abs(q//9-e//9)+abs(q%9-e%9) for e in lit] for q in L]); far=st.min(1); G=np.array([[abs(F['cepheus',q]-F['cepheus',e]) for e in lit] for q in L]); near=np.where(st==far[:,None],G,1e9).min(1); off=h(0.)
    print('   neighbors',len(L),'| match of tone gap with distance: %.2f'%match(near,far))
    for a in(.03,.045,.06): turn=np.abs(th[np.abs(np.exp(-1j*np.radians(np.outer(th,K)))@(h(a)*np.conj(off))).argmax(0)]); r=[np.random.default_rng(s) for s in(1,2)]; print('   pulse strength %.3f: size of the turn against closeness in tone to the nearest pulsed qubit, distance held: %+.2f | 95%% range from redrawing neighbors, 1,000 draws, seeds 1 and 2: %+.2f to %+.2f, %+.2f to %+.2f'%(a,match(turn,-near,far),*[v for g in r for v in np.percentile([match(turn[j],-near[j],far[j]) for j in (g.integers(0,len(L),len(L)) for _ in range(1000))],[2.5,97.5])]))
