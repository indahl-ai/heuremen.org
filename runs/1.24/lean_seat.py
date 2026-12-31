# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
"""Finding 1.24, second count: does the count of 351 hang on how the first day's readout is corrected? Written 30 December 2026, after seeing the data. My own reading, no code shared with turns.py.
Each qubit's 0/1 mix-up (a = chance a 0 reads 1, b = chance a 1 reads 0) comes off the averages: v -> (v-(b-a))/(1-a-b). Turn per pulse: the slope that best fits runs of 2, 4 and 8 pulses."""
import os,json,itertools,numpy as np
H=os.path.expanduser('~/'); D1=H+'repo/heuremen.org/experiments/2026-10-21-control-run/'; D2=H+'repo/arxiv_one_readout/flipcheck_run2/'; wrap=lambda x:(x+180)%360-180
CH=('fez','kingston','marrakesh')
def ibm(c,S,when=''):
    q=json.load(open(D1+'backend_properties_ibm_%s.json'%c))['qubits']; g=lambda i,n:next(x['value'] for x in q[i] if x['name']==n)
    return np.array([g(i,'prob_meas1_prep0') for i in S]),np.array([g(i,'prob_meas0_prep1') for i in S])
def day1(c):
    J=json.load(open(D1+'job_ibm_%s.json'%c)); z=np.load(D1+'raw_ibm_%s.npz'%c); S=J['S']; o={}
    for md,N,st in itertools.product('MD',(2,4,8),('XX','YY')):
        a=np.concatenate([z['fin_%d'%i] for i,m in enumerate(J['meta']) if m['arm']=='S' and m.get('mode')==md and m.get('N')==N and m.get('setting')==st])
        o[md,N,st]=(1-2*np.unpackbits(a[:,::-1],axis=1,bitorder='little')[:,:len(S)].astype(float).mean(0),len(a))
    return S,o,J
def day2(c):
    J=json.load(open(D2+'flipjob_ibm_%s.json'%c)); z=np.load(D2+'flipraw_ibm_%s.npz'%c); S=J['S']; M=J['meta']
    cal=[np.concatenate([z['c_%d'%i] for i,m in enumerate(M) if m['arm']=='CAL' and m['state']==s])[:,S] for s in '01']; m0,m1=[x.mean(0) for x in cal]; mid=(m0+m1)/2; ax=(m1-m0).conj(); hit=lambda x:((x-mid)*ax).real>0
    a,b=hit(cal[0]).mean(0),1-hit(cal[1]).mean(0); o={}
    for md,N,st in itertools.product('MD',(4,8),('XX','YY')):
        x=np.concatenate([z['fin_%d'%i] for i,m in enumerate(M) if m['arm']=='S' and m.get('mode')==md and m.get('N')==N and m.get('setting')==st]); x=x if x.shape[1]==len(S) else x[:,S]; o[md,N,st]=(1-2*hit(x).mean(0),len(x))
    return S,o,(a,b),J
def arrow(o,Ns,ab):
    a,b=ab if ab is not None else (0,0); f=1-a-b; Z={}; s={}
    for md in 'MD':
        for N in Ns: Z[md,N]=sum(u*(o[md,N,st][0]-(b-a))/f for u,st in((1,'XX'),(1j,'YY'))); s[md,N]=1/np.sqrt(o[md,N,'YY'][1])/f
    r={N:Z['M',N]/Z['D',N] for N in Ns}; e={N:np.degrees(np.hypot(s['M',N]/abs(Z['M',N]),s['D',N]/abs(Z['D',N]))) for N in Ns}; return r,e
G=np.arange(-90,90,.01); raw={c:(day1(c),day2(c)) for c in CH}; base={}
def count(first,second):
    out={}
    for c in CH:
        (S,o1,J1),(S2,o2,cal,J2)=raw[c]; assert list(S)==list(S2); ab={'none':None,'ibm':ibm(c,S),'cal':cal}
        r,e=arrow(o1,(2,4,8),ab[first]); w={N:1/(e[N]**2+4) for N in r}; k=np.array([G[np.argmin(sum(w[N][i]*wrap(np.degrees(np.angle(r[N][i]))-N*G)**2 for N in r))] for i in range(len(S))]); ek=1/np.sqrt(sum(N*N*w[N] for N in r))
        R,E=arrow(o2,(8,),ab[second]); t=np.degrees(np.angle(R[8])); E=np.hypot(E[8],8*ek); d=wrap(t-8*k); out[c]=dict(S=S,d=d,e=E,land=abs(d)<2*E,dark=abs(t)<2*E,k=k,t=t)
    return out
if __name__=='__main__':
    print(__doc__)
    for f,s in(('none','cal'),('ibm','cal'),('cal','cal'),('none','none')):
        o=count(f,s); base=base or o; L=sum(x['land'].sum() for x in o.values()); n=sum(len(x['S']) for x in o.values())
        big=[(x['land'][i],x['dark'][i]) for x in o.values() for i in range(len(x['S'])) if abs(8*x['k'][i])>30]
        print('first day %-4s second day %-4s | land %d of %d | if the pulse did nothing %d | misses %s | called over 30 degrees: %d of %d land, %d if nothing'%(f,s,L,n,sum(x['dark'].sum() for x in o.values()),', '.join('%s %d'%(c,(~o[c]['land']).sum()) for c in CH),sum(a for a,_ in big),len(big),sum(b for _,b in big)))
        for c in CH:
            a,b=base[c],o[c]; g=lambda m:' '.join('q%d (off %.0f, 2 errors %.0f; was %.0f, %.0f)'%(a['S'][i],b['d'][i],2*b['e'][i],a['d'][i],2*a['e'][i]) for i in np.flatnonzero(m)) or 'none'
            if o is not base: print('   %s now lands: %s\n   %s now misses: %s'%(c,g(~a['land']&b['land']),c,g(a['land']&~b['land'])))
    print('\nwhen IBM measured the readout it lists, against when each first-day job ran')
    for c in CH:
        J=raw[c][0][2]; p=json.load(open(D1+'backend_properties_ibm_%s.json'%c)); print('  ',c,J.get('job_id'),{k:J[k] for k in J if re.search('time|date|creat',k)} if (re:=__import__('re')) else '','| record',p.get('last_update_date'),'| readout entries',sorted({x['date'][:16] for q in p['qubits'] for x in q if x['name']=='prob_meas1_prep0'})[:3])
