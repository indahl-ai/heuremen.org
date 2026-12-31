# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
from second_reader import *
H=os.path.expanduser('~/repo/')
RUNS=(('1.30, 31 October 2026',H+'the_show/runs/2026-10-31-keystone/',('kingston','marrakesh'),10),('1.31, 17 November 2026',H+'yo_school/research/kick_today/code/',('fez','kingston','marrakesh'),27))
g=np.random.default_rng(30); med=np.median
def back(left,full):
    f=lambda i:100*(1-med(abs(left[i]))/med(abs(full[i]))); n=len(full); return (f(np.arange(n)),)+tuple(np.percentile([f(g.integers(0,n,n)) for _ in range(4000)],[2.5,97.5]))
for lab,d,cs,days in RUNS:
    for c in cs:
        if not os.path.exists(d+'raw_keystone_ibm_%s_A.npz'%c): print('\n%s, %s: raw file not here'%(lab,c)); [g.integers(0,n,n) for _ in 'ab' for n in (117,48) for _ in range(4000)]; continue
        j=json.load(open(d+'job_keystone_ibm_%s.json'%c)); S=j['S']; n=2*len(j['pairs']); s={}; p={}
        for cp in 'AB':
            z=np.load(d+'raw_keystone_ibm_%s_%s.npz'%(c,cp))
            for i,(kind,arm,st) in enumerate(j['keys']):
                if 'fin_%d'%i not in z.files: continue
                if kind=='S' and st in 'XY': s.setdefault((arm,st),[]).append(1-2.*bits(z['fin_%d'%i],len(S)))
                if kind=='P': b=1-2.*bits(z['fin_%d'%i],n); p.setdefault((arm,st),[]).append(b[:,0::2]*b[:,1::2])
        shots=sum(len(x) for x in s['D','X']); s={k:np.concatenate(v).mean(0) for k,v in s.items()}; p={k:np.concatenate(v).mean(0) for k,v in p.items()}
        one=lambda a:s[a,'X']+1j*s[a,'Y']; two=lambda a:((p[a,'XX']-p[a,'YY'])+1j*(p[a,'XY']+p[a,'YX']))/2; ang=lambda x,y:np.degrees(np.angle(x*np.conj(y)))
        err=np.degrees(np.hypot(1/np.maximum(abs(one('D')),1e-3),1/np.maximum(abs(one('M')),1e-3))/np.sqrt(shots)); full=ang(one('M'),one('D')); pf=ang(two('M'),two('D')); print('\n%s, %s. Eight pulses on %d single qubits, four on %d pairs'%(lab,c,len(S),n//2))
        for nm,a in (('table from minutes before','MF'),('table %d days old'%days,'MC')):
            left=ang(one(a),one('D')); print('  %-26s single qubits, shift taken back %.0f%% (%.0f to %.0f) | pairs %.0f%% (%.0f to %.0f) | middle left over, signed, %.2f degrees a pulse | most left over: %s'%((nm,)+back(left,full)+back(ang(two(a),two('D')),pf)+(med(left)/8,', '.join('q%d %.0f of %.0f, error %.0f'%(S[i],left[i],full[i],err[i]) for i in np.argsort(-abs(left))[:4]))))
        if c=='marrakesh': i=list(S).index(113); print('  q113: signal %.2f after the wait, %.2f after the pulses, where 1 is full'%(abs(one('D'))[i],abs(one('M'))[i]))
