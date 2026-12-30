# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
None
import json,os,sys,numpy as np
H=os.path.expanduser('~/repo/'); sys.path.insert(0,H+'lib'); import ibm_records as IR
R=H+'parallax/out/qubit_fifth_run/data/reads/'; W=json.load(open(R+'witness_run.json'))[0]; RO=json.load(open(R+'witness_roles.json')); wof={int(k):v for k,v in RO['witness_of'].items()}; far=RO['far']; EM=set(RO['emitters'])
g=np.random.default_rng(33); wr=lambda x:(np.asarray(x)+180)%360-180
D=H+'parallax/out/qubit_fifth_run/data/fire/ibm_pittsburgh/'; m=json.load(open(D+'run81_meta.json')); z=np.load(D+'run81_results.npz'); L=lambda k:np.asarray(z[k+'__L1']).astype(complex)
m0=L('F0').mean(0); d=L('F1').mean(0)-m0; al=lambda x:(np.real((x-m0)*np.conj(d))/abs(d)**2).mean(0); hand=[(2*al(L(f'A{a}|X'))-1)-1j*(2*al(L(f'A{a}|Y'))-1) for a in range(4)]
sep=abs(d)/np.sqrt((abs(L('F0')-m0)**2).mean(0)/2); T=np.array([np.degrees(np.angle(hand[a]/hand[0])) for a in (1,2,3)]); st=np.array([T[0],wr(T[1]-T[0]),wr(T[2]-T[1])])
def rep(nm,ix):
    ix=np.array(ix); s=st[:,ix]; b=g.integers(0,len(ix),(4000,len(ix))); q=lambda v:'%+.1f [%+.1f, %+.1f]'%(np.median(v),*np.percentile(np.median(v[b],1),[2.5,97.5]))
    sg=np.sign(T[1][ix]); print(f'{nm}: n {len(ix)} | page way, sign from the 40 us turn:',' '.join(q(s[k]*sg) for k in range(3)))
    print('     sign from the OTHER stretch: first by second',q(s[0]*np.sign(s[1])),'second by first',q(s[1]*np.sign(s[0])),'third by first',q(s[2]*np.sign(s[0])),'| same way in all three',int((abs(np.sign(s).sum(0))==3).sum()),'of',len(ix))
good=[w for w in wof if abs(hand[0][w])>.15 and sep[w]>3]; fg=[w for w in far if abs(hand[0][w])>.15 and sep[w]>3]
rep('wired, readable',good); rep('wired, every one',list(wof)); rep('wired to none, readable',fg); rep('wired to none, every one',far)
print('not in the 65:',{w:(round(float(abs(hand[0][w])),2),round(float(sep[w]),1)) for w in wof if w not in good})
fs=IR.files('ibm_pittsburgh'); t0=m['start_time']; s0=t0[:10].replace('-','')+t0[11:13]+t0[14:16]; f=[x for x in fs if IR._stamp(x)<=s0] or fs[:1]; P=IR.load(f[-1]); em={}
for x in P['gates']:
    if len(x['qubits'])==2: a,b=x['qubits']; em[f'{a}{b}']=em[f'{b}{a}']=tuple(sorted((a,b)))
zz={em[x['name'][3:]]:x['value']*1e3 for x in P['general'] if x['name'].startswith('zz_') and x['name'][3:] in em}; print('IBM record',IR._stamp(f[-1]),'run',s0,'couplers',len(zz),'unit read as GHz -> cycles per us')
for nm,ix in(('readable',good),('every one',list(wof))):
    pr=[];ob=[]
    for w in ix:
        v=[zz[tuple(sorted((w,e)))] for e in EM if tuple(sorted((w,e))) in zz]
        if v: pr.append([360*sum(v)*t for t in(20,40,60)]); ob.append(T[:,w])
    pr=np.array(pr);ob=np.array(ob); A=lambda x:np.degrees(np.angle(np.exp(1j*np.radians(x))))
    print(f'  {nm} {len(pr)}: IBM middle size at 20/40/60 us',np.round(np.median(abs(pr),0),1),'seen',np.round(np.median(abs(ob),0),1)); s=np.sign(np.median(np.sign(pr[:,0]*ob[:,0]))) or 1
    for k in range(3): r=np.median(abs(A(ob[:,k]-s*pr[:,k]))); tr=[np.median(abs(A(ob[:,k]-s*pr[g.permutation(len(pr)),k]))) for _ in range(2000)]; print(f'     at {20*(k+1)} us: left over after IBM number, middle {r:.1f} deg; IBM numbers dealt to other neighbors {np.median(tr):.1f} [{np.percentile(tr,2.5):.1f}, {np.percentile(tr,97.5):.1f}]; same way {int((ob[:,k]*s*A(pr[:,k])>0).sum())} of {len(pr)}')
