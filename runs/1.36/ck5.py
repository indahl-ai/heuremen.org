# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
import sys,json,numpy as np,warnings,types
warnings.filterwarnings('ignore')
KD='~/repo/the_show/runs/2026-10-31-keystone/'; sys.path.insert(0,KD)
q=types.ModuleType('qiskit'); q.QuantumCircuit=object; q.ClassicalRegister=object; sys.modules['qiskit']=q
sc=types.ModuleType('scipy'); so=types.ModuleType('scipy.optimize'); so.least_squares=None; sc.optimize=so; sys.modules['scipy']=sc; sys.modules['scipy.optimize']=so
import keystone as K
def bt(x,sd):
    g=np.random.default_rng(sd); x=np.asarray(x); x=x[np.isfinite(x)]; return np.percentile(np.median(g.choice(x,(2000,len(x))),axis=1),[2.5,97.5])
for chip in ('ibm_kingston','ibm_marrakesh'):
    job=json.load(open(KD+'job_keystone_%s.json'%chip)); keys=[tuple(k) for k in job['keys']]; pairs=[tuple(p) for p in job['pairs']]
    Z={l:np.load(KD+'raw_keystone_%s_%s.npz'%(chip,l)) for l in 'AB'}
    def Zc(labs): return {(a,st):[Z[l]['fin_%d'%keys.index(('P',a,st))] for l in labs] for a in K.ARMS for st in K.SET_P}
    R=K.read_P(Zc('AB'),pairs,None)
    print(chip,'pairs',len(pairs))
    for a in K.ARMS: print('  %-3s median concurrence %.3f  fbell %.3f'%(a,np.median(R[a]['conc']),np.median(R[a]['fbell'])))
    for a,n in (('M','D'),('MC','D'),('MF','D'),('ME','DE')):
        dc=R[a]['conc']-R[n]['conc']; df=R[a]['fbell']-R[n]['fbell']
        dp=np.degrees(np.angle(np.exp(1j*(R[a]['phi']-R[n]['phi']))))/K.N_P
        print('  %-3s-%-3s conc %+.3f s1[%+.3f,%+.3f] s2[%+.3f,%+.3f] | fbell %+.3f [%+.3f,%+.3f] | pair phase %+.2f deg/readout [%+.2f,%+.2f]'%(a,n,np.median(dc),*bt(dc,1),*bt(dc,2),np.median(df),*bt(df,1),np.median(dp),*bt(dp,1)))
