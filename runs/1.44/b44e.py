# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
None
import json,glob,os,numpy as np
for F in('excitation_kingston','deciding_runs'):
    A=os.path.expanduser('~/repo/arxiv_one_readout/%s/'%F); r=json.load(open(A+'job_excitation_ibm_kingston.json')); S=r['info']['S']; m=len(S); j=S.index(147)
    z=np.load(sorted(glob.glob(A+'raw_excitation*kingston*.npz'))[0])
    def pm(a): return np.where(np.unpackbits(np.asarray(a,np.uint8),axis=1)[:,::-1][:,:m]==1,-1.,1.)[:,j]
    def arrow(mode,N,cs):
        v=[]
        for s in('XX','YY'): v.append(np.concatenate([pm(z[f'fin_{i}']) for i,k in enumerate(r['meta']) if (k['mode'],k['N'],k['setting'])==(mode,N,s) and k['copy'] in cs]).mean())
        return np.hypot(*v)
    for st in '01':
        for N in(4,8):
            L=[(arrow('M'+st,N,c),arrow('D'+st,N,c)) for c in((0,),(1,),(0,1))]
            print(f'{F}: kingston q147, sent {r["submitted"][:16]}, pulsed qubits started in {st}, {N} pulses over an equal wait: '+', '.join('%s %.2f (wait signal %.2f)'%(n,a/b,b) for n,(a,b) in zip(('copy 0','copy 1','both'),L)))
