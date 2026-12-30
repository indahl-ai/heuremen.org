# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.


import json,os,sys,numpy as np
CODE=os.path.expanduser('~/repo/parallax/darkwave_disco/for_indahl_ai/data/code_20261004'); sys.path.insert(0,CODE); os.chdir(CODE)
import rigetti_look_triangle as L, rigetti_triangle_c as C
QS=L.QS; idx={q:i for i,q in enumerate(QS)}; CL=[idx[q] for q in C.CL]
LINK={k:[idx[q] for q in C.CL if C.D[q] and min(C.D[q],3)==k] for k in (1,2,3)}
raw={tuple(json.loads(k)):v for k,v in np.load(os.path.join(L.RT.OUT,'triF.npz')).items()}
def H(s,w):
    xs=[raw[k] for k in raw if k[0]==s and k[1]==w and k[2]=='X']; ys=[raw[k] for k in raw if k[0]==s and k[1]==w and k[2]=='Y']
    px=np.concatenate(xs).mean(0); py=np.concatenate(ys).mean(0); return (1-2*px)-1j*(1-2*py)
rng=np.random.default_rng(20261220)
print('window us | held |1> over rest: all clocks [95%] / 1 link / 2 link / 3+ | held |2> over rest: all [95%] / 1 / 2 / 3+')
for w in [0.25,0.5,1,2,4,6]:
    h0=np.abs(H('zero',w)); out=[]
    for s in ('one','two'):
        r=np.abs(H(s,w))/h0; ok=h0>0.15
        v=r[CL][ok[CL]]; b=[np.median(rng.choice(v,len(v))) for _ in range(5000)]; lo,hi=np.percentile(b,[2.5,97.5])
        lk=' / '.join('%.3f'%np.median(r[LINK[k]][ok[LINK[k]]]) for k in (1,2,3))
        out.append('%.3f [%.3f,%.3f] / %s'%(np.median(v),lo,hi,lk))
    print('%5.2f    | %s | %s'%(w,out[0],out[1]))
