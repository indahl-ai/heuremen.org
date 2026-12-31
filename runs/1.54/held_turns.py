# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import json,os
import numpy as np
z=np.load(os.path.expanduser('~/repo/parallax/darkwave_disco/pack/data/rigetti_20261004/triF.npz')); Z={tuple(json.loads(k)):z[k] for k in z.files}
QS=[0, 1, 2, 3, 4, 5, 6, 7, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26, 27, 28, 29, 30, 31, 32, 33, 34, 35, 36, 37, 38, 39, 40, 41, 42, 43, 44, 45, 46, 47, 48, 49, 50, 51, 52, 53, 54, 55, 56, 57, 58, 59, 60, 61, 62, 63, 64, 65, 66, 67, 68, 69, 70, 71, 72, 73, 74, 75, 76, 77, 78, 79, 80, 81, 82, 83, 84, 85, 86, 87, 88, 89, 90, 91, 92, 93, 94, 95, 96, 97, 98, 99, 100, 101, 102, 103, 104, 105, 106, 107]
PAIRS=[[13, 22], [18, 27], [21, 22], [23, 22], [28, 27], [31, 22], [36, 27], [48, 57], [53, 62], [56, 57], [58, 57], [61, 62], [63, 72], [66, 57], [71, 62], [73, 72], [81, 72], [95, 104], [103, 104], [105, 104]]
W=np.array([.25,.5,1,2]); G=np.radians(np.arange(-90,90.05,.1)); al=[0,1,2]
def arrow(s,w,r,i): x,y=[1-2.*Z[s,w,h,r][:,i].mean() for h in 'XY']; return x+1j*y
def slope(d,rounds): return np.degrees(G[np.argmax([(d[rounds]*np.exp(-1j*g*W)).real.sum() for g in G])])
T=[]
for q,e in PAIRS:
    H={s:np.array([[arrow(s,float(w) if w<1 else int(w),r,QS.index(q)) for w in W] for r in (1,2,3)]) for s in ('zero','one','two')}; d={s:H[s]*H['zero'].conj() for s in ('one','two')}; v=[slope(d['two'],[a for a in al if a!=b]) for b in al]
    T.append((q,e,slope(d['two'],al),(max(v)-min(v))/2,slope(d['one'],al),abs(H['two'].mean(0)).sum()/abs(H['zero'].mean(0)).sum()))
print('%d neighbors. With the held qubit above 1 they turned %.1f to %.1f degrees a microsecond, %d of them the one way and %d the other'%(len(T),min(abs(t[2]) for t in T),max(abs(t[2]) for t in T),sum(t[2]>0 for t in T),sum(t[2]<0 for t in T)))
for t in sorted(T,key=lambda t:-abs(t[2])): print('q%d beside q%d: %+.1f (half the spread when one round is left out %.1f), beside 1 %+.1f, signal kept %.2f'%t)
