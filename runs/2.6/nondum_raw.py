# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.


import numpy as np,glob,re,os,collections
D=os.path.expanduser('~/repo/qubit_map/open_data_unpacked/23642024/raw/zenodo_nondum_20261025.zip.d/nondum/results/')
def q2(f,N):
    m=np.load(f)['m2']; assert m.dtype==np.uint8 and m.shape[1]*8>=N,(m.dtype,m.shape,N)
    pc=np.unpackbits(m,axis=1,bitorder='little')[:,:N].sum(1)
    return np.where(pc>N/2,-1.0,1.0)
def c02(a0,a1): return -(a0.mean()-a1.mean())/2
rows=collections.defaultdict(dict)
for f in glob.glob(D+'nondum_*_qpu_*_t0*_B*_s0.npz'):
    m=re.search(r'nondum_(full|quick|smoke)_qpu_(\d+_\d+)_N(\d+)_t0(?:\.0)?_(B|B_MEASF)_s0',os.path.basename(f))
    if not m: continue
    kind,stamp,N,arm=m.groups(); f1=f.replace('_s0.npz','_s1.npz')
    if os.path.exists(f1): rows[(kind,stamp,int(N))][arm]=(q2(f,int(N)),q2(f1,int(N)))
print('batch            N  | C02 delay  C02 look | c look/delay  95% boot s1        s2        | shots')
allr=[]
for (kind,stamp,N),a in sorted(rows.items()):
    if 'B' not in a or 'B_MEASF' not in a or len(a['B'][0])<50: continue
    cb=c02(*a['B']); cm=c02(*a['B_MEASF']); r=(0.25-cm)/(0.25-cb)
    ci=[]
    for sd in (1,2):
        g=np.random.default_rng(sd); bs=[]
        for _ in range(2000):
            res=[x[g.integers(0,len(x),len(x))] for x in (*a['B'],*a['B_MEASF'])]
            bs.append((0.25-c02(res[2],res[3]))/(0.25-c02(res[0],res[1])))
        ci.append((np.percentile(bs,2.5),np.percentile(bs,97.5)))
    allr.append(r); print('%-5s %s N%-2d | %+.4f   %+.4f  | %.3f   [%.3f,%.3f] [%.3f,%.3f] | %d/%d'%(kind,stamp,N,cb,cm,r,*ci[0],*ci[1],len(a['B'][0]),len(a['B_MEASF'][0])))
print('look/delay over all batch-N cells: median %.3f, range %.3f-%.3f, n %d'%(np.median(allr),min(allr),max(allr),len(allr)))
