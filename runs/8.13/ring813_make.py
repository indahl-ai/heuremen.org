# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import os,sys,numpy as np
H=os.path.expanduser('~/work/'); sys.path.insert(0,H+'seat/crystal/work'); from decode import photons
RAW=H+'seat/crystal/raw/b/'; HERE=os.path.dirname(os.path.abspath(__file__))+'/'; U=2**20
G=photons(RAW+'FS37_14abbea0-14abc9d2.gz',RAW+'FS3b_14abbea0-14abc9d4.gz',346800630,346801020,2); x=np.concatenate([r['x'] for r in G])-346800630.; n=np.rint(x*U).astype(np.int64); print('RXTE',len(n),'photons, farthest from a whole count',abs(x*U-n).max()); n.sort(); np.savez_compressed(HERE+'ring813_rxte.npz',step=np.diff(n,prepend=0).astype(np.uint32))
q=np.load(H+'check_l/light3/ring/flare.npz'); m=(q['idx']<9)&(q['t']>=3.38-2)&(q['t']<3.38+390); t=q['t'][m]; n=np.rint(t*U).astype(np.int64); print('RHESSI',len(n),'photons, farthest from a whole count',abs(t*U-n).max()); k=np.argsort(n,kind='stable'); np.savez_compressed(HERE+'ring813_rhessi.npz',start=n[k][0],step=np.diff(n[k],prepend=n[k][0]).astype(np.uint32),det=q['idx'][m][k].astype(np.uint8),ch=q['ch'][m][k].astype(np.uint16),energy=np.load(H+'check_l/light3/ring/energy.npy'))
for f in ('ring813_rxte.npz','ring813_rhessi.npz'): print(f,os.path.getsize(HERE+f),'bytes')
