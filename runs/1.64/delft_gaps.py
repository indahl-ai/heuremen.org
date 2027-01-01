# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import sys,h5py,numpy as np
g=h5py.File(sys.argv[1]+'/ROPExch_qfreq.hdf5');D=g['detuning'][:]/1e6;A=g['pulse_amp'][:];P=g['no_toggling_population_1'][:];T=g['toggling_population_2'][:]
print('Delft posted data, paper arXiv:2503.13225. Run of 14 July 2025. The team labels the gap as the pitch of the qubit being read minus its neighbor.')
print('Pair, by the names in the file: %s read, %s its neighbor.'%(g.attrs['qubit_h_name'],g.attrs['qubit_l_name']))
print('NEIGHBOR STARTS IN 0. Most often found in 1, in 100:')
print('gap MHz | most | at light strength')
for d,p in zip(D,P): print('%5.0f | %4.1f | %.2f'%(d,100*p.max(),A[p.argmax()]))
for n,m in(('read qubit above',D>1),('same pitch',abs(D)<=1),('read qubit below',D<-1)):
    q=100*P[m].max(1);print(n,':',m.sum(),'gaps,',round(abs(D[m]).min()),'to',round(abs(D[m]).max()),'MHz, most at each gap from %.1f to %.1f in 100'%(q.min(),q.max()))
print('BOTH START IN 1. Neighbor most often found at its second level, in 100:')
for n,m in(('read qubit above',D>1),('read qubit below',D<-1)):
    q=100*T[m].max(1);j=q.argmax();print(n,': from %.0f to %.0f in 100, highest at a gap of %.0f MHz'%(q.min(),q.max(),D[m][j]))
f=h5py.File(sys.argv[1]+'/ROPExch_j1.hdf5');Q=f['pop_exc'][:];B=f['ro_pulse_amp'][:]*1e3;i=Q.max(1).argmax()
print('FIGURE 2b, read qubit %.0f MHz above, link set where most crosses. Light in millivolts : neighbor in 1, in 100'%((f['QH_freq'][i]-f['QL_freq'][i])*(1e-6 if f['QH_freq'][i]>1e6 else 1e3)))
print(', '.join('%.0f: %.0f'%(b,100*x) for b,x in zip(B,Q[i])))
print('Pair, by the names in the file: %s read, %s its neighbor. %d link settings. Most at each, in 100: %s'%(f.attrs['qubit_h_name'],f.attrs['qubit_l_name'],len(Q),', '.join('%.0f'%(100*x) for x in Q.max(1))))
k=Q.max(1).argmin();print('quietest link setting: at most %.0f in 100'%(100*Q[k].max()))
