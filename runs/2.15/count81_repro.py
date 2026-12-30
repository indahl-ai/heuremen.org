# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

None
import sys,os,glob
D=os.path.expanduser('~/repo/arxiv_one_readout/deciding_runs'); sys.path.insert(0,D); import analyze as a
for jf in sorted(glob.glob(D+'/job_count_*.json')):
    chip=os.path.basename(jf)[len('job_count_'):-5]; J=a.Job('count',chip,D,None); J.props_n=J.rec.get('n_qubits',156)
    print('='*100); print('count',chip,'job',J.rec['job_id']); a.CUR[0]=chip; a.RUNS['count'](J)
