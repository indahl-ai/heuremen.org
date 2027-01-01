# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import sys,re,pymupdf
t=[re.sub(r'\s+',' ',p.get_text()).replace('\ufb01','fi').replace('\ufb02','fl').replace('\ufb00','ff').replace('- ','') for p in pymupdf.open(sys.argv[1])]
print('arXiv:2509.05437')
for p,w in((2,'multiple resonators share a common feedline'),(2,'verse relaxation time T2 ranged from 15-18 \u00b5s'),(2,'The pseudo-readout pulse was detuned by +10 MHz from the target resonator'),(2,'extended the qubit\u2019s T2 time to 1.41 \u00b5s (compared with 0.35 \u00b5s without DRAG)'),(2,'the experiments are performed on a qubit-resonator system')):
    print('page %d:'%p,w if w in t[p-1].replace('\u03bc','\u00b5') else 'NOT FOUND '+w)
