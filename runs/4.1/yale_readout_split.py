# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import sys,re,pymupdf
t=[re.sub(r'\s+',' ',p.get_text()).replace('\ufb01','fi').replace('\ufb03','ffi').replace('\ufb00','ff').replace('- ','') for p in pymupdf.open(sys.argv[1])]
print('arXiv:2506.05306')
for p,w in((1,'In the dominant mechanism, the energy of an incoming readout photon is partially absorbed by the transmon and partially returned to the transmission line as a photon with lower frequency'),(2,'\u03c9q/2\u03c0 = 0.758 GHz'),(2,'EC/h = 36 MHz'),(3,'\u03c9in/2\u03c0 = 9280 MHz'),(3,'grow linearly with the power of the drive, as long as the power is sufficiently low'),(3,'The growth becomes faster than linear at higher powers'),(3,'are roughly power independent'),(4,'We attribute the discrepancy of about 25% between the theory and the experiment'),(7,'splits into a qubit excitation'),(7,'The inelastic scattering process is the dominant source of leakage err')):
    print('page %d:'%p,w if w in t[p-1] else 'NOT FOUND '+w)
up=2*.758-.036
print('our arithmetic: 0 to 2 takes about %.2f GHz (twice 0.758 less 0.036), so a 9.28 GHz photon leaves about %.2f GHz'%(up,9.28-up))
