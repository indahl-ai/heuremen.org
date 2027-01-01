# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import sys,re,pymupdf
t=[re.sub(r'\s+',' ',p.get_text()).replace('\ufb01','fi').replace('\ufb02','fl').replace('\ufb00','ff').replace('\u2212','-').replace('- ','') for p in pymupdf.open(sys.argv[1])]
print('arXiv:2111.02587')
for p,w in((2,'By pulsing a source KID with large readout power, one creates a non-equilibrium quasiparticle population within the sensor.'),(2,'Recombination then generates phonons that propagate out into the substrate. These are absorbed by other target KIDs'),
 (3,'we selected a subset of 8 resonators'),(3,'of 20 \u00b5s width'),(3,'were then read out at -60 dBm'),(3,'Device cross-talk and resonance shift overlaps are not expected'),(3,'of approx. -30 dBm device power, results in quasiparticle production and subsequent absorption in neighboring resonators')):
    w=w.replace('- ',''); print('page %d:'%p,w if w in t[p-1] else 'NOT FOUND '+w)
print('the pulse is 30 dB above the reading tone, 1,000 times the power')
