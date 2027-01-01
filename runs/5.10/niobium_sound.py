# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import sys,re,pymupdf
t=[re.sub(r'\s+',' ',p.get_text()).replace('\ufb01','fi').replace('\ufb02','fl').replace('\ufb00','ff').replace('\u2212','-').replace('- ','') for p in pymupdf.open(sys.argv[1])]
print('arXiv:cond-mat/0601116 (2006)')
for p,w in((1,'At zero magnetic field we have observed an electromagnetic radiation from superconductors subjected by a transverse elastic wave'),(1,'This radiation has an inertial origin'),(2,'The working frequencies are 54\u00f755 MHz'),(3,'the amplitude of the radiated EF should increase'),(3,'as the first experimental observation of this effect')):
    print('page %d:'%p,w if w in t[p-1] else 'NOT FOUND '+w)
print('figure 2, field size against the cold reading: niobium about 0.90 above the change, about 1.0 by 6.3 K | yttrium-terbium-nickel-boron-carbon crystal about 0.90 above, peak near 1.05, then about 1.01')
