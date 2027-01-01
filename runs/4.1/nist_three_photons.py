# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import sys,re,pymupdf
t=[re.sub(r'\s+',' ',p.get_text()).replace('\ufb01','fi').replace('- ','') for p in pymupdf.open(sys.argv[1])]
print('arXiv:2603.13837')
for p,w in((1,'National Institute of Standards and Technology, Boulder, Colorado'),(1,'= 2\u03c0 \u00d7 34.670 GHz'),(1,'= 2\u03c0 \u00d7 3.083 GHz'),(3,'with a \u03c4d = 1 \u00b5s pulse'),(3,'= 175'),(3,'We extrapolate this relationship'),(3,'20,000 times each'),(3,'we find no observable resonant state transitions for drive photon numbers up to'),(4,'signatures of quasiparticle induced transitions where multiple drive photons break a Cooper pair'),(4,'the subject of further study'),(4,'the drive adds two transmon excitations and the remaining energy is emitted as an off resonant photon')):
    print('page %d:'%p,w if w in t[p-1] else 'NOT FOUND '+w)
print('figure 3b, started in 0, ended in 1, percent: under 1 photon 0.05 | 30 photons 0.09 | 50 0.19 | 75 0.30 | 100 0.65 | 150 2.0')
print('one, two and three photons at 34.67 GHz: %.0f, %.0f and %.0f GHz. Breaking a pair in aluminum takes about 92.'%(34.67,2*34.67,3*34.67))
print('figure 3b, started in 0, ended in 2, percent: under 1 photon 0.07 | 30 photons 0.20 | 50 0.26 | 75 0.39 | 100 0.37 | 150 0.38')
print('ten photons at 9.28 GHz: %.1f GHz'%(10*9.28))
