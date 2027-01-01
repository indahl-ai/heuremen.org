# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import sys,re,pymupdf
t=[re.sub(r'\s+',' ',p.get_text()).replace('\ufb01','fi').replace('\ufb02','fl').replace('\ufb00','ff').replace('\u2212','-').replace('- ','') for p in pymupdf.open(sys.argv[1])]
print('arXiv:1306.4002')
for p,w in((1,'using the cavity in a 3D circuit'),(2,'= 2.5 intra-cavity photons on average'),(2,'with near full suppression by'),(2,'our parity measurement partially suppresses the absolute coherence between equal-parity states'),(2,'the dominant mechanism is the different AC-Stark phase shift induced by intra-cavity photons'),(3,'is reached at ∼300 ns'),(3,'= 45 \u00b1 3%'),(3,'= 17 \u00b1 3%'),(3,'from 0% for an unentangled state to 100% for a Bell state'),(10,'during a delay of the same duration')):
    print('page %d:'%p,w if w in t[p-1] else 'NOT FOUND '+w)
print('figure S4, 400 ns, full link 0.25, light on against light off: 11 with 10: 0.01, 0.20 | 00 with 11: 0.08, 0.19 | 01 with 10: 0.17, 0.21')
print('figures S6 and S4, 400 ns, at 0.6, 1.4, 2.5 and 3.9 photons: 11 with 10: 0.10 0.05 0.01 0.005 | 00 with 11: 0.15 0.11 0.08 0.05 | 01 with 10: 0.20 0.19 0.17 0.145')
