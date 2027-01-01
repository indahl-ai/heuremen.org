# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import sys,re,pymupdf
t=[re.sub(r'\s+',' ',p.get_text()).replace('\ufb01','fi').replace('\ufb02','fl').replace('\ufb00','ff').replace('\u2212','-').replace('- ','') for p in pymupdf.open(sys.argv[1])]
print('arXiv:2509.05126')
for p,w in((3,'are each 500 ns'),(3,'is stable around 97% up to 373 photons'),(3,'the plateau stays around 90% up to 326 photons'),(3,'due to additional preparation errors'),(3,'After about 300 photons, these plateaus are inter'),(3,'to less than 70%'),(3,'We postselect out measured points which are ambiguous'),(4,'a new resonant dip at 81 photons'),(4,'appears at 13 photons'),(15,'up to 150 readout photons'),(15,'linearly extrapolated to higher powers')):
    print('page %d:'%p,w if w in t[p-1] else 'NOT FOUND '+w)
