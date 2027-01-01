# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import sys,re,pymupdf
pymupdf.TOOLS.mupdf_display_errors(False)
d=pymupdf.open(sys.argv[1]); T=[re.sub(r'\s+',' ',p.get_text()).replace('\ufb01','fi').replace('\ufb00','ff').replace('- ','') for p in d]
print('arXiv:2612.48607')
for p,w in((9,'T1 on 24 of 154 qubits, T2 on 14 of 153'),(9,'on 68 of the 133 inside its range'),(9,'Independent noise in two tools cannot correlate; a shared change can'),(9,'for these either an error bar is too small or the parameter moved between the tools\u2019 measurements'),(10,'is not calibrated on hardware'),(23,'(about one hour)'),(23,'QE default mean(C1,C2) \u2212QE1 154 16.0 [12.1, 19.8]'),(23,'QE default mean(C2,C3) \u2212QE2 154 16.1 [12.1, 20.1]'),(23,'QE, floor fixed mean(C1,C2) \u2212QE1 154 \u22120.118 [\u22122.87, 2.63]'),(23,'QE, floor fixed mean(C2,C3) \u2212QE2 154 \u22121.57 [\u22124.10, 0.949]'),(24,'Repeatability of each method between repeats about 20 minutes apart (real drift included)'),(24,'\u22122.10 [\u22125.23, 1.03]'),(25,'+0.26 [+0.10, +0.40]')):
    print('page %d:'%p,w if w in T[p-1] else 'NOT FOUND '+w)
print('the -2.10 above is the mean change in T1, percent, from the first check to the second, about 20 minutes apart (table H3); no mean for the whole hour was found')
