# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import sys,re,pymupdf
pymupdf.TOOLS.mupdf_display_errors(False)
d=pymupdf.open(sys.argv[1]); T=[re.sub(r'\s+',' ',p.get_text()).replace('\ufb01','fi').replace('\ufb00','ff').replace('in- terference','interference').replace('- ','') for p in d]
print('arXiv:1608.04908')
for p,w in((2,'We experimentally generate such states with \u03b1 = 2 \u221a 2'),(3,'behavior with a visibility of 0.89'),(3,'shows no dependence on'),(3,'with a fringe contrast of 0.04'),(4,'two complementary interference patterns appear'),(4,'conditional on the detection of even and odd parities of the WPD'),(4,'are 0.53 and 0.48, respectively'),(4,'the qubit shows no interference'),(4,'contrast of 0.07'),(4,'The imperfection of these conditional interference patterns is mainly due to the infidelity of the Hadamard gates')):
    print('page %d:'%p,w if w in T[p-1] else 'NOT FOUND '+w)
print('our arithmetic: the mean number of photons is 2 root 2 squared, 8')
print('\nevery line of the later pages that prints a contrast or visibility')
for i,t in enumerate(T[4:],5):
    for m in re.finditer(r'(contrast|visibilit)',t): print('page %d:'%i,t[max(0,m.start()-110):m.end()+130])
