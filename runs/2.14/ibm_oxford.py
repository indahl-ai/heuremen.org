# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.


import sys,re,os,math,pymupdf
pymupdf.TOOLS.mupdf_display_errors(False)
def n(x):
    for a,b in (('\ufb00','ff'),('\ufb01','fi'),('\ufb02','fl'),('\ufb03','ffi'),('\u223c','~'),('\u2212','-')): x=x.replace(a,b)
    return re.sub(r'\s+','',x).replace('-','')
def say(p,head,qs):
    t=n(' '.join(x.get_text() for x in pymupdf.open(p)).replace('\0','')); print(head)
    for q in qs: print('  ','FOUND    ' if n(q) in t else 'NOT FOUND',q)
say(sys.argv[1],'arXiv:2110.04285, pages 13 to 15',['As an egregious example of this effect','~34 MHz apart','relatively constant, indicating that there was no significant dephasing','no evidence of dephasing detected in two qubit pairs','was suppressed by introducing a refocusing sequence'])
v=[list(map(float,l.split('\t')[:2])) for l in open(next(p for p in (os.path.join(os.path.dirname(os.path.abspath(__file__)),'ibm_oxford_points'+e) for e in ('.txt','.text')) if os.path.exists(p))) if l[0]!='#']
for a,b in v: print('   %d photons: %d degrees, %.1f a photon'%(a,b,b/a))
say(sys.argv[2],'arXiv:2412.14853, pages 1 and 6',['the maximum measurement-induced dephasing observed is less than 0.15 kHz','within a measurement time of 1'])
r=0.15e3*1e-6
print('   0.15 kHz for 1 microsecond: %.2f parts in 1,000; if the rate is meant per turn, %.2f'%(1e3*(1-math.exp(-r)),1e3*(1-math.exp(-2*math.pi*r))))
