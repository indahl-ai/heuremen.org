# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.


import sys,re,os,pymupdf
pymupdf.TOOLS.mupdf_display_errors(False)
def text(p):
    t=' '.join(x.get_text() for x in pymupdf.open(p)).replace('\0','')
    for a,b in(('\ufb01','fi'),('\ufb02','fl'),('\ufb00','ff'),('\ufb03','ffi'),('\u2212','-'),('\u00b5','u'),('\u03bc','u')): t=t.replace(a,b)
    return re.sub(r'\s+','',re.sub(r'-\s*\n\s*','',t))
W=[('arXiv:2602.03938, pages 7 to 9 and 33, one qubit read at rising strength',['pulse is 2.3 us in duration','idle operation with the same duration as the measurement','Instead, they diverge at high V','smaller rise in pre-','For the nominal amplitude setting V = V0, we measure n \u22481']),
('arXiv:2103.03008, page 4, one qubit, light left after the pulse',['= 242 ns','residual photon population in the measurement cavity','is large at the shortest delay times (37% at td = 500 ns), but is small (< 6%) for td','1020 ns']),
('arXiv:2512.12648, page 16, silicon, two watched qubits',['(9.2 \u00b1 0.1) kHz','(-5.4 \u00b1 0.3) kHz','(-2.6 \u00b1 0.4) kHz','(-9.9 \u00b1 0.4) kHz','capacitance of plunger gates P1 and P2'])]
for p,(h,q) in zip(sys.argv[1:4],W):
    t=text(p); print(h)
    for x in q: print('  ','FOUND    ' if re.sub(r'\s+','',x) in t else 'NOT FOUND',x.replace('\u00b1','error').replace('\u2248','about '))
print('Read off figure 5d of arXiv:2602.03938')
v=[]
for l in open(next(p for p in (os.path.join(os.path.dirname(os.path.abspath(__file__)),'outside_reads_points'+e) for e in ('.txt','.text')) if os.path.exists(p))):
    if l[0]!='#': a,b,c=l.rstrip('\n').split('\t'); v.append(float(b)); print('  ',b,a)
print('   read over idle at the strongest: %.1f times; jumps out: %.1f times; against the highest idle: %.1f times'%(v[0]/v[1],v[2]/v[1],v[0]/v[3]))
print('   an error strength is about a quarter of the share lost, so in 100: read %.0f, idle %.0f, read with jumps out %.0f'%(400*v[0],400*v[1],400*v[2]))
print('Table 9 of arXiv:2602.03938, page 37, ordinary voltage: of 100 started in 1, how many end in 0')
def lost(shift,keep): return 100*(1+shift-keep)/2
print('   after the idle %.2f (from 0.073 and 0.926)'%lost(0.073,0.926))
print('   after the read %.2f (from 0.506, 0.491, -0.434 and 0.434)'%lost(0.506-0.434,0.491+0.434))
