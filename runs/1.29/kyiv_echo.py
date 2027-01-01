# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.


import sys,re,pymupdf
pymupdf.TOOLS.mupdf_display_errors(False)
t=' '.join(x.get_text() for x in pymupdf.open(sys.argv[1])).replace('\0','')
t=re.sub(r'\s+','',re.sub(r'-\s*\n\s*','',t.replace('\ufb01','fi').replace('\ufb02','fl')))
print('arXiv:2604.18734, pages 4 to 7 and 17')
for q in ['24 total MCM-RB experiments','in all but three qubit pairs','from 0.060 without DD to 0.021 with our optimized DD sequences','the mean EPL with GADD is 0.068(5), compared to 0.091(8) with FFDD, 0.11(1) with MDD','GADD outperforms both the fixed-time MDD and FFDD sequences','qubit resonator can occupy the resonator of adjacent unitary qubits, leading to unwanted coherent Z-phase errors']:
    print('  ','FOUND    ' if re.sub(r'\s+','',q).replace('-','') in t.replace('-','') else 'NOT FOUND',q)
