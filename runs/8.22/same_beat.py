# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import sys,re,os,pymupdf
pymupdf.TOOLS.mupdf_display_errors(False)
Q=(('2111.13642',((1,'at a constant phase lag of roughly \u00b1\U0001d70b'),(4,'optical QPO exhibits no detectable harmonics, whereas the Xray QPO does'),(2,'giving the same daily average of 0.072 Hz in both optical and X-rays'),)),
('2503.20862',((5,'with a detection only at 3\U0000d70elevel in the second epoch'),(14,'3 1.39 \u00b1 0.01 0.29 \u00b1 0.03 6.1 \u00b1 0.4 7.6 \u00b1 0.2'),(14,'4 2.84 \u00b1 0.04 0.67 \u00b1 0.12 1.0 \u00b1 0.1 2.7 \u00b1 0.1'),(14,'2 1.39\u00b10.02'),(14,'3 2.31\u00b10.01 0.25 \u00b10.03 3.1 \u00b1 0.3 5.7\u00b10.1'),(14,'4 4.59\u00b10.01 0.73 \u00b10.1 0.45 \u00b1 0.6 2.1\u00b10.3'),(14,'3 2.22\u00b10.03'))),
('1509.06768',((2,'a hint of the Xray QPO is seen at the same frequency'),(8,'0.078 Hz, the same frequency as the QPO found in the optical PSD'))),
('1912.07625',((7,'in some observations these features are detected at less than three sigma'),(11,'The QPOs below 1 Hz do not show a correlation with the source flux'),(11,'from \u223c0.04 to \u223c0.3 Hz, while the source luminosity is slightly decreasing'))),
('2406.15994',((4,'the radio emission lags the X-ray emission with the peak time delay of'),(5,'there is most likely no daily delay'))))
for i,L in Q:
    t=[re.sub(r'\s+',' ',g.get_text()).replace('\ufb01','fi').replace('\ufb02','fl').replace('\ufb00','ff').replace('- ','') for g in pymupdf.open(os.path.join(sys.argv[1],i+'.pdf'))]; print('arXiv:'+i)
    for p,w in L: print('  page %d:'%p,(w if w in t[p-1] else 'NOT FOUND '+w).replace('\u00b1','give or take').replace('\u223c','about ').replace('\U0001d70b','pi').replace('\U0000d70e',' sigma '))
