# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import sys,re,pymupdf
t=[re.sub(r'\s+',' ',p.get_text()).replace('\ufb01','fi').replace('\ufb02','fl').replace('\ufb00','ff').replace('\u2212','-').replace('- ','') for p in pymupdf.open(sys.argv[1])]
print('arXiv:2602.01945')
for p,w in((2,'separated by 1.5 mm'),(3,'taneously apply two continuous drive tones at the measured transition frequencies'),(3,'(for both devices)'),(3,'retaining 37% of the acquired data'),(4,'slow = 5.28 s-1'),(4,'slow = 3.61 s-1'),(4,'1.6 min-1 and 1.0 min-1'),(4,'197 burst episodes in QPD1 and 121'),(4,'92 occur coincidentally')):
    x=t[p-1]; print('page %d:'%p,w if w in x else 'NOT FOUND '+w)
