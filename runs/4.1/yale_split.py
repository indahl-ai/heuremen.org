# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import sys,re,pymupdf
t=[re.sub(r'\s+',' ',p.get_text()).replace('\ufb01','fi').replace('\ufb02','fl').replace('\ufb00','ff').replace('\u2212','-').replace('- ','') for p in pymupdf.open(sys.argv[1])]
print('arXiv:2506.24070')
for p,w in((3,'= 4.5285 GHz'),(3,'= 9.0342 GHz'),(3,'from 2.8 GHz to 11.8 GHz'),(3,'1 \u00b5s long stimulation drive'),(8,'energy is emitted into the environment in the form of'),(8,'= 15.07 GHz'),(19,'11.915 GHz and 15.08 GHz'),(21,'TLS at 8.17 GHz')):
    print('page %d:'%p,w if w in t[p-1] else 'NOT FOUND '+w)
q=4.5285
print('qubit step %.2f GHz. Tone = (qubit step + other piece) / 2'%q)
for l,o,n in(("D'",9.0342,'readout cavity'),("I'",15.07,'second wave in the cavity'),("B'",8.17,'defect')):
    print("line %s, other piece %.2f GHz (%s): worked out %.2f GHz"%(l,o,n,(q+o)/2))
