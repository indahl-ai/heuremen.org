# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import sys,re,pymupdf
t=[re.sub(r'\s+',' ',p.get_text()).replace('\ufb01','fi').replace('\ufb02','fl').replace('\ufb00','ff').replace('\u2212','-').replace('- ','') for p in pymupdf.open(sys.argv[1])]
print('arXiv:2102.00484')
for p,w in((1,'for 99.97% of the time'),(1,'with an average rate 1.5 Hz'),(6,'at 580 MHz'),(6,'the detector does not cause measurable backaction on the superconducting island in this experiment'),(12,'measured 54 (circles) or 123 (triangles) days'),(12,'although the burst rate at ng = 0 is unaffected')):
    print('page %d:'%p,w if w in t[p-1] else 'NOT FOUND '+w)
print('figure S3a, pair-breaking events a second, weakest tone to strongest: day 54: 3.7 3.6 3.2 3.4 (-111 to -99 dBm, %.0f times the power) | day 123: 1.5 1.6 1.5 1.8 (-109 to -96 dBm, %.0f times) | main run, -104 dBm: about 1.5'%(10**1.2,10**1.3))
