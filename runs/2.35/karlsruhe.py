# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import re,sys,pymupdf
d=pymupdf.open(sys.argv[1]); print('arXiv:1901.05352, %d PDF pages'%len(d))
for page,what,line in((3,'two cooldowns, same setup','two measurements from different cooldowns (identical setup)'),(3,'restless run','relates the absolute fluctuation strength of ∆ωq to higher dephasing and relaxation rates'),(8,'calm run, energy loss','During periods of high coherence, we observe no cross-correlation between Γ1'),(8,'calm run, timing loss','In the same measurement we still observed some correlation of the absolute fluctuation strength with ΓΦ'),(10,'restless run, figure 5','significant correlation between the absolute fluctuation strength and ΓΦ, ΓE 2 and Γ1 can be seen'),(10,'calm run, figure 6','only ΓΦ shows a small correlation'),(10,'calm run, figure 6','No correlation with the relaxation rate was observed')):
    n=lambda s:re.sub(r'[\s\-]+','',s.replace('ﬁ','fi').replace('ﬂ','fl').replace('ﬀ','ff').replace('ﬃ','ffi'))
    print('page %d, %s: %s "%s"'%(page,what,'FOUND' if n(line) in n(d[page-1].get_text()) else 'NOT FOUND',line))
