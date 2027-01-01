# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import sys,pymupdf,re,statistics as st
print("arXiv:2112.03708, page 16, figure 12: the numbers printed in the boxes. Pages 15 and 16 describe the test.")
d=pymupdf.open(sys.argv[1])
W=[w for w in d[15].get_text('words') if 385<w[1]<700 and 345<w[0]<530 and re.fullmatch(r'\d+\.\d',w[4])]
for n,v in (('a, percent',[float(w[4]) for w in W if w[1]<475]),('b, degrees',[float(w[4]) for w in W if w[1]>=475])):
    v.sort(); print('panel',n,'| pairs',len(v),'| mean %.2f'%st.mean(v),'| middle %.1f'%st.median(v),'| largest',v[-1],'| at or under 0.3:',sum(x<=.3 for x in v),'| 1 or more:',sum(x>=1 for x in v),'| mean without the largest %.2f'%st.mean(v[:-1]))
