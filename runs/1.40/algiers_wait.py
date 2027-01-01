# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""

import sys,re,math,pymupdf
pymupdf.TOOLS.mupdf_display_errors(False)
t=re.sub(r'\s+',' ',pymupdf.open(sys.argv[1])[18].get_text())
Q=[(int(a),float(b),float(c)) for a,b,c in re.findall(r'Q(\d+) ([\d.]+) ([\d.]+) [\d.]+ -0',t)]
assert [q for q,_,_ in Q]==list(range(27))
w=.91022
e=[100*(1-(1+math.exp(-w/a)+2*math.exp(-w/b))/4) for _,a,b in Q]
print('arXiv:2410.16706, page 19. Error in 100 that one readout-long wait adds, all resting qubits added up.')
print('qubits  first ones on the list  average of all 27  middle of all 27  printed for one readout, page 17')
for n,p in((5,10.74),(10,16.25),(15,26.14)):
    print(f'{n:6d}  {sum(e[:n])*(n-1)/n:21.1f}  {sum(e)/27*(n-1):17.1f}  {sorted(e)[13]*(n-1):16.1f}  {p:10.2f}')
print('The paper says it used the first 5, 10 and 15 qubits (page 7). We take that as Q0 up on their list; the other two columns show how much the choice matters. The table does not say whether the timing lifetimes were taken with an echo; if they were, the wait costs more.')
