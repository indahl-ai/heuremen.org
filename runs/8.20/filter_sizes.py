# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
"""How much light the false-count filter took out in each of the four spectra of arXiv:1601.05289, beside the X-rays near 98 keV in the same spectrum.
Reads section G of filter_out.txt, which filter.py prints. Figure 4 is the whole outburst, so it holds the three short looks too. Defined after the data.
Usage: python3 filter_sizes.py filter_out.txt"""
import sys,re
r=[(int(a),float(b),float(c)) for a,b,c in re.findall(r'fig (\d): taken out ([\d.]+), X-rays ([\d.]+) at',open(sys.argv[1]).read())]
print(__doc__); w=r[3]
for f,t,x in r[:3]: print('figure %d: taken out %.1f, X-rays %.1f. Against the whole outburst: %.1f times the light taken out (%.0f), %.1f times the X-rays (%.0f)'%(f,t,x,t/w[1],t/w[1],x/w[2],x/w[2]))
print('figure 4, whole outburst: taken out %.2f, X-rays %.2f'%(w[1],w[2]))
