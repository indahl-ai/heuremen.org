# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
R=[('magnesium',12,457.24,4.4e-3),('calcium',20,657.46,4.25e-4),('strontium',38,689.45,2.13e-5),('cadmium',48,326.20,2.30e-6),('barium',56,791.35,1.345e-6),('ytterbium',70,555.80,8.726e-7),('mercury',80,253.73,1.2512e-7),('radium',88,1e7/13999.269,4.22e-7)]

pw=ps=None
for n,z,l,t in R:
    s=3*(l*10)**3/(2.02613e18*t); print('%-10s charge %2d  %6.1f nm  wait %.4g s %-6s strength %.3g %s'%(n,z,l,t,'' if pw is None else ('shorter' if t<pw else 'LONGER'),s,'' if ps is None else ('stronger' if s>ps else 'WEAKER'))); pw,ps=t,s

print('\nBy column of the periodic table')
for col in (('magnesium','calcium','strontium','barium','radium'),('cadmium','mercury')):
    pw=ps=None
    for n,z,l,t in [r for r in R if r[0] in col]:
        s=3*(l*10)**3/(2.02613e18*t); print('  %-10s wait %.4g s %-8s strength %.3g %s'%(n,t,'' if pw is None else ('shorter' if t<pw else 'LONGER'),s,'' if ps is None else ('stronger' if s>ps else 'WEAKER'))); pw,ps=t,s

t=1/8.40e6; print('\nMercury by the NIST rate: wait %.3g s, strength %.3g. Still shorter than radium, still stronger than cadmium: %s'%(t,3*2537.3**3/(2.02613e18*t),t<4.22e-7 and 3*2537.3**3/(2.02613e18*t)>.0223))
