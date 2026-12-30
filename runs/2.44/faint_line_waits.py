# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
None
for n,lam,S in (('magnesium',4572.4,(.0053,.0056,.0061)),('calcium',6574.6,(.0357,.0352,.0357)),('strontium',6894.5,(.1555,.1510,.1486))):
    print(n,'%.0f nm'%(lam/10),'waits in thousandths of a second:',', '.join('%.3f'%(1e3*3*lam**3/(2.02613e18*s*s)) for s in S))
