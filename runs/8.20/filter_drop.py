# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

""
import os
here=os.path.dirname(os.path.abspath(__file__)); P={}; C={}
n=lambda s:None if s=='.' else float(s)
for l in open(os.path.join(here,'filter_points.txt')):
    if l[0]=='#': continue
    t=l.rstrip('\n').split('\t')
    if len(t)==12: P[(int(t[1]),t[3],round(float(t[6])))]=(t[2],n(t[4]),n(t[5]),n(t[7]),n(t[9]),t[10]=='1',n(t[11]))
    elif len(t)==5 and t[2]=='both': C[(int(t[1]),round(float(t[3])))]=float(t[4])
for f in (1,2,3,4):
    a=b=0
    for e in (488,595,750,961):
        w,lo,hi,m,up,lim,r=P[(f,'no',e)]; _,_,_,m2,up2,lim2,r2=P[(f,'yes',e)]
        if e==488: print(f'fig {f}, {w}')
        if m2 is not None and not lim2: k,how=m2,'read'
        else:
            curve=C.get((f,e),m-r*(up-m)); s=m2/2 if lim2 else up-m; k,how=curve+r2*s,'worked back'
        g=(hi-lo)/(hi*lo)**.5; a+=m*g; b+=k*g
        print(f'   {lo:.0f} to {hi:.0f} keV: {m:.3g} without the filter, {k:.3g} with it ({how}), left {k/m:.2f}')
    print(f'   all four bands, 436 to 1000 keV: left {b/a:.2f}')
