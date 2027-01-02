# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
from allcounts import *
for c,get,nm in (('fez',control,'control run'),('kingston',control,'control run'),('marrakesh',control,'control run'),('pittsburgh',first,'readout against idle'),('fez',first,'readout against idle'),('kingston',first,'readout against idle'),('marrakesh',first,'readout against idle')):
    S,H=get(c); D={N:angle(H,N) for N in(2,4,8)}; k,m,e,h=fit(D); one=D[8][0]/8; two=D[2][0]/2; n=len(S); clear=(abs(k)>3*e)&(m<=12)&(e<=2)&(abs(k)<80)
    print('%s, %s: usual way, together %d of %d (%.0f%%), eight alone %d (%.0f%%), two alone %d (%.0f%%) | clear turns %d, usual way %d, other way: %s'%(c,nm,(k<0).sum(),n,100*(k<0).mean(),(one<0).sum(),100*(one<0).mean(),(two<0).sum(),100*(two<0).mean(),clear.sum(),(clear&(k<0)).sum(),', '.join('q%d %.1f'%(S[i],-k[i]) for i in np.where(clear&(k>0))[0]) or 'none'))
