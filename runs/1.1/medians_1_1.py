# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
from allcounts import *
RUN=[('fez',control,(),'control run, 21 October'),('kingston',control,(),'control run, 21 October'),('marrakesh',control,(),'control run, 21 October'),('pittsburgh',first,(),'readout against idle, 21 October'),
     ('fez',first,(),'readout against idle, 21 October'),('kingston',first,(),'readout against idle, 21 October'),('marrakesh',first,(),'readout against idle, 21 October'),('fez',control,('dose_repeat',),'repeat, 22 October')]
for c,get,a,nm in RUN:
    S,H=get(c,*a); D={N:angle(H,N) for N in(2,4,8)}; k,m,e,h=fit(D); k0=fit(D,extra=.001)[0]; one=D[8][0]/8; print('\n%s, %s: %d neighbors'%(c,nm,len(S)))
    print('   2, 4 and 8 together   ',med(-k)); print('   counting error alone  ',med(-k0)); print('   eight pulses alone    ',med(-one))
    if ('M',16) in H: print('   2, 4, 8 and 16 together',med(-fit({N:angle(H,N) for N in(2,4,8,16)})[0]))
    u=(m>12)|(e>2)|(abs(k)>80); lo,hi=[-np.median(np.where(u,x,k)) for x in(90,-90)]; print('   if every unclear neighbor (%d: %s) went all one way or all the other: %.2f to %.2f | with them out %.2f on %d'%(u.sum(),', '.join('q%d'%S[i] for i in np.where(u)[0]),lo,hi,-np.median(k[~u]),(~u).sum()))
    for i in np.argsort(-abs(k)):
        if abs(k[i])>22.5: print('   past 22.5: q%d %.1f a pulse, error %.1f, eight alone reads %.1f | misfit %.1f, held under 22.5 it is %.1f | signal after eight pulses %.2f%s'%(S[i],-k[i],e[i],-one[i],m[i],h[i],abs(H['M',8][0][i]),'  NOT CLEAR' if m[i]>12 or e[i]>2 or h[i]-m[i]<4 else '  just past the line' if abs(k[i])<23.5 else ''))
