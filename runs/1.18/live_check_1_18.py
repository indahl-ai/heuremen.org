# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
"""Checks for a read of the live 1.18. 2 January 2027, after seeing the data."""
from tallies_1_18 import *
from allcounts import control,angle as an,fit as ft
print(__doc__); R=rows(); up=lambda x,k,lim=1:abs(x[k])>lim and abs(x[k])>3*x['e']; M=[x for x in R if x['many']]
for lim in(1,3): print('39-qubit layouts, %d readings, line %d: turned on the full circle %d | of those, still at eight %d %s | turned at eight but not on the full circle %s'%(len(M),lim,sum(up(x,'t',lim) for x in M),sum(up(x,'t',lim) and not up(x,'t8',lim) for x in M),[(x['c'],x['lay'],'q%d'%x['q'],round(x['t8'],1),round(x['t'],1),round(x['e'],1)) for x in M if up(x,'t',lim) and not up(x,'t8',lim)],[(x['c'],'q%d'%x['q'],round(x['t8'],1),round(x['t'],1)) for x in M if up(x,'t8',lim) and not up(x,'t',lim)]))
print('own patch of ten dark in those layouts:',sum(not x['ten'] for x in M))
S,H=control('marrakesh')
for q in(121,85,87):
    print('marrakesh q%d in the patch with'%q,[x for x in range(156) if home(x)==home(q)])
    for x in R:
        if x['c']=='marrakesh' and x['q']==q and x['ten']: print('   ',x['lay'],'pulsed in its patch',[(e,round(tone('marrakesh',e)-tone('marrakesh',q),1)) for e in x['E'] if home(e)==home(q)],'eight alone %.1f (%.1f)'%(x['t8'],x['e']),'full circle %.1f'%x['t'] if x['many'] else '')
    if q in S: D={n:an(H,n) for n in(2,4,8)}; i=S.index(q); k,c,e,c2=ft(D); print('    angles at 2, 4, 8:',[(n,round(float(D[n][0][i])),round(float(D[n][1][i]))) for n in D],'fit %.1f misfit %.1f, best held under 22.5 %.1f'%(k[i],c[i],c2[i]))
d=[x for x in R if not x['ten']]; print('dark readings, 1 degree and three errors, the 12 left out:',len([x for x in d if x['q'] not in TWELVE]),sum(up(x,'t8') for x in d if x['q'] not in TWELVE))
