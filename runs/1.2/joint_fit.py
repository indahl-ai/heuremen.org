# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
from second_reader import *
GRID=lambda step:np.linspace(-90,90,round(180/step)+1)
def fit(r,add,step=.01):
    G=GRID(step); w={}; chi=0
    for N in (2,4,8): t,e=turn(r,N); w[N]=e**2+add**2; chi=chi+wrap(t[:,None]-N*G[None])**2/w[N][:,None]
    return G[chi.argmin(1)],1/np.sqrt(sum(N*N/w[N] for N in w))
if __name__=='__main__':
    for add,step in ((2,.02),(2,.01),(0,.01)):
        n=same=0; other=[]; faint=[]
        print('\n'+('Each error with 2 degrees added in quadrature' if add else 'The counting error alone')+', turns tried in steps of %.2f degrees'%step)
        for c in ('fez','kingston','marrakesh'):
            S,E,r=control(c,39); k,e=fit(r,add,step); clear=abs(k)>3*e; way=np.sign(np.median(k)); s=clear&(np.sign(k)==way); n+=clear.sum(); same+=s.sum(); o=[(S[i],round(float(k[i]),2),round(float(e[i]),2)) for i in np.where(clear&~s)[0]]; other+=[(c,)+x for x in o]
            print('  %s: %d of %d clear, past three errors, %d of them the same way. Not clear: %d, of which %d lean the same way'%(c,clear.sum(),len(S),s.sum(),(~clear).sum(),(np.sign(k)==way)[~clear].sum()))
            edge=np.where(abs(abs(k)/e-3)<.03)[0]
            if len(edge): print('     right at the line of three errors:',', '.join('q%d at %.3f'%(S[i],abs(k[i])/e[i]) for i in edge))
            print('     past half a circle by eight pulses:',', '.join('q%d %.1f'%(S[i],k[i]) for i in np.where(clear&(abs(8*k)>180))[0]) or 'none')
        print('  all three: %d of the %d clear turns go the same way. Other way: %s'%(same,n,', '.join('%s q%d, %.2f degrees a pulse, error %.2f'%x for x in other)))
