# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
from second_reader import *
from fractions import Fraction
G=(('none within 4 sites','none'),('more than two thirds within 2 sites','more'),('exactly two thirds within 2 sites','two thirds'))
out={}
for run,c in (('control_run','fez'),('control_run','kingston'),('control_run','marrakesh'),('dose_repeat','fez')):
    S,E,r=control(c,39,run); _,K,s=control(c,10,run); full,ef=turn(r,8); ten,et=turn(s,8); print('\n%s, %s'%(c,'21 October' if run=='control_run' else '22 October'))
    T={k:[] for _,k in G}
    for i,q in enumerate(S):
        if abs(full[i])<=6: continue
        n=[m for m in E if sites(q,m)<2.01]; k=[m for m in n if m in K]; f=Fraction(len(k),len(n)) if n else None
        t=abs(full[i]); u=np.sign(full[i])*ten[i]; u=u+360*round((t-u)/360)
        row=(q,t,u,float(np.hypot(ef[i],et[i])),float(ef[i]),float(et[i]))
        if not any(sites(q,m)<4.01 for m in K): T['none'].append(row)
        if f is not None and f>Fraction(2,3): T['more'].append(row)
        if f==Fraction(2,3): T['two thirds'].append(row)
    for nm,k in G:
        a=T[k]; b=[x for x in a if max(x[4],x[5])<12]; sh=lambda v:sum(x[2] for x in v)/sum(x[1] for x in v); out.setdefault(k,[]).append((sh(a),len(a),sh(b),len(b),float(np.median([x[2]/x[1] for x in a]))))
        print('  %s: share of the turn left %.2f on %d, every qubit in | %.2f on %d without the faint ones | typical qubit %.2f'%((nm,)+out[k][-1]))
        for q,t,u,e,_,_ in a: print('      q%-3d %6.1f with 39 pulsed, %6.1f with ten, error %.1f%s'%(q,t,u,e,'  past half a circle, read on the nearest side' if abs(u)>180 else ''))
print('\nOver the four runs')
for nm,k in G: v=np.array(out[k]); print('  %s: %.2f to %.2f on %d to %d qubits, every qubit in | %.2f to %.2f on %d to %d without the faint ones | typical qubit %.2f to %.2f'%(nm,v[:,0].min(),v[:,0].max(),v[:,1].min(),v[:,1].max(),v[:,2].min(),v[:,2].max(),v[:,3].min(),v[:,3].max(),v[:,4].min(),v[:,4].max()))
