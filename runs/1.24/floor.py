# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import os,sys,io,contextlib,numpy as np
P=os.path.expanduser('~/work/check_m/last_ride/h03/turns.py'); s=open(P).read()
assert s.count('**2+4)')==1; row="    for a,b_ in x.items(): tot"; assert s.count(row)==1
s=s.replace('**2+4)','**2+FL)').replace(row,"    ROW[c]=(list(S),d.copy(),e.copy(),land.copy(),k.copy(),er(Z,V,2),er(Z,V,4),er(Z,V,8),ek.copy(),wr(np.degrees(np.angle(r[2]))-2*k),wr(np.degrees(np.angle(r[4]))-4*k),wr(np.degrees(np.angle(r[8]))-8*k))\n"+row)
R={}
for FL in (0,.25,1,2,4,6,9,16,25):
    ROW={}; g={'__name__':'x','__file__':P,'FL':FL,'ROW':ROW}; sys.argv=[P,'all']
    with contextlib.redirect_stdout(io.StringIO()): exec(compile(s,P,'exec'),g)
    t=g['tot']; R[FL]=ROW; D=np.concatenate([r[1] for r in ROW.values()]);E=np.concatenate([r[2] for r in ROW.values()])
    print('floor %5.2f deg^2: land %d | nothing %d | shuffled %d | misses %s | middle miss %.2f, middle error %.2f'%(FL,t['land'],t['nolight'],t['shuffled'],[int((~r[3]).sum()) for r in ROW.values()],np.median(abs(D)),np.median(E)))
    print('      width that covers 95.45: '+' '.join('%s %.2f'%(c,np.percentile(abs(r[1])/r[2],95.45)) for c,r in ROW.items()),'| all %.2f'%np.percentile(abs(D)/E,95.45))
a,b=R[4],R[0]
print('\nnames, floor 4 against none')
for c in a:
    S=a[c][0];x,y=a[c][3],b[c][3]; mv=abs(8*(a[c][4]-b[c][4]))
    print(' ',c,'lands only with 4:',['q%d'%S[i] for i in np.flatnonzero(x&~y)],'| lands only without:',['q%d'%S[i] for i in np.flatnonzero(~x&y)],'| call for 8 pulses moves: middle %.2f, most %.1f'%(np.median(mv),mv.max()),'| shot errors at 2, 4, 8 pulses, middle: %.2f %.2f %.2f'%tuple(np.median(a[c][j]) for j in(5,6,7)))
print('\nfirst day alone: do 2, 4 and 8 pulses agree with one turn a pulse? misses over shot error, squared, summed, two left over (1 per left over = shot noise covers it)')
for c in b:
    q=sum((b[c][9+j]/b[c][5+j])**2 for j in range(3))/2; q4=sum(a[c][9+j]**2/(a[c][5+j]**2+4) for j in range(3))/2
    print(' ',c,'without floor: middle %.2f, mean %.1f | with 4: middle %.2f, mean %.1f'%(np.median(q),q.mean(),np.median(q4),q4.mean()),'(shot noise alone gives middle .69, mean 1)')
