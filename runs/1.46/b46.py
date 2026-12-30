# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
None
import math,os,re
P=os.path.expanduser('~/work/check_m/last_ride/s2/bar_out.txt'); D={}
for l in open(P):
    m=re.match(r'(\S+) nobar layers (\d+) lit ([\d.]+) unlit ([\d.]+)',l)
    if m: a,b=float(m[3])-.25,float(m[4])-.25; D[m[1],int(m[2])]=(-math.log(max(a,.005)/max(b,.005)),float(m[3]),a<.005)
for p in('15-16','95-104'): print(f"{p}: damage at 10 layers {D[p,10][0]:.2f}, at 45 layers {D[p,45][0]:.2f} | 45 over 10: {D[p,45][0]/D[p,10][0]:.1f} (1 is stopped, 4.5 is never stopping) | lit signal at 45 {D[p,45][1]:.3f}, floor .250"+(' | AT THE FLOOR, so the 45 damage is only the most this ruler can read' if D[p,45][2] else ''))
