# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
"""1.11, every run in: the filed count's own reader (checks/reads_seat/look_up_jumps/full_empty.py, lev), first with runs 901 to 903 out as filed, then with everybody. ".2 to 1 in 100" is counted as filed, on the rounded share: .15 to 1.05; the exact .2 to 1 is beside it. Defined after the data.
REPRODUCE: ~/repo/qvenv/bin/python -W ignore -B empty_all.py > empty_all_out.txt"""
import sys,os,json,multiprocessing as mp,numpy as np
H=os.path.expanduser('~/repo/checks/reads_seat/look_up_jumps'); os.chdir(H); sys.path.insert(0,H); import full_empty as F
if __name__=='__main__':
    print(__doc__); rows=[(r['chip'],r['run']) for r in json.load(open('turn_equation_rows.json'))]
    with mp.Pool(8) as p: X=dict(zip(rows,p.map(F.lev,rows,chunksize=4)))
    new=lambda r:str(r[1]) in('901','902','903') and r[0] in('fez','pittsburgh'); tt=lambda x:x[4][0]['touching'][2] if x[4] and 'touching' in x[4][0] else None
    for lab,K in(('901 to 903 OUT, as filed',[r for r in rows if not new(r)]),('EVERY RUN IN',rows)):
        R=[(r,X[r]) for r in K if X[r]]; s=np.array([x[2] for _,x in R]); e=[(r,x) for r,x in R if x[2]<.05]; T=[(r,tt(x)) for r,x in e if tt(x) is not None]
        print('\n%s: runs read %d, no first-pulse arm or turn %s | under 5 in 100: %d | .2 to 1 in 100, rounded: %d; exact: %d'%(lab,len(R),[r for r in K if not X[r]] or 0,len(e),((s>=.0015)&(s<.0105)).sum(),((s>=.002)&(s<=.01)).sum()))
        print('   turned the usual way: %d of %d under 5 in 100 | %d of %d with every run | the others: %s'%(sum(t<0 for _,t in T),len(T),sum((tt(x) or 0)<0 for _,x in R),sum(tt(x) is not None for _,x in R),[(*r,round(float(tt(x)),2)) for r,x in R if tt(x) is not None and tt(x)>=0]))
        print('   no turn to check: %s'%[r for r,x in R if tt(x) is None]); print('   5 in 100 or more: %s'%[(*r,round(100*float(x[2]),1)) for r,x in R if x[2]>=.05])
        q=lambda x:(x[2]>=.0015)&(x[2]<.0105); U=[tt(x) for _,x in R if q(x) and tt(x) is not None]; print('   among the .2 to 1 runs alone: usual way %d of %d'%(sum(u<0 for u in U),len(U)))
    print('\nTHE SIX, by name'); [print('  ',*r,'first pulse reads 1 on %.2f in 100 | next-door turn a pulse %s'%(100*X[r][2],tt(X[r]))) for r in rows if new(r) and X[r]]
