# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
None
import os,sys,numpy as np,collections
os.environ['HELD']=sys.argv[1]; sys.argv=['x']; sys.path.insert(0,'~/work/check_c/last_ride/logic/ll87'); import own87 as O
R,nb=O.rows(); g=np.random.default_rng(10); ci=lambda v:np.percentile(np.median(np.array(v)[g.integers(0,len(v),(4000,len(v)))],1),[2.5,97.5]).round(2); print('SET-ASIDE OUT' if os.environ['HELD']=='1' else 'EVERY SEAT IN')
for c in('fez','kingston','marrakesh'):
    X=[x for x in R if x[0]==c and x[1]=='39']; t=np.array([x[3] for x in X]); e=np.array([x[4] for x in X]); z=t/e; nr=np.array([min(O.D[x[2],m] for m in x[6]) for x in X])
    print(f'{c} n {len(t)} | middle signed {np.median(t):+.2f} {ci(t)} middle size {np.median(abs(t)):.2f} | minus {np.mean(t<0):.2f}; past 3 errors: minus {(z<=-3).sum()} plus {(z>=3).sum()}, plus names',[(x[2],round(float(x[3]),1),round(float(x[4]),1)) for x in X if x[3]/x[4]>=3])
    b=[x for x in X if abs(x[3])>10]; print('    over 10:',len(b),'past 3 errors',sum(abs(x[3])>3*x[4] for x in b),'| not past:',[(x[2],round(float(x[3]),1),round(float(x[4]),1)) for x in b if abs(x[3])<=3*x[4]],'| over 8.5',sum(abs(x[3])>8.5 for x in X),'over 11.5',sum(abs(x[3])>11.5 for x in X),'| distance of the over-10 from a pulsed one',dict(collections.Counter(np.round([min(O.D[x[2],m] for m in x[6]) for x in b],0))))
    f=[x for x in R if x[0]==c and x[1]!='39' and min(O.D[x[2],m] for m in x[6])>4]; tf=np.array([x[3] for x in f]); print(f'    more than 4 places from any pulsed one, five other pulsed sets: {len(f)} readings, middle {np.median(tf):+.3f} {ci(tf)}, past 3 errors {sum(abs(x[3])>3*x[4] for x in f)}, over 1 degree and past 3 errors',[(x[1],x[2],round(float(x[3]),1)) for x in f if abs(x[3])>3*x[4] and abs(x[3])>1])
