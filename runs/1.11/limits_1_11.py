# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import sys,os,inspect,json,multiprocessing as mp,numpy as np
sys.dont_write_bytecode=True; H=os.path.dirname(os.path.abspath(__file__)); os.chdir(H); sys.path.insert(0,H)
import full_empty as F
sl=inspect.getsource(F.lev); sl2=sl.replace(' if sep[x]>3','') if 'pul' in (sys.argv[1] if len(sys.argv)>1 else 'none') else sl; assert sl2!=sl or 'pul' not in (sys.argv[1] if len(sys.argv)>1 else 'none'); exec(compile(sl2,'lev','exec'),F.__dict__)
M=(sys.argv[1] if len(sys.argv)>1 else 'none'); s=inspect.getsource(F.T.one); n0=s
if 'sig' in M: s=s.replace('abs(T0[w])>.15 and ','')
if 'sep' in M: s=s.replace('and sep[w]>3 ','') if 'abs(T0[w])>.15' in s else s.replace('sep[w]>3 and ','')
if 'four' in M: s=s.replace('if g.sum()>=4','if g.sum()>=1')
s=s.replace(' if sep[q]>3','') if 'pul' in M else s; s=s.replace('if len(W)<10 or not N','if not N') if 'ten' in M else s; assert M=='none' or s!=n0; exec(compile(s,'patched','exec'),F.T.__dict__)
if __name__=='__main__':
    print('>> LIMITS in the page count: starting signal over 0.15 of full, 0 and 1 apart by more than 3, at least 4 touching neighbors')
    rows=[(r['chip'],r['run']) for r in json.load(open('turn_equation_rows.json'))]
    with mp.Pool(3) as p: X=dict(zip(rows,p.map(F.lev,rows,chunksize=4)))
    u=[r for r,x in X.items() if x and x[2]<.05]; t={r:X[r][4][0]['touching'] for r in u if X[r][4] and 'touching' in X[r][4][0]}
    print('>> 1.11 limits off:',M,'| usual way %d of %d, runs under 5 in 100 %d | the others %s | no turn: %s | neighbors a run, fewest %d'%(sum(v[2]<0 for v in t.values()),len(t),len(u),[(*r,round(v[2],2),v[0]) for r,v in t.items() if v[2]>=0],['%s %s'%r for r in u if r not in t],min(v[0] for v in t.values())))
