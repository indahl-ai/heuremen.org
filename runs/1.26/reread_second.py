# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import sys,os,inspect
sys.dont_write_bytecode=True; P=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,P)
import repeats_all_runs as RA; S=RA.S
if 1:
    s=inspect.getsource(S.turns); assert s.count('rate=s/l')==1; exec(compile(s.replace('rate=s/l','rate=0*s'),'patched','exec'),S.__dict__)
if __name__=='__main__':
    src=open(P+'/who_alone.py').read(); sys.argv=[P+'/who_alone.py']; exec(compile(src,P+'/who_alone.py','exec'),{'__name__':'__main__','__file__':P+'/who_alone.py'})
