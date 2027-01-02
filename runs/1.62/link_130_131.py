# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import glob,json,os,sys
B=sys.argv[1] if len(sys.argv)>1 else os.path.expanduser('~/repo/the_show/runs/2026-10-31-darkwave-clock')
last=None
for f in sorted(glob.glob(B+'/day_*_ibm_kingston/*prop*.json')):
    try: P=json.load(open(f))
    except Exception: continue
    P=P.get('properties',P) if isinstance(P,dict) else {}
    zz=[g['value'] for g in P.get('general',[]) if g['name'] in('zz_130131','zz_131130')]
    ge=sorted({(g['gate'],p['value']) for g in P.get('gates',[]) if sorted(g['qubits'])==[130,131] for p in g['parameters'] if p['name']=='gate_error'})
    now=(tuple(round(v*1e6,3) for v in zz),tuple(ge)); day=os.path.basename(os.path.dirname(f))[4:12]
    if now!=last: print(day,'link 130-131, kHz:',list(now[0]),'gate error:',[(a,round(b,4)) for a,b in now[1]])
    last=now; end=day
print('last record read',end)
