import os,sys
ON=os.environ.get('HELD','1')
if ON not in('0','1'): sys.exit('hs.py stopped: HELD is %r. Use HELD=0 to keep every qubit in, HELD=1 to leave the held ones out.'%ON)
ON=int(ON)
HELD={'fez':[84,86,144],'kingston':[84,86,144],'marrakesh':[13,15,84,86,111,113,115,119,144]}
def held(c): return HELD.get(c,[]) if ON else []
