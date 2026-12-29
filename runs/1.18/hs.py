ON=1
HELD={'fez':[84,86,144],'kingston':[84,86,144],'marrakesh':[13,15,84,86,111,113,115,119,144]}
def held(c): return HELD.get(c,[]) if ON else []
