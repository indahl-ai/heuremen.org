# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

HELD={'fez':{84,86,144},'kingston':{84,86,144},'marrakesh':{13,15,84,86,111,113,115,119,144}}
def out(chip,q): return q in HELD[chip.replace('ibm_','')]
def stop(chip,seats):
    bad=sorted(q for q in seats if out(chip,q))
    if bad: raise SystemExit('STOPPED: held seats in this count on %s: %s'%(chip,bad))
