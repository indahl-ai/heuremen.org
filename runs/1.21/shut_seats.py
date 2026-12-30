# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
None
EVERY={84,86,144}; MORE={'ibm_marrakesh':{13,15}}
CHIPS={'ibm_fez','ibm_kingston','ibm_marrakesh'}
def is_open(chip,q):

    chip=chip if chip.startswith('ibm_') else 'ibm_'+chip
    if chip not in CHIPS: raise ValueError('shut_seats: unknown chip '+chip)
    return int(q) not in EVERY|MORE.get(chip,set())
