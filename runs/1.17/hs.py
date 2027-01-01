# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
import os,numpy as np
ON=os.environ.get('HELD')=='1'
def held(c):
    return ({84,86,144}|({13,15,111,113,115,119} if 'marrakesh' in c else set())) if ON else set()
def keep(S,c): h=held(c); return np.array([s not in h for s in S])
