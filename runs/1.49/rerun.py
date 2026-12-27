"""Reads garnet_add.npz with the scorer that was sealed before the run, and prints RESULT.txt again. No account, no cost."""
import sys,types,json,numpy as np
sys.dont_write_bytecode=True
import garnet_add as g
z=np.load('garnet_add.npz'); C={tuple(json.loads(k)):np.stack([z[k][:g.HALF].sum(0),z[k][g.HALF:g.HALF*2].sum(0)]) for k in z.files}
g.analyze(C,print)
