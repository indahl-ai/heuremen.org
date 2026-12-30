# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
None
import hashlib,os,re
B=os.path.expanduser('~/repo/'); P=B+'papers/findings/disco_holes/'; J=os.path.expanduser('~/work/second check/j1820_2019/'); h=lambda f:hashlib.sha256(open(f,'rb').read()).hexdigest()
W={P+'PLAN_J1820_2019.md':'49f5f43b09cf77540337cceebca21ec7f30d67f22544f64d225b9572a7048133',P+'PLAN_J1820_2019_ADDENDUM1.md':'e1b7a3c0fafea1d3211c3eb6e0e372a343950ec291f368e4b5e7e1ab11b9bba4',
J+'maker/pull_local.py':'ac08edaa9509bd40dc442cb5272cebb8187fae541dc257a65dfc1622c4e16e72',P+'j1820/j1820/make.py':'fc510089734d33070c0e0e826bc4b6b2934b21af5370018036a550f3e6e17e65',P+'j1820/climbs.py':'77176fea492e60bb509c1e2259c6fcdfd598b9413ab59bd4b1704e6e9027ff43',B+'DISCO/holes/ah35_pitch.py':'d7fc976d6bf3f0f6c06008a228f1bd3a9cc1517af51c96ef69d3f35aba5ce90e',B+'DISCO/holes/ah35_pitch_widen.json':'374262232e0b16eaa8b7b22d86b1a2d56d53897a29755eb34e2ca87c1cee5b45'}
for f,s in W.items(): print('SAME' if h(f)==s else 'DIFFERS',f.replace(os.path.expanduser('~'),'~'))
assert all(h(f)==s for f,s in W.items()),'STOP'
