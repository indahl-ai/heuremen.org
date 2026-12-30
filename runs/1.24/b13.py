# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
None
import sys,os
p=os.path.expanduser('~/work/check_m/last_ride/h03/turns.py'); s=open(p).read(); a="    for a,b_ in x.items(): tot"
assert s.count(a)==1
add='''    for cut in (15,30):
        big=ok&(abs(8*k)>cut)&(abs(8*k)>3*8*ek)&(e<20); b2=ok&(abs(4*k)>cut)&(eb<20); print('   CLEAR called over %d: day two land %d of %d, no light %d | undo 4: land %d of %d, not undone %d | faint (error 20 or more) %d | miss over 10 deg among clear %d'%(cut,(land&big).sum(),big.sum(),((abs(wr(t))<2*e)&big).sum(),(back&b2).sum(),b2.sum(),(still&b2).sum(),(ok&(e>=20)).sum(),(big&(abs(d)>10)).sum()))
'''
for m in('all','held'):
    sys.argv=[p,m]; print('=====',m); exec(compile(s.replace(a,add+a),p,'exec'),{'__name__':'__main__','__file__':p})
