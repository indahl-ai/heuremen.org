# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
from second_reader import *
U=[]; C=('fez','kingston','marrakesh')
def add(nm,c,S,lit,r):
    d=links(lit); t,e=turn(r,8)
    for i,q in enumerate(S): U.append((nm,c,q,t[i]/8,e[i]/8,d[q],min(sites(q,m) for m in lit)))
for c in C:
    for K in (1,10): S,lit,r=control(c,K); add('q0 alone' if K==1 else 'ten pulsed',c,S,lit,r)
    f=A+'reach_run/'; j=json.load(open(f+'job_reach_ibm_%s.json'%c)); z=np.load(f+'raw_reach_ibm_%s.npz'%c)
    for k,l in enumerate(j['info']['layouts']): add('around q%s'%l['centre'],c,l['S'],l['E'],read(z,j['meta'],len(l['S']),lambda m:(m['mode'],m['N'],m['setting'][0]) if m['layout']==k else None))
p3=lambda x:abs(x[3])>3*x[4]; loud=lambda x:p3(x) and abs(x[3])>=3; name=lambda x:'%s q%d, %s: %.1f degrees a pulse, error %.2f, %d links, %.1f sites'%(x[1],x[2],x[0],-x[3],x[4],x[5],x[6])
three=[x for x in U if x[0].startswith('around')]; four=[x for x in three if x[5]==4]; far=[x for x in three if x[5]>=7]
print('1.20, the three layouts around one qubit\n  four links away: %d of %d past three errors. Seven or more: %d of %d'%(sum(map(p3,four)),len(four),sum(map(p3,far)),len(far)))
print('  the ten largest at four links, the usual way counts as plus'); [print('    ',name(x)) for x in sorted(four,key=lambda x:-abs(x[3]))[:10]]
one=[x for x in U if x[0]=='q0 alone' and x[5]>=6]; print('\n1.21, q0 alone, six links or more')
for c in C: v=[x for x in one if x[1]==c]; print('  %s: %d of %d past three errors'%(c,sum(map(p3,v)),len(v))); [print('    ',name(x),'| %.0f degrees in eight pulses, error %.0f'%(abs(8*x[3]),8*x[4])) for x in v if p3(x)]
o=[x for x in U if x[0]!='q0 alone' and x[5]>=6]; near=[x for x in o if x[6]<=2.5]; away=[x for x in o if x[6]>2.5]
print('\n1.21, the other four layouts, six links or more')
for nm,v in (('within about two sites in a straight line',near),('farther than that',away)): print('  %s: %d of %d turned 3 degrees a pulse or more and past three errors, %d of %d past three errors at any size'%(nm,sum(map(loud,v)),len(v),sum(map(p3,v)),len(v)))
print('  the near ones, every reading'); [print('    ',name(x)) for x in sorted(near,key=lambda x:-abs(x[3]))]
print('  the farther ones past three errors'); [print('    ',name(x)) for x in sorted(away,key=lambda x:-abs(x[3])) if p3(x)]
