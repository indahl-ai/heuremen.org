# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import json,os,sys
import numpy as np
F=sys.argv[1].rstrip('/')+'/'; A=F+'arxiv_one_readout/'; LATER=(('31 Oct',F+'the_show/runs/2026-10-31-keystone/'),('17 Nov',F+'yo_school/research/kick_today/code/'))
J=lambda p:json.load(open(p)); AX=dict(XX=0,YY=1,X=0,Y=1)
def signs(a,n): return 1.-2*np.unpackbits(a,axis=1)[:,::-1][:,:n]
def lone(c,S,E):
    ""
    L=[('control','control_run/%sjob_ibm_X',lambda m:m['arm']=='S' and m['K']==39),('0 or 1, kept in 0','deciding_run/%sjob_ibm_X',lambda m:m['mode'] in('D','M0')),('0 or 1, second run','deciding_runs/%sjob_excitation_ibm_X',lambda m:m['mode'] in('D0','M0')),('no echo','dd_run/%sjob_dd_ibm_X',lambda m:m['dd']=='off'),('light levels again','dose_repeat/%sjob_ibm_X',lambda m:m['arm']=='S' and m['K']==39),('pulse length','length_run/%sjob_ibm_X',lambda m:m['arm']=='S' and m['length']=='L1')]
    o=[]
    for name,f,ok in L:
        p=A+(f%'').replace('X',c)+'.json'
        if not os.path.exists(p): continue
        j=J(p); i=j.get('info',{}); assert (j.get('E') or i['E'])==E or set(j.get('E') or i['E'])==set(E); assert (j.get('S') or i['S'])==S; z=np.load(A+(f%'').replace('job_','raw_').replace('X',c)+'.npz'); B={}
        for k,m in enumerate(j['meta']):
            if m.get('N')!=4 or not ok(m): continue
            a=z['fin_%d'%k]; x=signs(a,117) if a.shape[1]==15 else signs(a,156)[:,S]; B.setdefault((m['mode'][0],AX[m.get('setting') or m.get('quad') or m.get('basis')]),[]).append(x)
        B={k:np.concatenate(v) for k,v in B.items()}; o.append((name,[(np.array([B[w,0].mean(0),B[w,1].mean(0)]),len(B[w,0])) for w in'DM']))
    return o
def parity(d): return np.array([(d[s][:,0::2]*d[s][:,1::2]).mean(0) for s in('XX','YY','XY','YX')]),len(d['XX'])
def tied(c):
    ""
    o=[]; j=J(A+'control_run/job_ibm_%s.json'%c); z=np.load(A+'control_run/raw_ibm_%s.npz'%c); n=2*len(j['pairs'])
    for cp in(0,1): o.append([parity({m['setting']:signs(z['fin_%d'%k],n) for k,m in enumerate(j['meta']) if m['arm']=='P' and m['N']==4 and m['mode'][0]==w and m['copy']==cp}) for w in'DM'])
    for d in('control_run','pairs_repeat'):
        for cp in(0,1):
            q=J(A+d+'/pairsjob_ibm_%s_copy%d.json'%(c,cp)); z=np.load(A+d+'/pairsraw_ibm_%s_copy%d.npz'%(c,cp)); assert q['pairs']==j['pairs']; order=[x for p in q['pairs'] for x in p]; st={m['state']:z['c_%d'%k][:,order].mean(0) for k,m in enumerate(q['meta']) if m['arm']=='CAL'}; zero,step=st['0'],st['1']-st['0']
            read=lambda a:np.where(((a[:,:n]-zero)*np.conj(step)).real/abs(step)**2>.5,-1.,1.)
            o.append([parity({m['setting']:read(z['fin_%d'%k]) for k,m in enumerate(q['meta']) if m['arm']=='P' and m['N']==4 and m['K']==39 and m['mode'][0]==w}) for w in'DM'])
    return [tuple(p) for p in j['pairs']],o
def later(d,c,S,P):
    j=J(d+'job_keystone_ibm_%s.json'%c); assert j['S']==S and [tuple(p) for p in j['pairs']]==P; z=np.load(d+'raw_keystone_ibm_%s_C.npz'%c); n=2*len(P)
    g={(k[1],k[2]):signs(z['fin_%d'%i],117) for i,k in enumerate(j['keys_cal']) if k[3]==4}; one=[('run C',[(np.array([g[w,'X'].mean(0),g[w,'Y'].mean(0)]),len(g[w,'X'])) for w in'DM'])]; two=[]
    for l in'AB':
        z=np.load(d+'raw_keystone_ibm_%s_%s.npz'%(c,l)); two.append([parity({k[2]:signs(z['fin_%d'%i],n) for i,k in enumerate(j['keys']) if k[0]=='P' and k[1]==w}) for w in'DM'])
    return one,two
size1=lambda v,n:(v**2).sum(0)-(1-v**2).sum(0)/n
size2=lambda e,n:(e[0]-e[1])**2+(e[2]+e[3])**2-(1-e**2).sum(0)/n
def kept(runs,size):
    a,b=[np.mean([size(*r[w]) for r in runs],0) for w in(0,1)]; return np.sqrt(np.maximum(b,0)/np.maximum(a,1e-9)),np.sqrt(np.maximum(a,0))
R=[]
for c in('fez','kingston','marrakesh'):
    j=J(A+'control_run/job_ibm_%s.json'%c); S,E=j['S'],j['E']; at={q:i for i,q in enumerate(S)}; L=lone(c,S,E); P,T=tied(c); sets={'21 and 22 Oct':(L,T)}
    for dt,d in LATER:
        if os.path.exists(d+'job_keystone_ibm_%s.json'%c): sets[dt]=later(d,c,S,P)
    print('%s: October lone-qubit runs: %s'%(c,', '.join('%s (%d shots an axis)'%(n,r[0][1]) for n,r in L)))
    for dt,(l,t) in sets.items():
        k1,w1=kept([r for _,r in l],size1); k2,w2=kept(t,size2)
        for i,(a,b) in enumerate(P): R.append(dict(c=c,p=(a,b),dt=dt,pair=k2[i],a=k1[at[a]],b=k1[at[b]],wait=w2[i],w1=min(w1[at[a]],w1[at[b]])))
pick=[(r['c'],r['p']) for r in R if r['dt'][:2]=='21' and r['a']*r['b']<.9]
print('\nThe same 39 qubits were pulsed in every run. Picked by the October lone-qubit readings, both kept shares multiplied under 0.90: %d of 144 pairs. Kept by the pair | by its weaker qubit alone | by the other one'%len(pick))
for c,p in sorted(pick,key=lambda x:next(r['pair'] for r in R if (r['c'],r['p'])==x)):
    for r in R:
        if (r['c'],r['p'])==(c,p): w=r['a']<=r['b']; print('  %-9s q%d and q%d, %-13s pair %.2f | q%d alone %.2f | q%d alone %.2f%s'%(c,*p,r['dt'],r['pair'],p[0] if w else p[1],min(r['a'],r['b']),p[1] if w else p[0],max(r['a'],r['b']),'   FAINT' if r['wait']<.3 or r['w1']<.2 else ''))
print('\nMiddle miss, pair against three guesses')
for dt in('21 and 22 Oct','31 Oct','17 Nov'):
    for name,f in(('picked pairs',lambda r:(r['c'],r['p']) in pick),('picked pairs, faint ones out',lambda r:(r['c'],r['p']) in pick and r['wait']>=.3 and r['w1']>=.2),('every pair',lambda r:True)):
        V=[r for r in R if r['dt']==dt and f(r)]; k=np.array([r['pair'] for r in V]); a=np.array([r['a'] for r in V]); b=np.array([r['b'] for r in V]); m=lambda x:np.median(abs(k-x)); w=np.minimum(a,b); print('  %-13s %-29s %3d pairs: weaker qubit %.3f | both multiplied %.3f | keeps everything %.3f | within 0.10 of the weaker qubit: %d of %d'%(dt,name,len(V),m(w),m(a*b),m(1),(abs(k-w)<=.10).sum(),len(V)))
print('\nThe pairs not picked: how many kept at least 0.90 and at most 1.10')
for dt in('21 and 22 Oct','31 Oct','17 Nov'):
    V=[r for r in R if r['dt']==dt and (r['c'],r['p']) not in pick]; U=[r for r in V if r['wait']>=.3 and r['w1']>=.2]; out=[r for r in U if not .9<=r['pair']<=1.1]
    print('  %-13s %d of %d readable, %d more too faint to read | outside: %s'%(dt,len(U)-len(out),len(U),len(V)-len(U),', '.join('%s q%d and q%d %.2f (q%d alone %.2f, q%d alone %.2f)'%(r['c'],*r['p'],r['pair'],r['p'][0],r['a'],r['p'][1],r['b']) for r in out)))
