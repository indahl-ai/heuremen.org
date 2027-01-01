# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import os,sys,json,numpy as np
src=open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'weaker_qubit.py')).read(); exec(src[:src.index('R=[]')])
for seed in(5,6):
  print('\nSEED %d'%seed); g=np.random.default_rng(seed); out=[]
  for c in('fez','kingston','marrakesh'):
      j=json.load(open(A+'control_run/job_ibm_%s.json'%c)); z=np.load(A+'control_run/raw_ibm_%s.npz'%c); S=j['S']; P=[tuple(p) for p in j['pairs']]; print(c,'job submitted',j['submitted'],'| arms by pulses',sorted({(m['arm'],m['N'],m['K']) for m in j['meta'] if m['arm'] in'SP'}))
      for N in(2,4):
          s={};t={}
          for k,m in enumerate(j['meta']):
              if m['N']!=N or m['K']!=39 or m['arm'] not in('S','P') or m['mode'][0] not in'DM': continue
              a=z['fin_%d'%k]
              if m['arm']=='S': s.setdefault((m['mode'][0],AX[m['setting']]),[]).append(signs(a,117) if a.shape[1]==15 else signs(a,156)[:,S])
              else: t.setdefault(m['mode'][0],{}).setdefault(m['setting'],[]).append(signs(a,96))
          if not s or not t: print('  no pair or lone arm at',N); continue
          s={k:np.concatenate(v) for k,v in s.items()}; lone_=[(np.array([s[w,0].mean(0),s[w,1].mean(0)]),len(s[w,0])) for w in'DM']; two=[parity({q:np.concatenate(v) for q,v in t[w].items()}) for w in'DM']
          for i,(a,b) in enumerate(P):
              def k2(d=0):
                  f=lambda x,n:np.clip(x+d*g.normal(size=x.shape)*np.sqrt((1-x**2)/n),-1,1); e=[size2(f(x[0][:,i:i+1],x[1]),x[1]/(1+d)) for x in two]; return float(np.sqrt(max(e[1][0],0)/max(e[0][0],1e-9)))
              def k1(q,d=0):
                  u=S.index(q); f=lambda x,n:np.clip(x+d*g.normal(size=x.shape)*np.sqrt((1-x**2)/n),-1,1); e=[size1(f(x[0][:,u:u+1],x[1]),x[1]/(1+d)) for x in lone_]; return float(np.sqrt(max(e[1][0],0)/max(e[0][0],1e-9)))
              r=[(k2(1),k1(a,1),k1(b,1)) for _ in range(1500)]; gap=np.percentile([x[0]-min(x[1:]) for x in r],97.5); out.append((c,N,a,b,k2(),k1(a),k1(b),gap<0,np.percentile([x[0] for x in r],(2.5,97.5)),np.percentile([x[1+(k1(b)<k1(a))] for x in r],(2.5,97.5))))
  for N in(2,4):
      V=[r for r in out if r[1]==N and r[7]]; print('\n%d pulses: pair under its weaker qubit past the 95%% range: %d of %d (about %.1f by chance)'%(N,len(V),sum(r[1]==N for r in out),.025*sum(r[1]==N for r in out)))
      for r in V: print('  %s q%d-q%d pair %.2f [%.2f, %.2f] | alone %.2f %.2f, weaker [%.2f, %.2f]'%(r[0],r[2],r[3],r[4],*r[8],r[5],r[6],*r[9]))
