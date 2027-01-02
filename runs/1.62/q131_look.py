# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
from link_1_62 import *
B=os.path.expanduser('~/repo/papers/findings/recount_2.31/ibm_zz_points.txt'); cur=None; Z={}
for l in open(B):
    w=l.split()
    if not w or w[0]=='#' : continue
    if w[0]=='record': cur=Z.setdefault((w[1],w[2]),{})
    elif w[0]!='#' and w[0].isdigit(): cur[int(w[0]),int(w[1])]=float(w[2])
for (c,s),d in sorted(Z.items()):
    if c=='kingston' and '20261004'<=s[:8]<='20261009': print('IBM record',s,{k:round(v*1e6,1) for k,v in d.items() if 131 in k},'kHz; degrees per 2.18 us',{k:round(v*1e3*2.18*360,1) for k,v in d.items() if 131 in k},'| q69',{k:round(v*1e3*2.18*360,1) for k,v in d.items() if 69 in k})
for r in (1191,1201):
    m=json.load(open(R+'ibm_kingston/run%d_meta.json'%r))
    for c in m['circuits']:
        if c['key'] in('D01|X','D02|X','D04|X','D11|X','K1|X','K2|X','S11|X'): print(r,c['key'],c.get('pre_waits_realized_us'),c['start'],[l.get('wait_just_before_realized_us') for l in c['looks']],c['plain'][:330])
for r in RUNS['kingston']:
    q,p,S,E,sep=angles('kingston',r); i=q.index(131); z,L,_=load('kingston',r); f0,f1=(z['%s__L%d'%(f,L[f])][:,i] for f in('F0','F1')); mid=(f0.mean()+f1.mean())/2; h=(f1.mean()-f0.mean())/2; u=lambda a:((a-mid)*h.conj()).real/abs(h)**2
    print(r,'separation %.2f'%sep[i],'set to 0 read as 1: %.3f, set to 1 read as 0: %.3f'%((u(f0)>0).mean(),(u(f1)<0).mean()),'start angle 0 waits %.0f size %.2f'%(np.degrees(np.angle(S['T0'][i])),abs(S['T0'][i])),'| plain waits size',{t:round(float(abs(S[t][i])),2) for t in('T10','T20','T30','T60')},'| lone arms D0',[round(float(np.degrees(np.angle(S['D0%d'%k][i])))) for k in(1,2,4)],'D1',[round(float(np.degrees(np.angle(S['D1%d'%k][i])))) for k in(1,2,4)],'| q130 sep %.1f q132 sep %.1f'%(sep[q.index(130)],sep[q.index(132)]))
