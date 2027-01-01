# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.


import sys
mhz=lambda x:20+(x-98.35)*40/(160.52-98.35)
T={}
for l in open(sys.argv[1]):
    f=l.split()
    if f and f[0]=='tick': T[float(f[1])]=float(f[2])
per=(T[20]-T[30])/10
ns=lambda y:30-(y-T[30])/per
print('arXiv:2310.04200, figures 3a and 4c')
print('axis marks read back (ns):',', '.join('%g -> %.2f'%(k,ns(v)) for k,v in sorted(T.items())))
print('kind   step  spacing MHz (half bar)  time ns (half bar)  1/spacing  1/step')
n=ok=0; d=[]; out=[]
for l in open(sys.argv[1]):
    f=l.split()
    if not f or f[0][0]=='#': continue
    if f[0]=='tick': continue
    if f[0]=='strength':
        print('strength %5s  photons %5s (drive squared %7.1f)  %s'%(f[1],f[2],float(f[1])**2,f[3])); continue
    m=mhz(float(f[2])); t=ns(float(f[3])); dm=float(f[4])*40/62.17
    lo,hi=1000/(m+dm),1000/(m-dm); n+=1; ok+=lo<=t<=hi
    if f[0]=='first': d.append(1000/m-t)
    if not lo<=t<=hi: out.append('%s %.1f MHz %.2f ns (allowed %.2f to %.2f), out by %.3f'%(f[0],m,t,lo,hi,max(lo-t,t-hi)))
    dt='(%.2f)'%(float(f[5])/per) if f[5]!='-' else '     '
    st='%.1f'%(1000/float(f[1])) if f[1]!='-' else '-'
    print('%-6s %3s   %5.1f (%.1f)   %5.2f %s   %5.1f   %s'%(f[0],f[1],m,dm,t,dt,1000/m,st))
print('times inside the range that the spacing bars allow: %d of %d'%(ok,n))
print('largest miss of the four check marks: %.3f ns, so treat anything out by about that much as on the edge'%max(abs(ns(v)-k) for k,v in T.items()))
print('outside:',*out,sep='\n  ')
print('first returns sooner than one over the gap by %.2f to %.2f ns'%(min(d),max(d)))
