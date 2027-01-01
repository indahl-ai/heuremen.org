# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.


import pymupdf,sys,random,statistics as S
print('arXiv:2602.12773, figure 6, page 8')
p=pymupdf.open(sys.argv[1])[7]; D=p.get_drawings()
X=lambda x:(x-237.02)*10/(256.05-237.02)
Y={'energy life':lambda y:(121.3-y)*50/(121.3-106.39),'echo life':lambda y:(212.2-y)*100/(212.2-193.45)}
def rk(v):
    o=sorted(range(len(v)),key=lambda i:v[i]); r=[0]*len(v); i=0
    while i<len(o):
        j=i
        while j+1<len(o) and v[o[j+1]]==v[o[i]]: j+=1
        for k in range(i,j+1): r[o[k]]=(i+j)/2
        i=j+1
    return r
def rho(a,b): return S.correlation(rk(a),rk(b))
for name,c in (('energy life','0.12'),('echo life','1.0,')):
    q=[((d['rect'].x0+d['rect'].x1)/2,(d['rect'].y0+d['rect'].y1)/2) for d in D if d['type']=='fs' and len(d['items'])==8 and round(d['rect'].width,1)==3.2 and str(d['fill']).startswith('('+c)]
    x=[round(X(a),2) for a,b in q]; y=[Y[name](b) for a,b in q]; r=rho(x,y)
    print(name,len(q),'middle %.0f'%S.median(y),'rank link with distance %+.2f'%r)
    for seed in (1,2):
        R=random.Random(seed); z=y[:]; n=0
        for _ in range(10000): R.shuffle(z); n+=abs(rho(x,z))>=abs(r)
        print('  shuffles at least this strong, either way: %d of 10000 (seed %d)'%(n,seed))
    for lo,hi in ((0,10),(10,20),(20,30)):
        g=[b for a,b in zip(x,y) if lo<=a<hi]; print('  %d to %d mm: %d qubits, middle %.0f, from %.0f to %.0f'%(lo,hi,len(g),S.median(g),min(g),max(g)))
