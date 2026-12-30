# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
None
s=open('signs.py').read().split("for p,t in (")[0]; exec(s)
exec("def cut("+open('~/work/seat/field/patch.py').read().split("def cut(")[1].split("def table(")[0]); B=cut(0,0)
for q in range(156):
    if B[q] is None: B[q]=B[min(nb[q])]
for p,t in ((5,'q0 alone'),(4,'ten lit')):
    for a,b in itertools.combinations(C,2):
        qs=[q for q in range(156) if (a,q,p) in RW and (b,q,p) in RW and q not in HELD[a]|HELD[b] and any(B[i]==B[q] for i in LIT[p])]; f=lambda c:{q for q in qs if abs(RW[c,q,p][0])>=1 and abs(RW[c,q,p][0])>3*RW[c,q,p][1]}
        A_,B_=f(a),f(b); n=len(qs); k=len(A_&B_); P_=sum(comb(len(A_),i)*comb(n-len(A_),len(B_)-i) for i in range(k,min(len(A_),len(B_))+1))/comb(n,len(B_)); bad=[(q,round(float(RW[a,q,p][0]),1),round(float(RW[b,q,p][0]),1)) for q in A_&B_ if RW[a,q,p][0]*RW[b,q,p][0]<0]
        print(t,a,b,'seats in lit patches %d, turned %d and %d, both %d, luck gives %.1f, P %.5f'%(n,len(A_),len(B_),k,len(A_)*len(B_)/n,P_),'opposite sign:',bad)
