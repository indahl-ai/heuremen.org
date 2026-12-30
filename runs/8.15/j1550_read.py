# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.

import pymupdf,json,re
d=pymupdf.open('~/work/check_l/light3/dl/astro-ph_0005599.pdf')
def chars(p):
    W=[]
    for b in p.get_text('rawdict',flags=0)['blocks']:
        for l in b.get('lines',[]):
            for s in l['spans']:
                for c in s['chars']:
                    o=ord(c['c']); t=str(o) if 1<=o<=8 else '9' if o==32 else '.' if o in(58,46) else '-' if o==65533 else c['c']; W.append((c['origin'][0],c['origin'][1],t))
    return W
def cells(row,gap=9):
    row=sorted(row); out=[]
    for x,y,t in row:
        if out and x-out[-1][2]<gap: out[-1][1]+=t; out[-1][2]=x
        else: out.append([x,t,x])
    return [(a,b) for a,b,c in out]
def table(pages):
    R={}
    for i in pages:
        W=chars(d[i]); ys=sorted({round(w[1],1) for w in W})
        for y in ys:
            mid=[w for w in W if abs(w[1]-y)<.6]; c=cells(mid); m=[re.search(r'(?<!\d)5[01]\d{3}\.\d{1,3}',t) for x,t in c]; k=[j for j,q in enumerate(m) if q]
            if not k or k[0]>3: continue
            n=re.match(r'\d{1,3}',''.join(t for x,t in c[:1]))
            if not n: print('NO NUMBER',i+1,y,c[:4]); continue
            up=[w for w in W if 1.5<y-w[1]<4.2]; dn=[w for w in W if 1.5<w[1]-y<4.2]
            R[int(n.group())]=dict(page=i+1,mjd=float(m[k[0]].group()),mid=[z for z in c[k[0]+1:]],up=cells(up),dn=cells(dn))
    return R
A=table(range(23,27)); B=table(range(27,31))
num=lambda t:(lambda m:float(m.group()) if m else None)(re.match(r'[+-]?\d+\.?\d*',t))
def cols(r):
    out=[]
    M=[(x,t) for x,t in r['mid']]
    for i,(x,t) in enumerate(M):
        if not re.match(r'[\d.]',t): continue
        nx=M[i+1][0] if i+1<len(M) else 999
        u=[b for a,b in r['up'] if x<a<nx and b.startswith('+')]; d_=[b for a,b in r['dn'] if x<a<nx and b.startswith('-')]
        out.append((x,t,num(u[0]) if u else None,num(d_[0]) if d_ else None))
    return out
rows=[]
for k in sorted(A):
    c=cols(A[k]); q=dict(n=k,mjd=A[k]['mjd'])
    fx=[z for z in cols(B[k]) if z[2] is not None] if k in B else []
    if fx: q['flux'],q['fu'],q['fd']=float(fx[0][1]),fx[0][2],fx[0][3]
    if len(fx)>2: q['disk'],q['pl']=float(fx[1][1]),float(fx[2][1])
    L=[z for z in c if z[0]>415 and '(' not in z[1] or 'f' in z[1]]
    E=[z for z in c if 415<z[0]<450]; N=[z for z in c if 465<z[0]<500]; W=[z for z in c if 508<z[0]<545]
    if E and W and re.match(r'\d',W[0][1]): q.update(E=num(E[0][1]),Eu=E[0][2],Ed=E[0][3],fixed='f' in E[0][1],N=num(N[0][1]),Nu=N[0][2],Nd=N[0][3],W=num(W[0][1]),Wu=W[0][2],Wd=W[0][3])
    rows.append(q)
if __name__=='__main__':
    print(len(A),len(B),'missing',sorted(set(range(1,210))-set(A)),sorted(set(range(1,210))-set(B)),'| rows with a line',sum('W' in q for q in rows),'with flux',sum('flux' in q for q in rows))
    json.dump(rows,open('~/work/check_l/light3/iron/j1550.json','w'))
    f=lambda v:'-' if v is None else '%g'%v
    for q in rows: print(q['n'],'%.3f'%q['mjd'],'X %s'%f(q.get('flux')),'disk %s pl %s'%(f(q.get('disk')),f(q.get('pl'))),('E %.2f%s +%s %s | N %.2f +%s %s | EW %.0f +%s %s'%(q['E'],' fixed' if q['fixed'] else '',f(q['Eu']),f(q['Ed']),q['N'],f(q['Nu']),f(q['Nd']),q['W'],f(q['Wu']),f(q['Wd']))) if 'W' in q else 'no line fit printed')
