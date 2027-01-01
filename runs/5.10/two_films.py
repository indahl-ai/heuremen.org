# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import re,sys,pymupdf,numpy as np
pymupdf.TOOLS.mupdf_display_errors(False)
B,O=[pymupdf.open(p) for p in sys.argv[1:3]]
def t(p):
    s=p.get_text().replace('\0','')
    for a,b in(('ﬁ','fi'),('ﬂ','fl'),('ﬀ','ff'),('ﬃ','ffi'),('−','-'),('∼','~')): s=s.replace(a,b)
    return re.sub(r'\s+',' ',s)
def quote(d,name,L):
    for pg,q in L:
        m=re.search(q,t(d[pg-1])); print('  %s page %d: %s'%(name,pg,'"%s"'%m[0] if m else 'NOT FOUND '+q))
print('arXiv:cond-mat/0604254, Berlin')
quote(B,'Berlin',[(3,r'100nm thick c-axis oriented YBCO films.{0,60}wafers'),(3,r'base frequency of 42MHz'),(5,r'FIG\. 2:.{0,150}'),(5,r'there are no significant features in the signal.{0,80}'),(5,r'a pronounced dc-voltage peak appears.{0,130}'),(5,r'A similar peak, however.{0,75}'),(5,r'it will be attributed to an ac-dc conversion-effect'),(8,r'the SAW induced dc signal peaks at Tc,m')])
pts=[]
for g in B[4].get_drawings():
    for it in g['items']:
        if it[0]=='l': pts.append((it[1].x,it[1].y,it[2].x,it[2].y))
        elif it[0]=='re': pts.append((it[1].x0,it[1].y0,it[1].x1,it[1].y1))
a=np.array(pts); L=np.hypot(a[:,2]-a[:,0],a[:,3]-a[:,1]); big=a[L>120]; x0,x1=big[:,[0,2]].min(),big[:,[0,2]].max(); y1,y0=big[:,[1,3]].min(),big[:,[1,3]].max()
K=lambda x:82+10*(x-x0)/(x1-x0); V=lambda y:(y0-y)/(y0-y1); runs=[]; cur=[]
for r in a:
    if cur and abs(r[0]-cur[-1][0])<1e-3 and abs(r[1]-cur[-1][1])<1e-3: cur.append((r[2],r[3]))
    else:
        if len(cur)>20: runs.append(np.array(cur))
        cur=[(r[0],r[1]),(r[2],r[3])]
if len(cur)>20: runs.append(np.array(cur))
print('  Figure 2, frame %.1f to %.1f across, %.1f to %.1f down; curves of over 20 joined points: %d'%(x0,x1,y1,y0,len(runs)))
for r in runs:
    k,v=K(r[:,0]),V(r[:,1]); i=v.argmax(); print('    %d points, %.1f to %.1f kelvin: highest %.2f millionths of a volt at %.1f kelvin | middle from 82 to 85: %.2f | lowest and highest from 82 to 85: %.2f to %.2f'%(len(r),k.min(),k.max(),v[i],k[i],*(f(v[(k<=85)]) for f in(np.median,np.min,np.max))))
    if v[i]>.5: h=v>.5*(v[i]+np.median(v[k<=85])); print('      above half its height from %.1f to %.1f kelvin; back within .05 of the cold level below %.1f kelvin'%(k[h].min(),k[h].max(),k[(k<k[i])&(v<np.median(v[k<=85])+.05)].max()))
print('\narXiv:2008.09948, Osaka')
for p in O:
    s=t(p)
    for q in(r'3\.25 GHz',r'negative differential resistance has never been observed.{0,90}',r'The negative resistance does not appear in.{0,110}',r'sharp superconducting transition can be seen.{0,40}',r'zero.bias|zero current|Idc = 0|without.{0,20}current'):
        for m in list(re.finditer(q,s))[:2]: print('  page %d: "%s"'%(p.number+1,s[max(0,m.start()-(170 if len(m[0])<25 else 0)):m.end()+(120 if len(m[0])<25 else 0)]))
