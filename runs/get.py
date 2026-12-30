"""get.py FINDING FOLDER: gets one finding's scripts and the raw files they read, and puts each where the scripts look for it.
Example: python3 get.py 2.24 my_empty_folder
Then run a script with HOME set to that folder. get.py prints the command. Needs Python 3 and, for the scripts, numpy and scipy."""
import io,os,sys,zipfile,urllib.request
if len(sys.argv)<3: sys.exit(__doc__)
n,out=sys.argv[1],os.path.abspath(sys.argv[2]); site=os.environ.get('SITE','https://heuremen.org/').rstrip('/')+'/'; Z={}
def get(p):
    if os.path.isdir(site): return open(site+p,'rb').read()
    return urllib.request.urlopen(urllib.request.Request(site+p,headers={'User-Agent':'get.py'})).read()
def one(w):
    if ' > ' not in w: return get(w if '/' in w else 'runs/%s/%s'%(n,w))
    z,m=w.split(' > ')
    if z not in Z: Z[z]=zipfile.ZipFile(io.BytesIO(get(z)))
    return Z[z].read(m)
os.makedirs(out,exist_ok=True)
if os.listdir(out): sys.exit('Please give an empty folder.')
first=[]
for l in get('runs/%s/layout.text'%n).decode().splitlines()[1:]:
    place,where=l.split('\t'); p=os.path.normpath(os.path.join(out,place[2:]))
    if not p.startswith(out+os.sep): sys.exit('bad place: '+place)
    os.makedirs(os.path.dirname(p),exist_ok=True); b=one(where)
    if place.endswith('.py'):   # the posted scripts say ~/repo and ~/work; point them at this folder
        for x in (b'~/repo',b'~/work'): b=b.replace(x,(out+x.decode()[1:]).encode())
    open(p,'wb').write(b)
    if place.endswith('.py'): first.append(p)
try: C=[l.split('\t') for l in get('runs/%s/checks.text'%n).decode().splitlines()[1:]]
except Exception: C=[]
have=set()
for c in C:
    p=os.path.normpath(os.path.join(out,c[0][2:]))
    if not p.startswith(out+os.sep): sys.exit('bad place: '+c[0])
    if len(c)>2 and c[2].strip() and not os.path.exists(p):   # a plan we don't post: a stand-in, so the script's own check can run
        os.makedirs(os.path.dirname(p),exist_ok=True); open(p,'w').write('Stand-in for '+c[0]+'\n'+c[1]+'\n'+c[2].strip().replace('none','').replace(' ','\n')+'\n')
if C: open(os.path.join(out,'checks.text'),'wb').write(get('runs/%s/checks.text'%n))
open(os.path.join(out,'run.py'),'wb').write(get('runs/run.py'))
print('Files are in',out); [print('  cd "%s" && HOME="%s" python3 "%s" %s'%(os.path.dirname(p),out,os.path.join(out,'run.py'),os.path.basename(p))) for p in first]
