"""get.py FINDING FOLDER: gets one finding's scripts and the raw files they read, and puts each where the scripts look for it.
Example: python3 get.py 2.24 my_empty_folder
Then run a script with HOME set to that folder. get.py prints the command, and names any Python package you still need."""
import ast,io,os,sys,zipfile,urllib.request,urllib.error,importlib.util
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
def there(p):
    try: return get(p).decode()
    except (urllib.error.HTTPError,FileNotFoundError): return None
first=[]; lay=there('runs/%s/layout.text'%n)
if lay is None:   # nothing has to be put in place: just bring the files
    L=there('runs/%s/SHA256SUMS.text'%n)
    if L is None: sys.exit('No run files for finding %s. The list is at https://heuremen.org/runs/'%n)
    F=[l.split('  ',1)[1] for l in L.splitlines() if '  ' in l]
    for f in F:
        p=os.path.normpath(os.path.join(out,f))
        if not p.startswith(out+os.sep): sys.exit('bad place: '+f)
        os.makedirs(os.path.dirname(p),exist_ok=True); open(p,'wb').write(get('runs/%s/%s'%(n,f)))
    s=[f for f in F if f.endswith('.py')]; print('Files are in',out)
    print('README.md.text says how to run '+', '.join(s)+'.' if s else 'This finding has printouts only, with no script to run. numbers.text and where.text show where each number is.'); sys.exit()
for l in lay.splitlines()[1:]:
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
print('Files are in',out)
def show(p,a=''): print('  cd "%s" && HOME="%s" python3 "%s" %s'%(os.path.dirname(p),out,os.path.join(out,'run.py'),(os.path.basename(p)+' '+a).strip()))
main=[(os.path.normpath(os.path.join(out,c[0][2:])),c[1]) for c in (l.split('\t') for l in (there('runs/%s/commands.text'%n) or '').splitlines()[1:])]; main=[m for m in main if m[0] in first]
need=set(); own={os.path.basename(p)[:-3] for p in first}
for p in first:
    try: T=ast.parse(open(p,encoding='utf8').read())
    except SyntaxError: continue
    for x in ast.walk(T):
        for m in ([a.name for a in x.names] if isinstance(x,ast.Import) else [x.module] if isinstance(x,ast.ImportFrom) and x.module and not x.level else []):
            m=m.split('.')[0]
            if m not in own and m not in sys.stdlib_module_names and importlib.util.find_spec(m) is None: need.add(m)
if main: print('Start with:'); [show(*m) for m in main]
rest=[p for p in first if p not in {m[0] for m in main}]
if rest: print('Helpers and side scripts, some of which read files we do not post:' if main else 'Scripts:'); [show(p) for p in rest]
if need: print('Not installed here, and imported by at least one script:',', '.join(sorted(need)))
print('README.md.text on the finding\'s page says what we got when we ran it this way: https://heuremen.org/runs/%s/'%n)
