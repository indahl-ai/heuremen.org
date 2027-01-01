"""get.py FINDING FOLDER: gets one finding's scripts and the raw files they read, and puts each where the scripts look for it.
Example: python3 get.py 2.24 my_empty_folder
Some raw files are too large for this site and sit in our public archive on Zenodo. archive.text in a finding's folder names them.
Download and unpack those parts yourself, then add the folder you unpacked them in: python3 get.py 1.24 my_empty_folder --archive UNPACKED_FOLDER
Then run a script with HOME set to that folder. get.py prints the command, and names any Python package you still need."""
import ast,hashlib,io,os,re,sys,zipfile,urllib.request,urllib.error,importlib.util
from site import ENABLE_USER_SITE,getuserbase,getusersitepackages
ARC=None
if '--archive' in sys.argv[1:-1]: i=sys.argv.index('--archive'); ARC=os.path.abspath(sys.argv[i+1]); del sys.argv[i:i+2]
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
listed={l.split('\t')[0] for l in lay.splitlines()[1:]}; more=[l for l in (there('runs/%s/layout_2.text'%n) or '').splitlines()[1:] if l.split('\t')[0] not in listed]   # a folder kept by hand can have a second list (1.1)
for l in lay.splitlines()[1:]+more:
    place,where=l.split('\t'); p=os.path.normpath(os.path.join(out,place[2:]))
    if not p.startswith(out+os.sep): sys.exit('bad place: '+place)
    os.makedirs(os.path.dirname(p),exist_ok=True); b=one(where)
    if place.endswith('.py'):   # the posted scripts say ~/repo and ~/work; point them at this folder
        for x in (b'~/repo',b'~/work'): b=b.replace(x,(out+x.decode()[1:]).encode())
    open(p,'wb').write(b)
    if place.endswith('.py'): first.append(p)
left={}
for l in (there('runs/%s/archive.text'%n) or '').splitlines()[1:]:   # raw files that sit in our Zenodo archive
    place,doi,pack,inside,h=l.split('\t'); p=os.path.normpath(os.path.join(out,place[2:]))
    if not p.startswith(out+os.sep): sys.exit('bad place: '+place)
    a=os.path.normpath(os.path.join(ARC,inside)) if ARC else None
    if a and a.startswith(ARC+os.sep) and not os.path.isfile(a) and os.path.isdir(os.path.dirname(a)):   # one name differs from the one in the pack: find it by its fingerprint
        for f in sorted(os.listdir(os.path.dirname(a))):
            f=os.path.join(os.path.dirname(a),f)
            if os.path.isfile(f) and f.endswith(os.path.splitext(a)[1]) and hashlib.sha256(open(f,'rb').read()).hexdigest()==h: a=f; break
    if a and a.startswith(ARC+os.sep) and os.path.isfile(a):
        d=hashlib.sha256()
        with open(a,'rb') as f:
            for b in iter(lambda:f.read(1<<22),b''): d.update(b)
        if d.hexdigest()!=h: sys.exit('This file is not the one we used, its fingerprint differs: '+a)
        os.makedirs(os.path.dirname(p),exist_ok=True); os.path.lexists(p) or os.symlink(a,p)
    else: left.setdefault((doi,pack),[]).append(inside)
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
SAY={}; on=False   # the README's list of what to type after a name
for l in (there('runs/%s/README.md.text'%n) or '').splitlines():
    if l.startswith('What to type after'): on=True
    elif on and l.startswith('- ') and l.count(' ')>1: k,v=l[2:].split(' ',1); SAY[k]=re.sub(r'\s+\([^()]*\)$','',v).strip()
    else: on=False
full=lambda a:' '.join('"%s"'%(out+w[1:]) if w.startswith('~/') else w for w in a.split())   # a shell would read ~ as your own home folder
OWN=' PYTHONUSERBASE="%s"'%getuserbase() if ENABLE_USER_SITE and os.path.isdir(getusersitepackages()) else ''   # Python looks for your own packages under HOME, and the line below moves HOME
def show(p,a=''):
    a=full(a)
    print('  cd "%s" && HOME="%s"%s python3 "%s" %s'%(os.path.dirname(p),out,OWN,os.path.join(out,'run.py'),(os.path.basename(p)+' '+a).strip()))
    if not a and os.path.basename(p) in SAY: print('      after %s, type: %s'%(os.path.basename(p),full(SAY[os.path.basename(p)])))
main=[(os.path.normpath(os.path.join(out,c[0][2:])),c[1]) for c in (l.split('\t') for l in (there('runs/%s/commands.text'%n) or '').splitlines()[1:])]; main=[m for m in main if m[0] in first]
REAL={'numpy':'numpy','scipy':'scipy','astropy':'astropy','matplotlib':'matplotlib','pandas':'pandas','numba':'numba','h5py':'h5py','qiskit':'qiskit','qiskit_ibm_runtime':'qiskit-ibm-runtime','qiskit_aer':'qiskit-aer','braket':'amazon-braket-sdk','boto3':'boto3','botocore':'botocore','iqm':'iqm-client','pypdf':'pypdf','pymupdf':'pymupdf','fitz':'pymupdf','yaml':'PyYAML','requests':'requests'}
own={os.path.basename(p)[:-3] for p in first}|set(getattr(sys,'stdlib_module_names',()))|{'msvcrt','winreg','winsound'}   # the last three are parts of Python on Windows
def wants(p):   # what a script imports that is not here: real packages, and scripts of ours that are not posted
    try: T=ast.parse(open(p,encoding='utf8').read())
    except SyntaxError: return set(),set()
    N={a.name.split('.')[0] for x in ast.walk(T) if isinstance(x,ast.Import) for a in x.names}|{x.module.split('.')[0] for x in ast.walk(T) if isinstance(x,ast.ImportFrom) and x.module and not x.level}
    N={m for m in N if m not in own and importlib.util.find_spec(m) is None}
    return {REAL[m] for m in N if m in REAL},{m for m in N if m not in REAL}
if main: print('Start with:'); [show(*m) for m in main]
rest=[p for p in first if p not in {m[0] for m in main}]
if rest: print('Helpers and side scripts, some of which read files we do not post:' if main else 'Scripts:'); [show(p) for p in rest]
M=[m[0] for m in main]; A=set().union(*[wants(p)[0] for p in M]); B=set().union(*[wants(p)[0] for p in first])-A; O=set().union(*[wants(p)[1] for p in first])
if A: print('Install these first, the start command needs them:',', '.join(sorted(A)))
if B: print('Needed only by the other scripts:' if main else 'Needed by at least one script:',', '.join(sorted(B)))
if O: print('Scripts of ours that are not posted:',', '.join(sorted(O))+'. Do not install a package by one of these names. A script that asks for one will stop.')
for (doi,pack),f in sorted(left.items()): print('Still needed: %d file%s from our public archive, https://doi.org/%s (%s). archive.text lists them.%s'%(len(f),'' if len(f)==1 else 's',doi,pack,' They were not in the folder you gave.' if ARC else ' Unpack it, then run get.py again with --archive and that folder.'))
print('The README says whether we ran it this way and what we got: '+(site+'runs/%s/README.md.text'%n if os.path.isdir(site) else 'https://heuremen.org/runs/%s/'%n))
