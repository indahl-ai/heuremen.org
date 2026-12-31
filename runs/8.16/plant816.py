# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
""
import numpy as np
rng=np.random.default_rng(816); t=np.arange(370,470,2.0)
def light(t,fall):
    g=lambda c,w:np.exp(-.5*((t-c)/w)**2)
    y=np.maximum(g(405,8),g(420,6)*.95); return np.where(t>420,np.maximum(y,.95*np.exp(-np.clip(t-420,0,None)/fall)),y)
turn=lambda t,s,d=15:80-70*np.clip((t-s)/d,0,1)
def match(a,b,L=np.arange(-20,21,2.5)):
    o=[]
    for s in np.arange(t[0],t[-1]-40+.1,5):
        r=[]
        for l in L:
            u=t[(t>=s)&(t<=s+40)&(t+l>=t[0])&(t+l<=t[-1])]
            x=np.interp(u,t,a); y=np.interp(u+l,t,b); r.append(np.corrcoef(x,y)[0,1] if len(u)>6 and x.std()>0 and y.std()>0 else np.nan)
        o.append(r)
    return L,np.nanmean(o,0)
def best(start,fall,noise=(.05,5),n=400):
    p=[]
    for _ in range(n):
        L,c=match(light(t,fall)+rng.normal(0,noise[0],len(t)),turn(t,start)+rng.normal(0,noise[1],len(t))); p.append(L[np.nanargmax(c)])
    return np.percentile(p,[16,50,84])
print('best match, minutes the direction trails the light (middle of 400 made-up flares, and the middle two thirds)')
for fall in (10,20,30):
    for s in (405,412,420,430,440,450): a,b,c=best(s,fall); print(f'light fades in {fall} min | turn starts {s:.0f}, {s-420:+.0f} from the last peak: {b:+.1f} ({a:+.1f} to {c:+.1f})')
