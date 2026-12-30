# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
"""second check, 30 Dec 2026: XMM fast-mode light and X-rays to half-second counts, any observation. Same recipe as gx339/load_gx.py, which isn't changed; everything 2010-only is now an input.
  python load_xmm.py obs.json {series|picture|event} out.npz
INPUTS (json): obs, rev, dir, mjd (day the clock labels count from), xray files, gti table, rawx, pi, pattern_max, box [x0,nx,y0,ny] (null: from the run's own header), star [x,y] first guess (null: middle of the box), runs [name, exp, before/from: optional cut in 1998 TT seconds], grid: "clock" (boxes on whole half seconds, as 2010) or "own" (boxes start a sixteenth of a second before the run's first light stamp, so half-second stamps never sit on an edge).
Each run prints how far apart the camera's own time stamps are. A stamp may mark the start or the end of its step; the files don't say, so half-second runs carry up to .5 s more doubt.
CLOCKS: series = first event put on the time-series header's start (what 2010 published); picture = on the picture header's start; event = spacecraft clock, no move.
Leap seconds come from the date (2010: 66.184 s, 2004: 64.184 s); load_gx.py had 2010's typed in.
Prints each light alone. Never works out a match between the two lights.
GATE: any observation but 0654130401 is refused until LOADER_PASSED.txt, written by the first check, is in this folder and holds this file's sha256."""
import sys,os,glob,json,gzip,hashlib; sys.dont_write_bytecode=True
import numpy as np
DT=.5; HERE=os.path.dirname(os.path.abspath(__file__))
def gate(c):
    if c['obs']=='0654130401': return
    p=HERE+'/LOADER_PASSED.txt'; me=hashlib.sha256(open(os.path.abspath(__file__),'rb').read()).hexdigest()
    if not os.path.exists(p) or me not in open(p).read(): sys.exit('refused: %s is shut until the first check passes this loader'%c['obs'])
def tt_utc(mjd):
    from astropy.time import Time
    t=Time(mjd,format='mjd',scale='utc'); return round((t.tt.jd1-t.utc.jd1+t.tt.jd2-t.utc.jd2)*86400,3)
def one(X,pat):
    f=sorted(glob.glob(X+pat));
    if len(f)!=1: raise FileNotFoundError('%s: %d files, need 1'%(pat,len(f)))
    return f[0]
def clock_line(X,mjd):
    None
    from astropy.io import fits
    d=fits.getdata(one(X,'*SCX00000TCS*'),1); o=d['OBTCOARS'].astype(float)+(d['OBTFINE'].astype(int)&0xffff)/65536.
    t=(36204-50814+d['UTCDAY'].astype(float))*86400+d['UTCMILLI']/1e3+d['UTCMICRO']/1e6+tt_utc(mjd); q=np.polyfit(o-o[0],t-o,1); return q,o[0],np.abs(np.polyval(q,o-o[0])-(t-o)).max()
def light(X,c,e,line,o0,clock):
    from astropy.io import fits
    f=one(X,'*OMS%s01FAE*'%e); d=fits.getdata(f,1); h=fits.getheader(f,1); r=d['FTCOARSE'].astype(np.int64); base=int(o0)//16384*16384; P='P%sOMS%s'%(c['obs'],e)
    pic=fits.getheader(one(X,P+'TSTRTS*'),1)['TSTART']; ser=fits.getheader(one(X,P+'TIMESR1*'),1)['TSTART']
    k=min(range(-1,15),key=lambda k:abs(base+k*16384+r.min()+np.polyval(line,base+k*16384+r.min()-o0)-pic)); o=base+k*16384+r+(d['FTFINE'].astype(int)&0xffff)/1024.
    t=o+np.polyval(line,o-o0); mv={'series':ser-t.min(),'picture':pic-t.min(),'event':0.}; box=c['box'] or [h['WINDOWX0'],h['WINDOWDX'],h['WINDOWY0'],h['WINDOWDY']]
    return t+mv[clock],d['RAWX'].astype(int),d['RAWY'].astype(int),mv,box
def circle(x,y,box,star):
    x0,nx,y0,ny=box; im=np.histogram2d(x,y,[np.arange(nx+1)+x0-.5,np.arange(ny+1)+y0-.5])[0]; xx,yy=np.meshgrid(np.arange(x0,x0+nx),np.arange(y0,y0+ny),indexing='ij'); cx,cy=star or (x0+nx/2,y0+ny/2)
    for _ in range(20): w=im*((xx-cx)**2+(yy-cy)**2<=36); cx,cy=(w*xx).sum()/w.sum(),(w*yy).sum()/w.sum()
    r=np.sqrt((xx-cx)**2+(yy-cy)**2); bg=im[r>np.quantile(r,.85)].mean(); R=max(np.arange(2,12.5,.5),key=lambda q:(im[r<=q].sum()-bg*(r<=q).sum())/np.sqrt(im[r<=q].sum())); edge=min(cx-x0,x0+nx-1-cx,cy-y0,y0+ny-1-cy)
    return np.sqrt((x-cx)**2+(y-cy)**2)<=R,bg*(r<=R).sum(),R,cx,cy,edge
def load(c,clock):
    gate(c); from astropy.io import fits
    X=os.path.expanduser(c['dir'])+'/'; line,o0,worst=clock_line(X,c['mjd']); TT=tt_utc(c['mjd']); lab=lambda t:'%02d:%02d:%05.2f'%((lambda s:(s//3600,s%3600//60,s%60))(t-(c['mjd']-50814)*86400-TT)); print('%s | clock %s | TT less UTC %.3f | spacecraft clock line, worst miss %.6f s'%(c['obs'],clock,TT,worst)); T=[];G0=[];G1=[]
    for f in c['xray']:
        with gzip.open(one(X,f)) as g, fits.open(g) as h:
            d=h['EVENTS'].data; t=np.array(d['TIME']); a=(np.array(d['RAWX'])>=c['rawx'][0])&(np.array(d['RAWX'])<=c['rawx'][1]); b=(np.array(d['PI'])>=c['pi'][0])&(np.array(d['PI'])<=c['pi'][1]); p=np.array(d['PATTERN'])<=c['pattern_max']; keep=a&b&p; G=h[c['gti']].data; G0+=list(np.array(G['START'])); G1+=list(np.array(G['STOP'])); T.append(t[keep]); print('X-rays %s: events %d, used %d, left out %d (columns %d, energy %d, shape %d)'%(f,len(t),keep.sum(),(~keep).sum(),(~a).sum(),(~b).sum(),(~p).sum()))
    tx=np.sort(np.concatenate(T)); save={}; seen={}
    for q in c['runs']:
        nm,e=q['name'],q['exp']
        try:
            if e not in seen: seen[e]=light(X,c,e,line,o0,clock)
        except FileNotFoundError as z: print('  %-4s S%s NOT READ: %s'%(nm,e,z)); continue
        t,x,y,mv,box=seen[e]; on,sky,R,cx,cy,edge=circle(x,y,box,c['star']); b0=t.min()-.0625 if c.get('grid')=='own' else np.floor(t.min()/DT)*DT; step=np.median(np.diff(np.unique(np.round(t,3)))); ph=(t-b0)%DT; n=int((t.max()-b0)/DT)+1; ed=b0+DT*np.arange(n+1); cnt=np.histogram(t[on],ed)[0].astype(float); al=np.histogram(t,ed)[0]
        okl=np.ones(n,bool); okl[[0,-1]]=False; z=np.diff(np.r_[0,(al==0).astype(int),0]); H=[(p,s) for p,s in zip(np.where(z==1)[0],np.where(z==-1)[0]) if s-p>=4]
        for p,s in H: okl[p:s]=False
        xc=np.diff(np.searchsorted(tx,ed)).astype(float); live=np.zeros(n)
        for p,s in zip(G0,G1):
            if s<ed[0] or p>ed[-1]: continue
            live+=np.clip(np.minimum(s,ed[1:])-np.maximum(p,ed[:-1]),0,None)
        okx=live>.9*DT; xc=np.where(okx,xc/np.maximum(live/DT,.9),0); m=np.ones(n,bool)
        if 'before' in q: m&=ed[:-1]+DT<=q['before']
        if 'from' in q: m&=~(ed[:-1]+DT<=q['from'])
        ok=okl&okx&m; f=lambda v,k:v[k].mean() if k.any() else np.nan; print('  %-4s S%s %s to %s | moves: series %+.3f picture %+.3f | camera step %.3f s, stamps %.3f to %.3f in the box | circle %.1f px at %.1f,%.1f, nearest box edge %.1f | %d half seconds, light holes %d, both good %.0f s | a half second: light %.2f of it sky %.2f, X-rays %.1f'%(nm,e,lab(ed[:-1][m][0]),lab(ed[1:][m][-1]),mv['series'],mv['picture'],step,ph.min(),ph.max(),R,cx,cy,edge,m.sum(),len(H),ok.sum()*DT,f(cnt,okl&m),sky/n,f(xc,okx&m)))
        save.update({nm+'_t':ed[:-1][m],nm+'_light':cnt[m],nm+'_sky':sky/n,nm+'_okl':okl[m],nm+'_x':xc[m],nm+'_okx':okx[m]})
    return save
if __name__=='__main__':
    if len(sys.argv)!=4 or sys.argv[2] not in('series','picture','event'): sys.exit(__doc__)
    np.savez_compressed(sys.argv[3],**load(json.load(open(sys.argv[1])),sys.argv[2]))
