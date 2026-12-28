"""The weights in between. A point must be on the same spot of a letter in every master, or the letter breaks
half way. Here every point is followed from the default drawing to each master in small steps, the letter is solved
in a few ways, and the way whose in-between shapes lie closest to the true in-between drawing is kept."""
import build,sys,os,math,pickle,time
from build import *
import shapely,shapely.geometry
RAW=[(m.loc[0],m.loc[1],m.loc[2]) for m in MS]
MID=[(w0+(w1-w0)*t,d,z,i0,i1,t) for z in OPS for d in WDS for w0,w1,t in((400,900,.6),(100,400,.5)) for i0,i1 in[(RAW.index((w0,d,z)),RAW.index((w1,d,z)))]]+[(w,100+(d-100)*.5,96,RAW.index((w,100,96)),RAW.index((w,d,96)),.5) for d in(75,150) for w in(400,900)]
def draw(i):
    """the drawings of one master with the strokes behind them"""
    Q.SKEL.clear();o=build.outlines(i);r={}
    for n,(g,k) in o.items():
        g=g[0] if k=='A' else g;s=[Q.SKEL.get(id(q)) for q in aslist(g)];r[n]=(g,None if any(x is None for x in s) else [k_ for x in s for k_ in x[1]],k)
    Q.SKEL.clear();return r
def at(loc):
    old=build.MS;build.MS=[Q.M(*loc)];o=build.outlines(0);build.MS=old;Q.SKEL.clear();return {n:(g[0] if k=='A' else g) for n,(g,k) in o.items()}
def flat(rg):
    o=[]
    for s in rg:
        on=np.array(s[0]);of=[np.array(p) for p in s[1:-1]]
        if not of:o.append(on[None]);continue
        v=np.linspace(0,1,6)[:-1,None]
        for i,c in enumerate(of):
            e=np.array(s[-1]) if i==len(of)-1 else (c+of[i+1])/2;o.append((1-v)**2*on+2*v*(1-v)*c+v*v*e);on=e
    return np.concatenate(o)
def dense(P,h=5):return shapely.get_coordinates(shapely.segmentize(shapely.linearrings(P),h))[:-1]
def resid(r,t,tol=14):
    """distance between two rings once one may be a little fatter or thinner all round"""
    r=flat(r);pt=shapely.points(dense(r));B=shapely.linearrings(t);v=shapely.distance(pt,B)*np.where(shapely.contains(shapely.Polygon(t),pt),-1,1);m=float(np.clip(np.median(v),-tol,tol))
    p2=shapely.points(dense(t));u=shapely.distance(p2,shapely.linearrings(r))*np.where(shapely.contains(shapely.Polygon(r).buffer(0),p2),1,-1);return float(max(np.abs(v-m).max(),np.abs(u-m).max()))
def turning(r):
    """all the bending of a ring, in degrees: a dent shows as extra bending"""
    P=flat(r);d=np.roll(P,-1,0)-P;P=P[np.hypot(d[:,0],d[:,1])>.35]
    if len(P)<5:return 0.
    d=np.roll(P,-1,0)-P;a=np.arctan2(d[:,1],d[:,0]);return float(np.degrees(np.abs((np.roll(a,-1)-a+np.pi)%(2*np.pi)-np.pi)).sum())
mix=lambda a,b,t:[np.array([np.array(p)*(1-t)+np.array(q)*t for p,q in zip(x,y)]) for x,y in zip(a,b)]
PAIR=[(m[3],m[4]) for m in MID]
def rough(r,rho):
    """ink in spikes and nicks that a pen of this size could not make"""
    g=shapely.Polygon(flat(r)).buffer(0)
    if g.is_empty:return 0.
    a=g.buffer(-rho,16).buffer(rho,16);b=g.buffer(rho,16).buffer(-rho,16);v=0.
    for x in(g.difference(a.buffer(.4)),b.difference(g.buffer(.4))):
        for q in getattr(x,'geoms',[x]):
            if not q.is_empty and q.area>.5:v=max(v,q.area**.5)
    return v
def lines_(o):from_=[flat(r) for r in o];return shapely.geometry.MultiLineString([np.r_[f,f[:1]] for f in from_])
def ends(SK,H,CL,out):
    """stroke ends that show as a full round cap in both masters: they have to stay one in between"""
    if any(s is None for s in SK) or len({tuple(len(k) for k in s) for s in SK})>1:return []
    A=[lines_(o) for o in out];E=[]
    a=np.radians(np.linspace(-62,62,9))
    def cap(k,i,e):
        s=np.array(SK[k][i],float)
        if len(s)<2:return None
        p=s[e];d=p-s[(1 if e==0 else -2)]
        z=1
        while np.hypot(*d)<2 and z<len(s)-1:z+=1;d=p-s[z if e==0 else -1-z]
        t=math.atan2(d[1],d[0]);h=min(float(shapely.distance(shapely.Point(p),A[k]))/CL[k],H[k]*1.3);return p+h*np.c_[np.cos(a+t),np.sin(a+t)*CL[k]]
    for i in range(len(SK[0])):
        for e in(0,-1):
            c=[cap(k,i,e) for k in range(NM)]
            if c[0] is None:continue
            d=[shapely.distance(shapely.points(c[k]),A[k]) for k in range(NM)];E.append((c,d))
    return E
def capdev(E,out):
    w=0.
    if not E:return w
    for i0,i1 in PAIR:
        G=None
        for c,d in E:
            on=(d[i0]<2.5)&(d[i1]<2.5)
            if on.sum()<4:continue
            if G is None:G={t:lines_([mix(a,b,t) for a,b in zip(out[i0],out[i1])]) for t in(.35,.65)}
            for t,g in G.items():w=max(w,float(shapely.distance(shapely.points((c[i0]*(1-t)+c[i1]*t)[on]),g).max()))
    return w
def score(out,H,SK=None,CL=None):
    """dents that appear only between the masters: the worst one, and all of them together"""
    B={};E=[];X=[]
    for i0,i1 in PAIR:
        for q in range(len(out[0])):
            for k in(i0,i1):
                if (k,q) not in B:B[k,q]=(rough(out[k][q],.3*H[k]),turning(out[k][q]))
            for t in(.2,.4,.6,.8):
                r=mix(out[i0][q],out[i1][q],t);E.append(max(0,rough(r,.3*(H[i0]*(1-t)+H[i1]*t))-max(B[i0,q][0],B[i1,q][0])));X.append(max(0,turning(r)-max(B[i0,q][1],B[i1,q][1])))
    c=max(0,capdev(ends(SK,H,CL,out),out)-1.5)*.8 if SK else 0
    return max(E)+float(np.mean(E))*3+max(X)/60+float(np.mean(X))/20+c,max(max(E),c)
JW=[(9,1.3,.25,1.2),(9,1.3,.25,0),(9,3,.25,2.5),(25,2,.25,1.2),(3,2,1.5,2.5)]      # how much place, direction, distance and round ends count when points are matched
WAYS=[(j,g,32,x) for j,g,x in((0,0,1),(0,.6,1),(1,0,1),(1,.6,1),(2,0,1),(3,0,1),(0,1.5,1),(0,0,0),(0,.6,0),(2,.6,0),(3,.6,0),(1,1.5,0),(None,.6,0))]
def order(n,G):
    """the rings of a letter in one fixed order"""
    R=sorted(K.rings(aslist(G)),key=key)
    if n.startswith('_dot') or n=='dieresis':R=sorted(R,key=lambda q:(round(q[1][:,1].mean()/30),q[1][:,0].mean()))
    if n=='zero.slash':R=sorted(R,key=lambda q:(q[0],-np.ptp(q[1][:,0]) if not q[0] else q[1][:,1].mean()))
    if n in('copyright','registered'):R=sorted(R,key=lambda q:(q[0],-np.ptp(q[1][:,0])))
    return R
GOOD=1.2
def one(job):
    n,G,H,SK,CL,old=job;R=[order(n,g) for g in G];sig=[q[0] for q in R[0]]
    if any([q[0] for q in r]!=sig for r in R):return n,None,'rings',None
    s0=score(old,H,SK,CL);best=(s0,None,'old')
    if s0[1]<GOOD:return n,None,'fine',s0[1]
    JS={};FX=[fair.capends([fair.clean(r[i][1],.05) for r in R],H,SK,CL) for i in range(len(sig))]
    for w in WAYS:
        if w[0] is not None:
            if w[0] not in JS:JS[w[0]]=[fair.joints([r[i][1] for r in R],H,SK,JW[w[0]]) for i in range(len(sig))]
            if any(j is None for j in JS[w[0]]):continue
        out=[[] for _ in G];fitw=0
        try:
            for i in range(len(sig)):
                o,e=fair.solve([r[i][1] for r in R],H,J=JS[w[0]][i] if w[0] is not None else None,guide=w[1],edge=w[2],fix=FX[i] if w[3] else ());fitw=max(fitw,e)
                for k in range(NM):out[k].append(o[k])
            s=score(out,H,SK,CL)
        except Exception as ex:continue
        s=(s[0]+max(0,fitw-.7)*6,s[1])
        if s[0]<best[0][0]-.1:best=(s,out,w)
        if best[0][1]<GOOD:break
    return n,best[1],(round(s0[1],1),best[2]),round(best[0][1],1)
PEN=lambda n,kind,M:M.hw if n in('_hamza','_madda','_gaf','_hook','uni0653','uni0654','uni0655') else M.h2 if n in('_tah','_wasla') or n.startswith('uni06') and len(n)==7 and kind=='M' else M.r if n.startswith('_dot') else Q.ACC(M) if n.startswith('acc') or n=='_frac' else M.H if kind=='A' else M.h*(.84 if n[:3]=='num' else .93 if n.endswith('.sc') else 1)
def main(only=None,src='mdo.pkl',dst='mdo.pkl',ways=None):
    t=time.time();O,S=pickle.load(open(src,'rb'))
    with Pool(2,maxtasksperchild=3) as p:A=p.map(draw,range(NM),chunksize=1)
    print('drawn',round(time.time()-t),flush=True);jobs=[]
    for n in S:
        if only and n not in only or n not in A[0]:continue
        kd=A[0][n][2];jobs.append((n,[o[n][0] for o in A],[PEN(n,kd,M) for M in MS],[o[n][1] for o in A],[M.ca if kd=='A' else M.cl if kd=='L' else 1 for M in MS],S[n]))
    rep=[];del A
    with Pool(2) as p:
        for n,o,a,b in p.imap_unordered(one,jobs,chunksize=1):
            if o is not None:S[n]=o
            rep.append((b,n,a))
            if a!='fine':print(len(rep),'of',len(jobs),round(time.time()-t),n,a,b,flush=True)
    rep.sort(key=lambda r:-(r[0] or 0));print('done',round(time.time()-t));pickle.dump(rep,open('rep.pkl','wb'))
    for r in rep[:90]:print(r)
    pickle.dump((O,S),open(dst,'wb'))
if __name__=='__main__':
    if len(sys.argv)>4:WAYS=WAYS[int(sys.argv[4]):]
    main(set(sys.argv[2].split(',')) if len(sys.argv)>2 and sys.argv[2] else None,src=sys.argv[3] if len(sys.argv)>3 else 'mdo.pkl',dst=sys.argv[1])
