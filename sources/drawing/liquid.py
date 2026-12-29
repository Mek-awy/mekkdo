"""The Liquid set: neighbouring letters move closer and a bridge of ink grows between them.
Two balls roll into the notch, one above and one below the spot where the letters are closest;
the ink between the balls is the bridge. Every bridge has the same points in every master."""
import math,numpy as np
from multiprocessing import Pool
from shapely.geometry import Point,Polygon
from shapely.ops import nearest_points,unary_union
from shapely import affinity
YG=np.arange(-240,960,10.0)
def sides(G):
    """leftmost and rightmost ink at every height"""
    L=np.full(len(YG),np.nan);R=L.copy()
    for q in getattr(G,'geoms',[G]):
        p=np.array(q.exterior.coords);a,b=p[:-1],p[1:]
        for i,y in enumerate(YG):
            m=((a[:,1]<=y)&(b[:,1]>y))|((b[:,1]<=y)&(a[:,1]>y))
            if m.any():x=a[m,0]+(b[m,0]-a[m,0])*(y-a[m,1])/(b[m,1]-a[m,1]);L[i]=np.nanmin([L[i],x.min()]);R[i]=np.nanmax([R[i],x.max()])
    return L,R
def level(items,pool=.22):
    """the height of the bridge: a close spot, against solid sides, and rather low than high, the way liquid settles.
    items: (right side of A, left side of B already in place, stroke, bridge height) for a few masters"""
    S=0
    for ra,lb,st,nk in items:
        g=lb-ra;w=int(round(nk/2/10));n=len(YG);s=np.full(n,9.0)
        for i in range(w,n-w):
            if np.isnan(g[i]):continue
            A=ra[i-w:i+w+1];B=lb[i-w:i+w+1];mid=(ra[i]+lb[i])/2
            oa=np.where(np.isnan(A),1.,np.clip((mid-A)/st-.8,0,1));ob=np.where(np.isnan(B),1.,np.clip((B-mid)/st-.8,0,1))
            s[i]=max(0,g[i])/st+.7*(oa.mean()+ob.mean())+pool*YG[i]/700
        S=S+s
    return S
def near(p,G):q=nearest_points(Point(p),G)[1];return np.array([q.x,q.y])
def equal(p,n,A,B):
    f=lambda s:(lambda q:q.distance(A)-q.distance(B))(Point(p[0]+n[0]*s,p[1]+n[1]*s))
    s0,v0=0.,f(0.)
    if abs(v0)<.02:return p
    s1=-v0/2;v1=f(s1)
    for _ in range(14):
        if abs(v1)<.02:break
        if abs(v1-v0)<1e-9:s1+=1;v0,v1=v1,f(s1);continue
        s2=s1-v1*(s1-s0)/(v1-v0);s2=s1+max(-40,min(40,s2-s1));s0,v0=s1,v1;s1=s2;v1=f(s1)
    return p+n*s1 if abs(v1)<.6 and abs(s1)<200 else None
def ball(A,B,m,sg,neck,step,cap):
    p=np.array(m,float);d=None;out=None
    for i in range(int(900/step)):
        a,b=near(p,A),near(p,B);r=(np.hypot(*(p-a))+np.hypot(*(p-b)))/2;n=b-a;L=np.hypot(*n);n=n/L if L>.3 else(np.array([1.,0.]) if d is None else np.array([abs(d[1]),-d[0]*np.sign(d[1] or 1)]))
        t=np.array([-n[1],n[0]]);t=(t if t[1]*sg>0 else -t) if d is None else(t if t@d>0 else -t);d=t;e=max(np.hypot(*(p-m))-r-neck/2,r-cap)      # tall enough, or the ball is as big as it may get
        if out is not None and max(np.hypot(*(a-out[2])),np.hypot(*(b-out[3])))>step*3.6:break      # the ball reached another stroke of the same letter: stay on this one
        if out is not None and e>=0:              # land exactly on the wanted height
            k=out[4]/(out[4]-e) if out[4]<0 else 1
            return tuple(out[j]*(1-k)+np.array(v)*k for j,v in enumerate((p,r,a,b)))
        out=(p,r,a,b,e)
        if e>=0:break
        q=equal(p+t*step,n,A,B)
        if q is None:break
        p=q
    return out[:4]
def arc(c,r,a,b,to):
    """five off-curve points between two on-curve ones"""
    t0=math.atan2(a[1]-c[1],a[0]-c[0]);t1=math.atan2(b[1]-c[1],b[0]-c[0]);w=math.atan2(to[1]-c[1],to[0]-c[0]);t1=t0+((t1-t0+math.pi)%(2*math.pi)-math.pi)
    if math.cos((t0+t1)/2-w)<0:t1+=-2*math.pi if t1>t0 else 2*math.pi
    h=(t1-t0)/10;q=r/math.cos(h);return[tuple(a)]+[(c[0]+q*math.cos(t0+h*(2*i+1)),c[1]+q*math.sin(t0+h*(2*i+1))) for i in range(5)]+[tuple(b)]
def bridge(A,B,m,neck,cap,step=7):
    c,r,a,b=ball(A,B,m,1,neck,step,cap);c2,r2,a2,b2=ball(A,B,m,-1,neck,step,cap);mm=(c+c2)/2;u=lambda v:v/max(1e-6,np.hypot(*v));dp=neck*.34
    e=lambda P,o:P+u(P-o)*2.2                  # the ends dip into the letters, so no hairline shows
    a,b,a2,b2=e(a,c),e(b,c),e(a2,c2),e(b2,c2)
    up=arc(c,r,a,b,mm);dn=arc(c2,r2,b2,a2,mm)
    return np.array(up+[tuple(b+u(b-a)*dp),tuple(b2+u(b2-a2)*dp)]+dn+[tuple(a2-u(b2-a2)*dp),tuple(a-u(b-a)*dp)])
ONS=[1]+[0]*5+[1,1,1,1]+[0]*5+[1,1,1]
def place(A,B,x,G,far,near_=130):
    """how far B, now at x, has to move so that its ink stays G away from A"""
    clear=lambda s:affinity.translate(B,x+s,0).distance(A)>=G
    hi=near_
    while hi-10>=-far and clear(hi-10):hi-=10          # B comes in from the right: a thin letter must not pass through A to a clear spot behind it
    if hi-10<-far:return -far
    lo=hi-10
    for _ in range(13):
        s=(lo+hi)/2
        if affinity.translate(B,x+s,0).distance(A)>=G:hi=s
        else:lo=s
    return hi
def straight(a,b,pos):
    """a plain level bridge, at one height for every master: where the letters stay closest in all of them"""
    n=len(YG);C=np.zeros(n);ok=np.ones(n,bool)
    for g,p in zip(GEO,pos):
        gp=g['s'][b][0]+p-g['s'][a][1];ok&=~np.isnan(gp);C=np.maximum(C,np.nan_to_num(np.maximum(gp,0),nan=9e9)/g['st']+abs(YG-250)/2500)
    if not ok.any():return None
    i=int(np.argmin(np.where(ok,C,9e9)));out=[]
    for g,p in zip(GEO,pos):
        ra,lb=g['s'][a][1],g['s'][b][0]+p;h=max(1,int(round(g['nk']*.36/10)));f=lambda v,j:v[min(max(j,0),n-1)] if not np.isnan(v[min(max(j,0),n-1)]) else v[i]
        y=YG[i];q=g['nk']*.36;dp=g['st']*.3;e=2.5;lt,lb_,rt,rb=min(f(ra,i+h),ra[i]),min(f(ra,i-h),ra[i]),max(f(lb,i+h),lb[i]),max(f(lb,i-h),lb[i])
        def side(P,Q,sg):
            P,Q=np.array(P,float),np.array(Q,float);sag=min(q*.35,abs(Q[0]-P[0])*.25)
            return [tuple(P)]+[tuple(P+(Q-P)*(j+.5)/5-np.array([0,sg*sag*math.sin(math.pi*(j+.5)/5)])) for j in range(5)]+[tuple(Q)]
        up=side((lt-e,y+q),(rt+e,y+q),1);dn=side((rb+e,y-q),(lb_-e,y-q),-1)
        out.append(np.array(up+[(rt+dp,y+q*.8),(rb+dp,y-q*.8)]+dn+[(lb_-dp,y-q*.8),(lt-dp,y+q*.8)]))
    return out
def one(job):
    a,b,X=job;K=len(GEO);pos=[];                                   # X: normal distance between the two origins per master
    for k in range(K):
        g=GEO[k];A,B=g['g'][a],g['g'][b];pos.append(X[k]+place(A,B,X[k],g['G'],g['far']))
    S=level([(GEO[k]['s'][a][1],GEO[k]['s'][b][0]+pos[k],GEO[k]['st'],GEO[k]['nk']) for k in REF]);PB=[affinity.translate(GEO[k]['g'][b],pos[k],0) for k in range(K)];best=None
    def at(k,i):
        g=GEO[k];A,B=g['g'][a],PB[k]
        if i<0:u,v=nearest_points(A,B);return bridge(A,B,np.array([(u.x+v.x)/2,(u.y+v.y)/2]),g['nk'],g['cap'])
        ra,lb=g['s'][a][1],g['s'][b][0]+pos[k];j=min((j for j in range(len(YG)) if not np.isnan(ra[j]+lb[j])),key=lambda j:abs(j-i))
        p=np.array([(ra[j]+lb[j])/2,YG[j]]);m=equal(p,np.array([1.,0.]),A,B);m=p if m is None else m
        return bridge(A,B,m,g['nk'],g['cap'])
    for t in range(7):                       # look at the join; if it leaves slits, try the next best height
        i=-1 if t==1 else int(np.argmin(S));W={k:at(k,i) for k in REF};bad=0
        for k in REF:
            U=unary_union([GEO[k]['g'][a],PB[k],Polygon(W[k]).buffer(0)]);V=U.buffer(4,8).buffer(-4,8);bad+=max(0,(V.area-U.area)/GEO[k]['st']-.45)+max(0,.42-(W[k][3,1]-W[k][12,1])/GEO[k]['nk'])*5
        if best is None or bad<best[0]-.05:best=(bad,i,W)
        if bad<.25 or(i>=0 and S[i]>50):break
        if t==1:continue
        S=S.copy();S[max(0,i-7):i+8]=99
    i=best[1];full=[best[2][k] if k in best[2] else at(k,i) for k in range(K)];cy=[(w[3,1]+w[12,1])/2 for w in full]
    if best[0]>.9 or max(cy)-min(cy)>70:full=straight(a,b,pos) or full          # no clean notch, or it jumps from one weight to the next
    out=[w-[p,0] for w,p in zip(full,pos)]
    return a,b,[p-x for p,x in zip(pos,X)],np.array(out),best[0]
def run(geo,jobs,ref):
    global GEO,REF
    GEO,REF=geo,ref
    with Pool(2) as p:return p.map(one,jobs,chunksize=20)
def share(R,tol,lean):
    """bridges that are the same to the eye use one glyph"""
    C=[];who=[]
    for a,b,_,w,_ in R:
        best=None
        if C:
            d=(np.abs(np.array(C)-w).max(axis=(2,3))*lean).max(axis=1);q=int(d.argmin());best=q if d[q]<=tol else None
        if best is None:C.append(w);best=len(C)-1
        who.append(best)
    return C,who
