"""Give the same letter the same points in every master: find where each point of the default drawing went, then refit every master on those points."""
import numpy as np,numba as nb,math
from shapely.geometry.polygon import orient
def rings(g):
    from shapes import gs
    out=[]
    for p in g:
        for q in gs(p):
            q=orient(q,-1)      # TrueType: outside runs clockwise
            out.append((0,np.array(q.exterior.coords)[:-1]))
            for r in q.interiors:
                a=np.array(r.coords)[:-1];x,y=a[:,0],a[:,1]
                if abs(np.dot(x,np.roll(y,1))-np.dot(y,np.roll(x,1)))/2>30:out.append((1,a))
    return out
def clean(P,eps=.35):
    k=[0]
    for i in range(1,len(P)):
        if np.hypot(*(P[i]-P[k[-1]]))>eps:k.append(i)
    if len(k)>2 and np.hypot(*(P[k[-1]]-P[0]))<=eps:k.pop()
    return P[k]
NS=420
def sample(P,h):
    """angle and curvature as clean functions of length, then samples by length and by turning"""
    P=clean(P);d=np.roll(P,-1,0)-P;l=np.hypot(d[:,0],d[:,1]);th=np.arctan2(d[:,1],d[:,0]);n=len(P)
    c=np.r_[0,np.cumsum(l)];L=c[-1];un=np.unwrap(np.r_[th,th[0]]);tot=un[-1]-un[0]
    ks,ka=[],[]
    for i in range(n):
        if l[i]>18:ks+= [c[i]+min(4,l[i]*.2),c[i+1]-min(4,l[i]*.2)];ka+=[un[i]]*2
        else:ks.append((c[i]+c[i+1])/2);ka.append(un[i])
    ks=np.array(ks);ka=np.array(ka);KS=np.r_[ks-L,ks,ks+L];KA=np.r_[ka-tot,ka,ka+tot]
    ang=lambda s:np.interp(np.mod(s,L),KS,KA)+np.floor(np.divide(s,L))*tot
    G=np.linspace(0,L,2400,endpoint=False);dl=max(1.5,.16*h);kap=(ang(G+dl)-ang(G-dl))/(2*dl)
    w=np.r_[0,np.cumsum((1/L+np.abs(kap)/(2*np.pi)*1.4)*(L/2400))];s=np.interp(np.linspace(0,w[-1],NS,endpoint=False),w,np.r_[G,L])
    i=np.clip(np.searchsorted(c,s,'right')-1,0,n-1);Q=P[i]+d[i]*((s-c[i])/l[i])[:,None]
    w2=max(3,.45*h)
    def jump(z):
        """how sharply the bend changes at z, in units of the pen radius"""
        return ((ang(z+w2)-ang(z+.08*h))-(ang(z-.08*h)-ang(z-w2)))/(w2-.08*h)*h
    return dict(P=P,c=c,L=L,Q=Q,s=s,ang=ang(s),A=ang,tot=tot,J=jump,h=h)
@nb.njit(cache=True)
def dtw(C,k):
    n,m=C.shape;D=np.full((n,m),1e18);B=np.zeros((n,m),np.int8);D[0,0]=C[0,k%m]
    for j in range(1,m//4):D[0,j]=D[0,j-1]+C[0,(k+j)%m]*1.2;B[0,j]=2
    for i in range(1,n):
        for j in range(m):
            c=C[i,(k+j)%m];b=D[i-1,j]+c*1.2;w=1
            if j>0:
                if D[i-1,j-1]+c<b:b=D[i-1,j-1]+c;w=0
                if D[i,j-1]+c*1.2<b:b=D[i,j-1]+c*1.2;w=2
            D[i,j]=b;B[i,j]=w
    j=m-1;best=1e18
    for q in range(m*3//4,m):
        if D[n-1,q]<best:best=D[n-1,q];j=q
    lo=np.full(n,m);hi=np.zeros(n,np.int64)-1;i=n-1
    while True:
        lo[i]=min(lo[i],j);hi[i]=max(hi[i],j)
        if i==0 and j==0:break
        w=B[i,j]
        if w==0:i-=1;j-=1
        elif w==1:i-=1
        else:j-=1
        if i<0 or j<0:break
    return best,(lo+hi)/2.0+k
def match(A,B):
    """for every sample of A, the position (fractional sample index) on B"""
    def nm(S):
        q=S['Q'];o=q.min(0);w=q.max(0)-o;w=np.maximum(w,60);return (q-o)/w
    a,b=nm(A),nm(B);dx=a[:,None]-b[None];C=(dx**2).sum(2)*7+(1-np.cos(A['ang'][:,None]-B['ang'][None]))*1.3
    order=np.argsort(C[0]);ks=[]
    for k in order:
        if all(min(abs(k-q),NS-abs(k-q))>4 for q in ks):ks.append(int(k))
        if len(ks)>=7:break
    return min((dtw(C,k) for k in ks),key=lambda r:r[0])
def at(S,s):
    s=s%S['L'];i=min(np.searchsorted(S['c'],s,'right')-1,len(S['P'])-1);P=S['P'];a,b=P[i],P[(i+1)%len(P)];l=S['c'][i+1]-S['c'][i]
    return a+(b-a)*((s-S['c'][i])/l)
def spos(S,j):
    """fractional sample index -> arc length"""
    f=j-math.floor(j);i=int(math.floor(j));k,q=divmod(i,NS);s0=S['s'][q]+k*S['L'];q2=i+1;k2,q2=divmod(q2,NS);s1=S['s'][q2]+k2*S['L'];return s0+(s1-s0)*f
def angat(S,j):
    i=int(math.floor(j));f=j-i;a=S['ang'][i%NS];b=S['ang'][(i+1)%NS];return a+((b-a+np.pi)%(2*np.pi)-np.pi)*f
def fit(P,t1,t2):
    """one cubic with fixed end directions; returns handles and worst error"""
    L=np.hypot(*(P[-1]-P[0]));d=np.hypot(*np.diff(P,axis=0).T);u=np.r_[0,np.cumsum(d)]
    if u[-1]<1e-6:return P[0],P[-1],0
    ln=u[-1];u=u/ln;best=None
    for it in range(6):
        b0,b1,b2,b3=(1-u)**3,3*u*(1-u)**2,3*u*u*(1-u),u**3
        A1=b1[:,None]*t1;A2=-b2[:,None]*t2;q=P-(b0+b1)[:,None]*P[0]-(b2+b3)[:,None]*P[-1]
        a,b,c=(A1*A1).sum(),(A1*A2).sum(),(A2*A2).sum();x,y=(A1*q).sum(),(A2*q).sum();det=a*c-b*b
        if abs(det)>1e-9*(a*c+1e-12):h=((x*c-y*b)/det,(y*a-x*b)/det)
        else:h=(ln/3,ln/3)
        h=[min(max(v,ln*.04),ln*.9) if np.isfinite(v) else ln/3 for v in h]
        C1=P[0]+t1*h[0];C2=P[-1]-t2*h[1];R=b0[:,None]*P[0]+b1[:,None]*C1+b2[:,None]*C2+b3[:,None]*P[-1];D=R-P;e=np.sqrt((D**2).sum(1)).max()
        if best is None or e<best[2]:best=(C1,C2,e)
        if e<.35:break
        d1=3*((1-u)**2)[:,None]*(C1-P[0])+6*(u*(1-u))[:,None]*(C2-C1)+3*(u*u)[:,None]*(P[-1]-C2);d2=6*(1-u)[:,None]*(C2-2*C1+P[0])+6*u[:,None]*(P[-1]-2*C2+C1)
        den=(d1*d1).sum(1)+(D*d2).sum(1);u=np.clip(u-np.where(np.abs(den)>1e-9,(D*d1).sum(1)/np.where(den==0,1,den),0),0,1);u=np.maximum.accumulate(u);u[0]=0;u[-1]=1
    return best
def solve(Rs,di,H,err=1.1):
    """Rs: the same ring in every master, H: pen radius there. Returns per master a list of (p0,c1,c2,p3)"""
    S=[sample(r,h) for r,h in zip(Rs,H)];A=S[di];J=[None if k==di else match(A,B)[1] for k,B in enumerate(S)]
    h=A['h'];g=np.arange(0,A['L'],1.0);v=A['J'](g);nd=[]
    for i in np.argsort(-np.abs(v)):
        if abs(v[i])<.6:break
        if all(min(abs(g[i]-q),A['L']-abs(g[i]-q))>.55*h for q,_ in nd):nd.append((float(g[i]),float(np.sign(v[i]))))
    if len(nd)<2:
        x=A['Q'];e=[int(np.argmax(x[:,1])),int(np.argmin(x[:,1]))];nd=[(float(A['s'][q]),0) for q in e]
    nd.sort();cache={}
    def pred(k,s):
        q,s0=divmod(s,A['L']);i=int(np.searchsorted(A['s'],s0,'right')-1)
        if i<0:i=NS-1;q-=1;s0+=A['L']
        a=A['s'][i];b=A['s'][(i+1)%NS]+(A['L'] if i==NS-1 else 0);f=(s0-a)/max(b-a,1e-9)
        j0=J[k][i];j1=J[k][(i+1)%NS]+(NS if i==NS-1 else 0);return spos(S[k],j0+(j1-j0)*f)+q*S[k]['L']
    # corners first: all of them together, kept in order round the letter
    n=len(nd);at0=[None]*len(S)
    for k,B in enumerate(S):
        if k==di:at0[k]=[s for s,_ in nd];continue
        hb=B['h'];Z=[];U=[]
        for s,g_ in nd:
            z=pred(k,s);c=z+np.linspace(-1.7*hb-6,1.7*hb+6,121);da=np.abs((B['A'](c)-A['A'](s)+np.pi)%(2*np.pi)-np.pi)
            u=(np.clip(B['J'](c)*g_,-.2,1.6) if g_ else 0)-.13*np.abs(c-z)/hb-da*.6;Z.append(c);U.append(u)
        r=int(np.argmax([u.max() for u in U]));z0=Z[r][int(np.argmax(U[r]))];best=None;o=[(r+q)%n for q in range(1,n)]
        ps=[];prev=np.array([0.0]);pz=np.array([z0]);bk=[]
        for q in o:
            c=Z[q]+(B['L'] if q<r else 0);m=np.maximum.accumulate(prev);w=np.maximum.accumulate(np.where(prev==m,np.arange(len(prev)),0))
            e=np.searchsorted(pz,c-.02*hb,'right')-1;ok=(e>=0)&(c<z0+B['L']-.02*hb);v=np.where(ok,m[np.maximum(e,0)],-1e6)+U[q];bk.append(w[np.maximum(e,0)]);prev=v;pz=c;ps.append(c)
        res={r:z0}
        if o:
            i=int(np.argmax(prev))
            for q in range(len(o)-1,-1,-1):
                res[o[q]]=ps[q][i];i=int(bk[q][i])
        a=[res[q] for q in range(n)];b0=a[0]
        at0[k]=[z-(B['L'] if (q<r) else 0) for q,z in enumerate(a)]
    P0={nd[q][0]:[at0[k][q] for k in range(len(S))] for q in range(n)}
    first=nd[0][0];P0[first+A['L']]=[z+S[k]['L'] for k,z in enumerate(P0[first])]
    def split(s0,s1,p0,p1,x,rnd):
        """same share of the bend on round parts, same share of the length on straight ones"""
        f=(x-s0)/(s1-s0);o=[];ta=A['A'](x)
        for k,B in enumerate(S):
            if k==di:o.append(x);continue
            a,b=p0[k],p1[k];u0,u1=B['A'](a),B['A'](b)
            if rnd and abs(u1-u0)>.3 and b-a>1:
                c=np.linspace(a,b,161);u=(B['A'](c)-u0)/(u1-u0);z=float(c[int(np.argmin(np.abs(u-.5)+.25*np.abs((c-a)/(b-a)-f)))])
            else:z=a+(b-a)*f
            o.append(z)
        return o
    def seg(p0,p1):
        r=[];w=[]
        for k,B in enumerate(S):
            a,b=p0[k],max(p1[k],p0[k]+.01)
            q=max(7,min(48,int((b-a)/4)));P=np.array([at(B,z) for z in np.linspace(a,b,q)]);u,v=B['A'](a),B['A'](b)
            c=fit(P,np.array([math.cos(u),math.sin(u)]),np.array([math.cos(v),math.sin(v)]));r.append((P[0],c[0],c[1],P[-1]));w.append(c[2])
        return r,max(w)
    out=[];worst=0;q=[z for z,_ in nd]+[first+A['L']];st=[(q[i],q[i+1],P0[q[i]],P0[q[i+1]],0) for i in range(n)][::-1]
    while st:
        s0,s1,p0,p1,d=st.pop();turn=abs(A['A'](s1)-A['A'](s0));r,w=seg(p0,p1)
        if d<5 and (turn>1.72 or (w>err and s1-s0>.5*h)):
            z=np.linspace(s0,s1,121);an=A['A'](z);hi=an.max()-max(an[0],an[-1]);lo=min(an[0],an[-1])-an.min();inf=0
            if max(hi,lo)>.1:      # the bend changes side: the point belongs exactly there
                inf=1 if hi>=lo else -1;x=float(z[int(np.argmax(an*inf))])
            elif turn>.5:u=np.abs(an-an[0]);x=float(z[1:-1][int(np.argmin(np.abs(u[1:-1]-turn/2)))])
            else:x=(s0+s1)/2
            if x-s0<.12*h or s1-x<.12*h:x=(s0+s1)/2;inf=0
            if s1-s0>.3*h:
                pm=split(s0,s1,p0,p1,x,turn>.5 and not inf)
                if inf:
                    for k,B in enumerate(S):
                        if k==di or p1[k]-p0[k]<2:continue
                        c=np.linspace(p0[k],p1[k],161);v=B['A'](c)*inf;i=int(np.argmax(v))
                        if 6<i<154:pm[k]=float(c[i])
                st.append((x,s1,pm,p1,d+1));st.append((s0,x,p0,pm,d+1));continue
        out.append(r);worst=max(worst,w)
    return [[s[k] for s in out] for k in range(len(S))],worst
