"""Final outlines. Straight edges become one true line; everything between them becomes a chain of
quadratics with only the off-curve points stored, so every join is smooth in every master and in between."""
import numpy as np,math
import track as K
from track import sample,match,clean,NS,spos
WHY=0;TAU=2*math.pi;DBG=0;STEP=.36;EVEN=.035;FALL=[0]
wrap=lambda a:(a+math.pi)%TAU-math.pi
def features(P):
    """sharp corners and straight runs of a dense ring: corners [s], runs [(s0,s1,angle)]"""
    n=len(P);d=np.roll(P,-1,0)-P;l=np.hypot(d[:,0],d[:,1]);th=np.arctan2(d[:,1],d[:,0]);c=np.r_[0,np.cumsum(l)];L=c[-1]
    t=wrap(th-np.roll(th,1));cor=[float(c[i]) for i in range(n) if abs(t[i])>math.radians(24)]
    i0=int(np.argmax(np.abs(t)));runs=[];i=0
    while i<n:
        j=i;q=(i0+i)%n;a=0.0
        while j+1<n and abs(t[(i0+j+1)%n])<math.radians(.35):
            b=a+t[(i0+j+1)%n]
            if abs(b)>math.radians(.35):break
            a=b;j+=1
        s0=c[q];s1=s0+l[[(i0+z)%n for z in range(i,j+1)]].sum();e=P[(i0+j+1)%n]-P[q]
        if s1-s0>6 and l[[(i0+z)%n for z in range(i,j+1)]].max()>max(6,.12*(s1-s0)):runs.append((float(s0),float(s1),math.atan2(e[1],e[0])))
        i=j+1
    return cor,runs,L
def pt(S,s):
    return K.at(S,s)
def basis(n,u,P0,P1,d0,d1,per):
    """points of the chain at u as a linear function of the unknowns"""
    m=len(u);i=np.clip(u.astype(int),0,n-1);t=u-i;W=np.zeros((m,n));C=np.zeros((m,2));r=np.arange(m)
    a,b,c=(1-t)**2,2*t*(1-t),t*t;W[r,i]+=b
    if per:W[r,i]+=(a+c)/2;W[r,(i-1)%n]+=a/2;W[r,(i+1)%n]+=c/2
    else:
        f=i==0;C[f]+=a[f,None]*P0;g=~f;W[r[g],i[g]]+=a[g]/2;W[r[g],i[g]-1]+=a[g]/2
        f=i==n-1;C[f]+=c[f,None]*P1;g=~f;W[r[g],i[g]]+=c[g]/2;W[r[g],i[g]+1]+=c[g]/2
    return W,C
def fit(D,u,n,P0,P1,d0,d1,per,it=9):
    """least squares controls; end controls stay on the line they leave from"""
    ln=np.hypot(*np.diff(D,axis=0).T).sum()
    if n==1 and d0 is not None and d1 is not None and not per:     # one control: exactly where the two directions meet
        q=P1-P0;c=d0[0]*d1[1]-d0[1]*d1[0]
        if abs(c)<1e-3:return P0[None]+q/2,np.full(len(D),9e3)
        al=(q[0]*d1[1]-q[1]*d1[0])/c;be=(q[1]*d0[0]-q[0]*d0[1])/-c
        if not(0<al<ln and 0<be<ln):return P0[None]+q/2,np.full(len(D),9e3)
        x=(P0+d0*al)[None];v=np.linspace(0,1,60)[:,None];C=(1-v)**2*P0+2*v*(1-v)*x+v*v*P1
        return x,np.sqrt(((D[:,None]-C[None])**2).sum(2).min(1))
    N=2*n;T=np.zeros((N,0));cols=[];off=np.zeros(N)
    for q in range(n):
        if not per and q==0 and d0 is not None:v=np.zeros(N);v[0:2]=d0;cols.append(v);off[0:2]=P0
        elif not per and q==n-1 and d1 is not None:v=np.zeros(N);v[N-2:]=-d1;cols.append(v);off[N-2:]=P1
        else:
            for z in(0,1):v=np.zeros(N);v[2*q+z]=1;cols.append(v)
    T=np.array(cols).T;X=None;best=None
    for k in range(it):
        W,C=basis(n,u,P0,P1,d0,d1,per);A=np.zeros((2*len(u),N));A[0::2,0::2]=W;A[1::2,1::2]=W
        b=(D-C).ravel()-A@off;AT=A@T
        if X is None:G=AT.T@AT+np.eye(AT.shape[1])*1e-6;X=np.linalg.solve(G,AT.T@b);X0=X
        else:lam=len(u)*2e-4;X=np.linalg.solve(AT.T@AT+np.eye(AT.shape[1])*lam,AT.T@b+lam*X0)
        x=(T@X+off).reshape(n,2)
        if not per:       # an end control never runs backwards
            if d0 is not None and X[0]<.5:x[0]=P0+d0*.5
            if d1 is not None and X[-1]<.5:x[-1]=P1-d1*.5
            if d0 is not None and X[0]>.75*ln:x[0]=P0+d0*.75*ln
            if d1 is not None and X[-1]>.75*ln:x[-1]=P1-d1*.75*ln
        if np.abs(x-D.mean(0)).max()>1.2*ln+2:X=X0 if k else np.zeros_like(X);x=(T@X+off).reshape(n,2)
        R=W@x+C;e=R-D
        h=.01;um,up=np.maximum(u-h,0),np.minimum(u+h,n-1e-9)
        if per:um,up=u-h,u+h
        f=lambda v:(lambda q:q[0]@x+q[1])(basis(n,np.mod(v,n) if per else v,P0,P1,d0,d1,per))
        dv=(f(up)-f(um))/(up-um)[:,None];nn=(dv**2).sum(1)+1e-9;st=(e*dv).sum(1)/nn;er=np.sqrt(np.maximum((e**2).sum(1)-st**2*nn,0))
        if np.abs(x-D.mean(0)).max()>1.2*ln+2:er=er+500
        if best is None or er.max()<best[1].max()-1e-3:best=(x.copy(),er)
        u=u-np.clip(st,-.25,.25)*.9
        if per:u=np.mod(u,n)
        else:u=np.clip(np.maximum.accumulate(u),0,n-1e-9)
    return best
def tangent_chain(P,T,n,d0,d1):
    """Controls where neighbouring tangents of the ink meet, spaced so that every stored-by-itself join falls exactly
    halfway between two controls. The chain touches the ink with the right direction at every join, so the bend stays even."""
    m=len(P);sg=np.sign(((T[:-1,0]*T[1:,1]-T[:-1,1]*T[1:,0])).sum()) or 1.
    def run(t):
        c=P[0]+d0*t;X=[c];i=0
        for j in range(n):
            g=(T[i:,0]*(c[1]-P[i:,1])-T[i:,1]*(c[0]-P[i:,0]))*sg      # starts <=0 and turns positive where the tangent passes through c
            q=np.nonzero(g[1:]>0)[0]
            if len(q)==0:return 1,X
            h=int(q[0]);w=-g[h]/(g[h+1]-g[h]) if g[h+1]!=g[h] else 0.;w=min(1.,max(0.,w)) if h else 1.;p=P[i+h]*(1-w)+P[i+h+1]*w;u=T[i+h]*(1-w)+T[i+h+1]*w;u=u/np.hypot(*u);i=i+h if h else i+1
            if j==n-1:return -1,X
            r=np.hypot(*(p-c));c=p+u*r;X.append(c)
            if i>=m-2:return 1,X
        return -1,X
    ln=np.hypot(*np.diff(P,axis=0).T).sum();lo,hi=1e-3,ln;b=None
    for _ in range(38):
        t=(lo+hi)/2;f,X=run(t)
        if f>0:hi=t
        else:lo=t;b=X
    if b is None or len(b)<n:return None
    x=np.array(b);k=(P[-1]-x[-1])@d1
    if k<=0 or np.hypot(*(P[-1]-x[-1]))>ln:return None
    x[-1]=P[-1]-d1*k;return x
def poly_gap(D,C):
    """largest distance from the points D to the broken line C"""
    a,b=C[:-1],C[1:];d=b-a;q=np.clip(((D[:,None]-a[None])*d[None]).sum(2)/np.maximum((d*d).sum(1),1e-12)[None],0,1);return np.sqrt((((a[None]+d[None]*q[...,None])-D[:,None])**2).sum(2).min(1))
def chain_error(D,x,P0,P1):
    """both ways: nothing of the ink is missed, and the curve goes nowhere the ink does not"""
    n=len(x);A=[P0]+[(x[i]+x[i+1])/2 for i in range(n-1)]+[P1];v=np.linspace(0,1,14)[:,None];C=np.concatenate([(1-v)**2*A[i]+2*v*(1-v)*x[i]+v*v*A[i+1] for i in range(n)])
    return np.r_[poly_gap(D,C),poly_gap(C[::2],D)]
def onstroke(S,sk,raw):
    """for every sample of an outline: the spot on the strokes of the default drawing it belongs to, and how far out it sits"""
    from shapely.geometry import LineString,Point
    import shapely
    P=shapely.points(S['Q']);D=[];X=[]
    for a,b in zip(sk,raw):
        a=np.array(a,float);b=np.array(b,float)
        if len(a)<2 or np.hypot(*np.diff(a,axis=0).T).sum()<1e-6:D.append(np.hypot(*(S['Q']-a[0]).T));X.append(np.repeat(b[:1],len(S['Q']),0));continue
        L=LineString(a);c=np.r_[0,np.cumsum(np.hypot(*np.diff(a,axis=0).T))];s=shapely.line_locate_point(L,P);i=np.interp(s,c,np.arange(len(a)));D.append(shapely.distance(L,P));X.append(np.c_[np.interp(i,np.arange(len(b)),b[:,0]),np.interp(i,np.arange(len(b)),b[:,1])])
    D=np.array(D);w=np.exp(-((D-D.min(0))/(.18*S['h']))**2);w/=w.sum(0)
    cap=np.zeros(len(S['Q']),int);q=0          # which full round end, if any, the sample lies on
    for a in sk:
        a=np.array(a,float)
        for e in(0,-1):
            q+=1
            if len(a)<2:continue
            z=1
            while z<len(a)-1 and np.hypot(*(a[e]-a[z if e==0 else -1-z]))<2:z+=1
            d=a[e]-a[z if e==0 else -1-z];d=d/max(1e-9,np.hypot(*d));v=S['Q']-a[e];l=np.hypot(*v.T);r=l.min()
            if r<.6*S['h']:continue
            on=(l<r*1.1+1)&((v@d)/np.maximum(l,1e-9)>.12)
            if on.any() and ((v[on]@d)/l[on]).max()>.97:cap[on]=q
    return (np.array(X)*w[...,None]).sum(0),D.min(0)/S['h'],cap
def joint(A,B,fa,fb,wp=9,wa=1.3,wo=.25,wc=1.2):
    """match two outlines by their place on the strokes"""
    (a,p,ea),(b,q,eb)=fa,fb;o=a.max(0)-a.min(0);w=np.maximum(np.maximum(o,o.max()*.4),60)
    C=(((a[:,None]-b[None])/w)**2).sum(2)*wp+(1-np.cos(A['ang'][:,None]-B['ang'][None]))*wa+np.minimum(np.abs(p[:,None]-q[None]),1.5)*wo+(ea[:,None]!=eb[None])*wc
    ks=[]
    for k in np.argsort(C[0]):
        if all(min(abs(k-z),NS-abs(k-z))>4 for z in ks):ks.append(int(k))
        if len(ks)>=5:break
    return min((K.dtw(C,k) for k in ks),key=lambda r:r[0])[1]
def joints(Rs,H,SK,W=(9,1.3,.25)):
    """matches of one ring from the default drawing to every master"""
    if any(s is None for s in SK) or len({tuple(len(k) for k in s) for s in SK})>1:return None
    S=[sample(clean(r,.05),h) for r,h in zip(Rs,H)];F=[onstroke(s,k,SK[0]) for s,k in zip(S,SK)];return [None]+[joint(S[0],s,F[0],f,*W) for s,f in zip(S[1:],F[1:])]
def capends(Rs,H,SK,CL):
    """the two spots where every round end begins and stops, in every master: they must be points there"""
    from shapely.geometry import LinearRing,Point
    if any(s is None for s in SK) or len({tuple(len(k) for k in s) for s in SK})>1:return []
    A=[LinearRing(r) for r in Rs];O=[]
    for i in range(len(SK[0])):
        for e in(0,-1):
            o=([],[]);ok=len(SK[0][i])>1
            for k in range(len(Rs)):
                if not ok:break
                a=np.array(SK[k][i],float);z=1
                while z<len(a)-1 and np.hypot(*(a[e]-a[z if e==0 else -1-z]))<2:z+=1
                d=a[e]-a[z if e==0 else -1-z];d=d/max(1e-9,np.hypot(*d));r=A[k].distance(Point(a[e]))
                if r<.6*H[k] or r>1.3*H[k] or A[k].distance(Point(a[e]+d*r))>.3*H[k]:ok=False;break
                h=r/CL[k]
                for q,s in zip(o,(1,-1)):
                    p=Point(a[e]+np.array([-d[1]*s*h,d[0]*s*h*CL[k]]));q.append((A[k].project(p),A[k].distance(p)/H[k]))
            if ok:
                for q in o:
                    if max(x[1] for x in q)<.4:O.append([x[0] for x in q])
    return O
def solve(Rs,H,tol=.5,J=None,guide=1.5,edge=32,fix=()):
    """J: the walked matches, guide: how far a guide may look for its spot, edge: how much a straight edge may turn"""
    Rs=[clean(r,.05) for r in Rs];S=[sample(r,h) for r,h in zip(Rs,H)];A=S[0];J=J or [None]+[match(A,B)[1] for B in S[1:]];NM=len(S)
    F=[features(s['P']) for s in S];LA=A['L']
    def pred(k,s):
        if k==0:return s
        q,s0=divmod(s,LA);i=int(np.searchsorted(A['s'],s0,'right')-1)
        if i<0:i=NS-1;q-=1;s0+=LA
        a=A['s'][i];b=A['s'][(i+1)%NS]+(LA if i==NS-1 else 0);f=(s0-a)/max(b-a,1e-9);j0=J[k][i];j1=J[k][(i+1)%NS]+(NS if i==NS-1 else 0)
        return spos(S[k],j0+(j1-j0)*f)+q*S[k]['L']
    near=lambda x,t,L:x+L*round((t-x)/L)
    # corners
    cor=[]
    if len({len(f[0]) for f in F})==1 and F[0][0]:
        n=len(F[0][0]);tab=[F[0][0]]
        for k in range(1,NM):
            Lk=S[k]['L'];p=[pred(k,s) for s in F[0][0]];b=None
            for r in range(n):
                v=[near(F[k][0][(i+r)%n],p[i],Lk) for i in range(n)];e=sum(abs(x-y) for x,y in zip(v,p))
                if b is None or e<b[0]:b=(e,v)
            tab.append(b[1])
        cor=[('c',[tab[k][i] for k in range(NM)]) for i in range(n)]
    elif any(f[0] for f in F):print('corner count differs',[len(f[0]) for f in F])
    # straight edges present in every master
    lines=[]
    for s0,s1,an in sorted(F[0][1],key=lambda r:r[0]-r[1]):
        if s1-s0<20:continue
        e=[(s0,s1)]
        for k in range(1,NM):
            Lk=S[k]['L'];m=pred(k,(s0+s1)/2);lo,hi=pred(k,s0),pred(k,s1);b=None
            for a,z,t in F[k][1]:
                if abs(wrap(t-an))>math.radians(edge):continue
                q=near((a+z)/2,m,Lk)-(a+z)/2;a,z=a+q,z+q;ov=min(z,hi)-max(a,lo)
                if ov>0 and (b is None or ov>b[0]):b=(ov,a,z)
            if b is None:       # in this master the edge has shrunk to nothing: keep its flattest spot
                w=.35*(hi-lo)+.4*S[k]['h'];c=np.linspace(m-w,m+w,81);f=S[k]['A'];da=np.abs(wrap(f(c)-an));q=np.abs(f(c+3)-f(c-3))+np.abs(c-m)/w*.05+(da>math.radians(32))*9;i=int(np.argmin(q))
                if q[i]>.35:break
                b=(0,float(c[i])-1,float(c[i])+1)
            e.append(b[1:])
        if len(e)==NM:lines.append(e)
    ev=[(e[0][0],'l',e) for e in lines]
    for _,c in cor:
        if not any(min(abs(c[0]-near(z,c[0],LA)) for z in e[0])<.6 for e in lines):ev.append((c[0],'c',[(x,x) for x in c]))
    ev.sort(key=lambda q:q[0])
    # keep only what stays in order in every master
    def ordered(ev):
        for k in range(NM):
            for i in range(len(ev)):
                a=ev[i][2][k];b=ev[(i+1)%len(ev)][2][k];w=S[k]['L'] if i==len(ev)-1 else 0
                if b[0]+w-a[1]<-.6:return i,k
        return None
    while ev:
        r=ordered(ev)
        if r is None:break
        i=r[0];j=(i+1)%len(ev);z=min((i,j),key=lambda q:(ev[q][2][0][1]-ev[q][2][0][0]) if ev[q][1]=='l' else 1e9);ev.pop(z)
    # inner guides: where the bend changes abruptly
    h=A['h'];g=np.arange(0,LA,1.0);v=A['J'](g);nd=[]
    for i in np.argsort(-np.abs(v)):
        if abs(v[i])<.6 or not guide:break
        s=float(g[i])
        if any(e[1]=='l' and min(abs(s-near(z,s,LA)) for z in e[2][0])<.5*h or e[2][0][0]-1<near(s,(e[2][0][0]+e[2][0][1])/2,LA)<e[2][0][1]+1 for e in ev):continue
        if all(abs(s-near(q[0],s,LA))>.6*h for q in nd):nd.append((s,float(np.sign(v[i]))))
    def place(s,sg):
        o=[s]
        for k in range(1,NM):
            B=S[k];hb=B['h'];z=pred(k,s);c=z+np.linspace(-guide*hb-4,guide*hb+4,121)
            u=np.clip(B['J'](c)*sg,-.2,1.6)-.2*np.abs(c-z)/hb-np.abs(wrap(B['A'](c)-A['A'](s)))*.6;o.append(float(c[int(np.argmax(u))]))
        return o
    nd=[place(*q) for q in sorted(nd)]
    if len(fix):
        fx=[]
        for c in fix:            # as arc length close to where the walk expects them
            s=c[0]%LA;v=[s]+[near(c[k],pred(k,s),S[k]['L']) for k in range(1,NM)]
            if all(abs(v[k]-pred(k,s))<2.2*S[k]['h'] for k in range(1,NM)):fx.append(v)
        nd=[n for n in nd if all(abs(near(n[0],v[0],LA)-v[0])>.5*h for v in fx)]+fx;nd.sort(key=lambda c:c[0])
    out=[[] for _ in S];worst=0
    def bend(k,x,y):z=np.linspace(x,y,60);return np.abs(np.diff(S[k]['A'](z))).sum()
    def share(k,x,y,n=80):
        """how far along the bend each spot between x and y is, 0..1"""
        w=np.linspace(x,y,n);t=bend(k,x,y)
        f=np.r_[0,np.cumsum(np.abs(np.diff(S[k]['A'](w)))/max(1e-6,t)*.75+.25/(n-1))] if t>.12 else np.linspace(0,1,n)
        return w,f/f[-1]
    def piece(a,b,d0,d1,per,dep=0):
        """one smooth stretch between two anchors, the same number of controls in every master"""
        nonlocal worst
        if per:
            t0=[np.array([math.cos(S[k]['A'](a[k])),math.sin(S[k]['A'](a[k]))]) for k in range(NM)];return piece(a,b,t0,t0,False,dep)
        if d0 is not None and d1 is not None and dep<9:
            tab=[];ex=[]
            for k in range(NM):
                z=np.linspace(a[k],b[k],420);an=S[k]['A'](z);an=np.r_[math.atan2(d0[k][1],d0[k][0]),an[1:-1],math.atan2(d1[k][1],d1[k][0])]
                an[0]=an[1]+wrap(an[0]-an[1]);an[-1]=an[-2]+wrap(an[-1]-an[-2]);tab.append((z,np.array([pt(S[k],c) for c in z]),an))
            U=[max(an.max()-max(an[0],an[-1]),0) for _,_,an in tab];V=[max(min(an[0],an[-1])-an.min(),0) for _,_,an in tab]
            for W,pick in((U,np.argmax),(V,np.argmin)):              # the bend changes side: a join goes exactly there, in every master
                if max(W)>EVEN and max(W)==max(max(U),max(V)):
                    i=[int(pick(an[5:-5]))+5 for _,_,an in tab];ok=[W[k]>max(.012,.12*max(W)) and 12<i[k]<408 for k in range(NM)]
                    if any(ok):
                        fr=float(np.mean([i[k]/419 for k in range(NM) if ok[k]]));i=[i[k] if ok[k] else int(round(fr*419)) for k in range(NM)]
                        mid=[float(tab[k][0][i[k]]) for k in range(NM)];dm=[np.array([math.cos(tab[k][2][i[k]]),math.sin(tab[k][2][i[k]])]) for k in range(NM)]
                        piece(a,mid,d0,dm,False,dep+1);piece(mid,b,dm,d1,False,dep+1);return
            tr=max(abs(an[-1]-an[0]) for _,_,an in tab);n=max(1,math.ceil(tr/STEP));wob=max(max(U),max(V))
            if wob<EVEN*1.6:
                def ctl(q,an,n,k):
                    if abs(an[-1]-an[0])<.03:return q[0]+(q[-1]-q[0])*((2*np.arange(n)+1)/(2*n))[:,None]
                    up=an if an[-1]>an[0] else -an;mo=(np.maximum.accumulate(up)+np.minimum.accumulate(up[::-1])[::-1])/2;mo=np.clip(mo,up[0],up[-1])+np.linspace(0,1e-6,len(up));mo=mo if an[-1]>an[0] else -mo
                    return tangent_chain(q,np.c_[np.cos(mo),np.sin(mo)],n,d0[k],d1[k])
                for n in range(n,n+9):
                    X=[ctl(q,an,n,k) for k,(_,q,an) in enumerate(tab)]
                    if any(x is None for x in X):continue
                    er=max(chain_error(tab[k][1][np.r_[0:419:7,419]],X[k],tab[k][1][0],tab[k][1][-1]).max() for k in range(NM))
                    if er<.6:
                        worst=max(worst,er)
                        for k in range(NM):out[k].append([tab[k][1][0],*X[k],tab[k][1][-1]])
                        return
        if dep<2 and min(b[k]-a[k] for k in range(NM))>8 and max(bend(k,a[k],b[k]) for k in range(NM))>.6:
            mid=[]
            for k in range(NM):w,f=share(k,a[k],b[k]);mid.append(float(np.interp(.5,f,w)))
            dm=[np.array([math.cos(S[k]['A'](mid[k])),math.sin(S[k]['A'](mid[k]))]) for k in range(NM)]
            piece(a,mid,d0,dm,False,dep+1);piece(mid,b,dm,d1,False,dep+1);return
        FALL[0]+=1          # the last resort: short single curves, each leaving in the true direction of the ink
        t=max(bend(k,a[k],b[k]) for k in range(NM));best=None
        for n in range(max(1,math.ceil(t/.45)),max(1,math.ceil(t/.45))+6):
            res=[];er=0
            for k in range(NM):
                w,f=share(k,a[k],b[k],160);z=np.interp(np.linspace(0,1,n+1),f,w);z[0],z[-1]=a[k],b[k];p=[pt(S[k],c) for c in z];u=[np.array([math.cos(S[k]['A'](c)),math.sin(S[k]['A'](c))]) for c in z]
                if d0 is not None:u[0]=d0[k]
                if d1 is not None:u[-1]=d1[k]
                g=[]
                for i in range(n):
                    q=p[i+1]-p[i];c=u[i][0]*u[i+1][1]-u[i][1]*u[i+1][0];L_=np.hypot(*q);x=(p[i]+p[i+1])/2
                    if abs(c)>1e-3:
                        al=(q[0]*u[i+1][1]-q[1]*u[i+1][0])/c;be=(u[i][0]*q[1]-u[i][1]*q[0])/c
                        if .02*L_<al<1.6*L_ and .02*L_<be<1.6*L_:x=p[i]+u[i]*al
                    g.append((p[i],x,p[i+1]));m=np.linspace(z[i],z[i+1],14);er=max(er,chain_error(np.array([pt(S[k],c_) for c_ in m]),x[None],p[i],p[i+1]).max())
                res.append(g)
            if best is None or er<best[0]:best=(er,res)
            if er<.5:break
        worst=max(worst,best[0])
        for k in range(NM):out[k]+=[list(q) for q in best[1][k]]
    def chain(a,b,d0,d1,per=False):
        mid=[]
        for q in nd:
            w=round(((a[0]+b[0])/2-q[0])/LA);c=[q[k]+w*S[k]['L'] for k in range(NM)]
            if all(a[k]+.2*S[k]['h']<c[k]<b[k]-.2*S[k]['h'] for k in range(NM)):mid.append(c)
        mid.sort(key=lambda c:c[0]);kp=[]
        for c in mid:
            if not kp or all(c[k]>kp[-1][k]+.2*S[k]['h'] for k in range(NM)):kp.append(c)
        an=[a]+kp+[b];ds=[d0]+[[np.array([math.cos(S[k]['A'](c[k])),math.sin(S[k]['A'](c[k]))]) for k in range(NM)] for c in kp]+[d1]
        for i in range(len(an)-1):piece(an[i],an[i+1],ds[i],ds[i+1],False)
    if not ev:
        while len(nd)>1:      # keep the guides in the same order everywhere
            w=[sum(1 for k in range(NM) if not nd[(i+1)%len(nd)][k]+(S[k]['L'] if i==len(nd)-1 else 0)>nd[i][k]+.15*S[k]['h']) for i in range(len(nd))]
            if not any(w):break
            nd.pop(max(range(len(nd)),key=lambda i:w[i]+w[i-1]))
        if len(nd)<2:
            a=[pred(k,float(A['s'][0])) for k in range(NM)];piece(a,[a[k]+S[k]['L'] for k in range(NM)],None,None,True)
        else:
            d=[np.array([math.cos(S[k]['A'](nd[0][k])),math.sin(S[k]['A'](nd[0][k]))]) for k in range(NM)];chain(nd[0],[nd[0][k]+S[k]['L'] for k in range(NM)],d,d)
        return out,worst
    def dirn(e):
        r=[]
        for k in range(NM):p=pt(S[k],e[k][1])-pt(S[k],e[k][0]);r.append(p/np.hypot(*p))
        return r
    for i,(s,ty,e) in enumerate(ev):
        if ty=='l':
            for k in range(NM):out[k].append([pt(S[k],e[k][0]),pt(S[k],e[k][1])])
        _,t2,f=ev[(i+1)%len(ev)];w=1 if i==len(ev)-1 else 0
        a=[e[k][1] for k in range(NM)];b=[f[k][0]+w*S[k]['L'] for k in range(NM)]
        if max(y-x for x,y in zip(a,b))<2.6:continue
        def lead(line,z,sg):
            r=[]          # past a sharp corner the curve starts in its own direction, not the line's
            for k in range(NM):
                g=min(3,(b[k]-a[k])*.3);p=(pt(S[k],z[k]+sg*g)-pt(S[k],z[k]))*sg;t=p/max(1e-9,np.hypot(*p));r.append(line[k] if line is not None and line[k]@t>.9 else t)
            c=[line is not None and line[k]@r[k]>.9 for k in range(NM)]
            return line if line is not None and sum(c)>NM/2 else r
        chain(a,b,lead(dirn(e) if ty=='l' else None,a,1),lead(dirn(f) if t2=='l' else None,b,-1))
    # close tiny gaps where two lines meet in a corner
    for k in range(NM):
        for i in range(len(out[k])):out[k][i-1][-1]=out[k][i][0]
    return out,worst

import numba as nb
@nb.njit(cache=True)
def settle(P,on,sm,X):
    """whole-number points that keep the smooth joins smooth: P exact, X rounded, sm marks smooth joins, on==2 is locked"""
    n=len(P)
    def turn(a,b,c):
        ux,uy,vx,vy=X[b,0]-X[a,0],X[b,1]-X[a,1],X[c,0]-X[b,0],X[c,1]-X[b,1]
        q=np.hypot(ux,uy)*np.hypot(vx,vy)
        return 0.0 if q<1e-9 else abs((ux*vy-uy*vx)/q)*57.3+(180.0 if ux*vx+uy*vy<0 else 0.0)
    for it in range(4):
        for i in range(n):
            if on[i]==2:continue
            js=[(i-1)%n,i,(i+1)%n];use=[j for j in js if sm[j]]
            if len(use)==0:continue
            bx,by=X[i,0],X[i,1];rx,ry=round(P[i,0]),round(P[i,1]);best=1e18;kx,ky=bx,by
            for dx in(-1,0,1):
                for dy in(-1,0,1):
                    X[i,0]=rx+dx;X[i,1]=ry+dy;d=(X[i,0]-P[i,0])**2+(X[i,1]-P[i,1])**2
                    if d>1.3:continue
                    c=d*.25
                    for j in use:c+=min(turn((j-1)%n,j,(j+1)%n),20.0)
                    if c<best-1e-9:best=c;kx,ky=X[i,0],X[i,1]
            X[i,0]=kx;X[i,1]=ky
    return X
