# Mekkdo DO: every opening inside a letter is cut as a D or an O.
# D stands for the letters that lean on a stem, O for the round ones. A lying D (d) sits where the opening is flat below, a hanging one (h) where it is flat above.
from shapely.prepared import prep
CUT={**{c:'D' for c in 'D P R a d g q b p Thorn thorn a.alt P.sc D.sc R.sc Thorn.sc sad tah'.split()},**{c:'DD' for c in 'B B.sc'.split()},
 **{c:'O' for c in 'O Q o zero six nine six.alt nine.alt O.sc Q.sc zero.osf num.zero num.six num.nine feh qaf waw meem heh.s heh.f ordmasculine uni0665 uni0669 eth'.split()},
 **{c:'OO' for c in 'eight num.eight percent heh.m'.split()},**{c:'d' for c in 'e A A.sc four four.alt num.four ordfeminine'.split()},'dcroat':'D','ae':'Dd','oe':'Od','at':'O','hehd.f':'DO','ain':'h','heh.i':'DO','hehd.s':'DO'}
def rule(n):
    if n in CUT:return CUT[n]
    p=n.split('.')
    for i in range(len(p),0,-1):
        if '.'.join(p[:i]) in CUT and (len(p[0])>2 or n.endswith('.sc')) and (p[0] in AB):return CUT['.'.join(p[:i])]
    return None
OLEAN=[0]            # the round opening leans with the letters only where they are narrow or wide; at the normal width it is a true circle
def opening(ch,cx,cy,rx,ry):
    """one opening as a ring of curves, running the other way round than the letter"""
    a=math.radians(45);u=1/math.cos(a/2);rot={'D':0,'d':1,'h':3}.get(ch,0)
    if ch=='O':
        P=[(math.cos(a*i),math.sin(a*i)) for i in range(9)];Z=[(u*math.cos(a*(i+.5)),u*math.sin(a*(i+.5))) for i in range(8)];seg=[[P[0],*Z,P[8]]];f=lambda x,y:(cx+x*rx+OLEAN[0]*y*ry,cy+y*ry)
    else:
        e=.07;arc=[(0,-1)]+[(u*math.cos(-math.pi/2+a*(i+.5)),u*math.sin(-math.pi/2+a*(i+.5))) for i in range(4)]+[(0,1)]
        seg=[arc,[(0,1),(-1+e,1)],[(-1+e,1),(-1,1),(-1,1-e)],[(-1,1-e),(-1,-1+e)],[(-1,-1+e),(-1,-1),(-1+e,-1)],[(-1+e,-1),(0,-1)]]
        R=lambda x,y:[(x,y),(-y,x),(-x,-y),(y,-x)][rot]
        def f(x,y):x,y=R(x,y);return cx+x*rx+SL*y*ry,cy+y*ry
    return [[np.array(f(*p),float) for p in s] for s in seg]
def biggest(H,ch,q,e,ng=13):
    """the largest opening of this shape that fits the old one"""
    G=H.buffer(e,16);x0,y0,x1,y1=H.bounds;T=prep(G);best=(0,)
    for gx in np.linspace(.3,.7,ng):
        for gy in np.linspace(.3,.7,ng):
            cy=y0+(y1-y0)*gy;cx=x0+(x1-x0)*gx+SL*(cy-(y0+y1)/2)*.6;lo,hi=0,(y1-y0)/2+e+5
            if best[0] and not T.contains(flatr(opening(ch,cx,cy,best[0]*q,best[0]))):continue
            for _ in range(11 if ng>5 else 7):
                r=(lo+hi)/2
                if T.contains(flatr(opening(ch,cx,cy,r*q,r))):lo=r
                else:hi=r
            if lo>best[0]:best=(lo,cx,cy)
    return best
def cut(n,ks=None):
    w=rule(n);R0=S[n][0];A0=[flatr(r) for r in R0];big=max(A0,key=lambda p:p.area);sg=lambda r:np.sign(sum(a[0]*b[1]-b[0]*a[1] for a,b in zip(list(flatr(r).exterior.coords),list(flatr(r).exterior.coords)[1:])))
    s0=sg(R0[A0.index(big)]);H=[i for i,r in enumerate(R0) if sg(r)!=s0]
    if len(H)!=len(w):return None
    H.sort(key=lambda i:(-A0[i].centroid.y if n[0] in 'B8' or n.startswith(('eight','num.eight','heh.m')) else A0[i].centroid.x));out={}
    for k in(ks if ks is not None else range(NM)):
        M=MS[k];R=[r for r in S[n][k]];z=max(0,M.loc[0]-400)/500
        for i,ch in zip(H,w):
            P=flatr(S[n][k][i]);P=P.buffer(0);x0,y0,x1,y1=P.bounds;asp=((x1-x0)-SL*(y1-y0)*.7)/(y1-y0)
            q=max(.55,min(1.9,asp)) if ch!='O' else max(.5,min(1.8,M.xs**.9));q=1+(q-1)*(.9 if ch!='O' else 1)
            if ch in'D' :q=max(.6,min(1.5,M.xs**.8*(1 if n in('sad','tah') or asp<1.25 else 1.2)))
            OLEAN[0]=0 if M.loc[1]==100 else SL*(.8 if M.loc[1]<100 else .5)
            if M.loc[1]!=100:           # the proportion that leaves the most light
                t=[(lambda b:(b[0]**2*c,c))(biggest(P,ch,c,M.h*.16*z+1,3)) for c in((.45,.55,.66,.8,.95) if M.loc[1]<100 else (.9,1.1,1.35,1.65,2))];q=max(t)[1]
            r,cx,cy=biggest(P,ch,q,M.h*.16*z+1);R[i]=opening(ch,cx,cy,r*q*.98,r*.98)
        out[k]=R
    return out

if FACE=='DO':
    miss=[]
    for n in list(S):
        if rule(n):
            c=cut(n)
            if c is None:miss.append((n,rule(n)));continue
            for k in c:S[n][k]=c[k]
    for a_,b_ in DOM.items():S[a_],S[b_]=S[b_],S[a_];[O[k].__setitem__(a_,O[k][b_]) or O[k].__setitem__(b_,x) for k in range(NM) for x in[O[k][a_]]]
    # a letter with a stroke through it: the cut letter, and the stroke laid over its opening
    def capsule(p,q,r,sg):
        p,q=np.array(p,float),np.array(q,float);d=(q-p)/np.linalg.norm(q-p);a0=math.atan2(d[1],d[0]);a=math.radians(45);u=1/math.cos(a/2);out=[]
        for c,b in((q,a0-math.pi/2),(p,a0+math.pi/2)):
            out.append([c+r*np.array([math.cos(b),math.sin(b)])]+[c+r*u*np.array([math.cos(b+a*(i+.5)),math.sin(b+a*(i+.5))]) for i in range(4)]+[c+r*np.array([math.cos(b+math.pi),math.sin(b+math.pi)])])
        R=[out[0],[out[0][-1],out[1][0]],out[1],[out[1][-1],out[0][0]]]
        return R if sg>0 else [x[::-1] for x in R[::-1]]
    sgn=lambda r:np.sign(sum(a[0]*b[1]-b[0]*a[1] for a,b in zip(list(flatr(r).exterior.coords),list(flatr(r).exterior.coords)[1:])))
    for n,b in(('oslash','o'),('Oslash','O')):
        for k,M in enumerate(MS):
            if b=='o':W=SM.L['o'][0]*M.wd;W=max(W,2*M.h+(SM.L['o'][0]-126)*.55*M.xs);P=[(u*W,SM.XH(M)+34 if y is None else y) for u,y in SM.BAR['ø'][1]];r=min(Q.ACC(M),M.h)*.8
            else:W=Q.N['O'][0]*M.wd;P=[(.06*W,-26),(.94*W,726)];r=Q.ACC(M)*.85
            hq=min((flatr(q) for q in S[b][k]),key=lambda q:q.area);hole=hq.bounds;hc_=hq.centroid;r=min(r,.40*min(hole[2]-hole[0],hole[3]-hole[1])/2)      # both halves of the opening stay open
            P=[(x+SL*y,y) for x,y in P];(xa,ya),(xb,yb)=P;off=hc_.x-(xa+(xb-xa)*(hc_.y-ya)/(yb-ya));P=[(x+off,y) for x,y in P]      # the bar runs through the middle of the opening
            big=max(S[b][k],key=lambda q:flatr(q).area);S[n][k]=[q for q in S[b][k]]+[capsule(P[0],P[1],r,sgn(big))]
        a_,b_=flatr(S[n][0][0]).union(flatr(S[n][0][-1])),unary_union(aslist(O[0][n][0]));print(n,'moved by',[round(x-y,1) for x,y in zip(a_.bounds,b_.bounds)])
    print('cut',sum(1 for n in S if rule(n)),'left as they are',miss)
