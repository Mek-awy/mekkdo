import sys,os,math,pickle,time,unicodedata as ud
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from build import *
import fair as FA,small as SM,extra as EX,liquid as LQ
from fontTools.fontBuilder import FontBuilder
from fontTools.pens.ttGlyphPen import TTGlyphPen
from fontTools.cu2qu.cu2qu import curves_to_quadratic
from fontTools.designspaceLib import DesignSpaceDocument,SourceDescriptor,AxisDescriptor,InstanceDescriptor
from fontTools import varLib
from fontTools.ttLib import TTFont
from fontTools.feaLib.builder import addOpenTypeFeaturesFromString
from fontTools.otlLib.builder import buildStatTable
t0=time.time()
HERE=os.path.dirname(os.path.abspath(__file__));SRC=os.path.dirname(HERE)
CFG=dict(l.split('=',1) for l in open(HERE+'/name.txt').read().split('\n') if '=' in l);FAM,YEAR,URL,VER,DESIGNER=[CFG[k].strip() for k in('family','year','url','version','designer')];FACE=os.environ.get('FACE','')       # DO: the second family, with the openings cut and the dots paired
if FACE:FAM=FAM+' '+FACE;SRC=os.environ['OUT'];os.makedirs(SRC,exist_ok=True)
PS=FAM.replace(' ','')
O,S=pickle.load(open('mdo.pkl','rb'))
def tidy(R):
    """drop pieces that are next to nothing in every master"""
    c=0
    for r in range(len(R[0])):
        i=0
        while i<len(R[0][r]) and len(R[0][r])>3:
            if max(math.hypot(*(np.array(R[k][r][i][-1])-np.array(R[k][r][i][0]))) for k in range(len(R)))<3.2:
                n=len(R[0][r]);prev=len(R[0][r][i-1])>2
                for k in range(len(R)):
                    s=R[k][r].pop(i)
                    if prev:R[k][r][i-1]=list(R[k][r][i-1][:-1])+[s[-1]]
                    else:q=i%(n-1);R[k][r][q]=[s[0]]+list(R[k][r][q][1:])
                c+=1
            else:i+=1
    return c
print('tidied',sum(tidy(R) for R in S.values()));names=list(O[0])
# ---- the two strokes of the double acute keep their distance as they get heavier
for k,M in enumerate(MS):
    n='acc.hungarumlaut';d=max(0,2*Q.ACC(M)+24-86.3)/.731/2
    O[k][n]=([affinity.translate(q,z*d,0) for q,z in zip(O[k][n][0],(-1,1))],O[k][n][1]);assert len(S[n][k])==2
    x=[min(p[0] for sg in rg for p in sg) for rg in S[n][k]];z=(-1,1) if x[0]<x[1] else (1,-1)
    S[n][k]=[[[(p[0]+z[i]*d,p[1]) for p in sg] for sg in rg] for i,rg in enumerate(S[n][k])]
# ---- three dots inside the bowl of jeem: as large as the bowl lets them be
for k,M in enumerate(MS):
    n='_dot3.s';b=unary_union(aslist(O[k]['jeem.f'][0][0]));d0=unary_union(O[k][n][0]);y0=Q.y_(-90,M)-M.r*.3;z=1.
    fits=lambda z:max(affinity.translate(affinity.scale(d0,z,z,origin=(0,0)),288*M.kx+x+SL*(y0+y),y0+y).distance(b) for x in range(-40,61,10) for y in range(-60,1,5))>=15
    while z>.6 and not fits(z):z-=.04
    O[k][n]=([affinity.scale(q,z,z,origin=(0,0)) for q in O[k][n][0]],O[k][n][1]);S[n][k]=[[[(p[0]*z,p[1]*z) for p in sg] for sg in rg] for rg in S[n][k]]
# ---- the letter inside the ring keeps clear of it in the wide masters, and the eye of damma stays open in the heavy ones
def flp(r):
    p=[]
    for sg in r:
        a=np.array(sg,float)
        for t in np.linspace(0,1,9)[:-1]:
            if len(a)==2:p.append(a[0]*(1-t)+a[1]*t)
            else:
                c=[a[0],*a[1:-1],a[-1]];m=len(c)-2;u=t*m;i=min(int(u),m-1);u-=i;P0=c[0] if i==0 else(c[i]+c[i+1])/2;P2=c[-1] if i==m-1 else(c[i+1]+c[i+2])/2;p.append(P0*(1-u)**2+2*u*(1-u)*c[i+1]+u*u*P2)
    return Polygon(p).buffer(0)
for n in('copyright','registered'):
    for k,M in enumerate(MS):
        A=[flp(r) for r in S[n][k]];o_=sorted(range(len(A)),key=lambda i:-A[i].area);room=A[o_[1]];L_=[i for i in range(len(A)) if i not in o_[:2]];out_=max((A[i] for i in L_),key=lambda q:q.area);c=out_.centroid;want=Q.ACC(M)*.4+8
        sc=lambda q,f:affinity.affine_transform(q,[f,SL*(1-f),0,1,c.x*(1-f)-SL*(1-f)*c.y,0])
        dd={f_:room.exterior.distance(sc(out_,f_)) if room.contains(sc(out_,f_)) else -1 for f_ in np.arange(1,.62,-.01)};want=min(want,.9*max(dd.values()));f=next(f_ for f_ in dd if dd[f_]>=want)
        if f<1:
            for i in L_:S[n][k][i]=[[(f*x+SL*(1-f)*(y-c.y)+c.x*(1-f),y) for x,y in sg] for sg in S[n][k][i]]
            print(n,M.loc,round(f,2))
for n in('uni064F','uni064C'):
    for k,M in enumerate(MS):
        if M.loc[0]<=400:continue
        A=[flp(r) for r in S[n][k]];eye={i:q.centroid for i,q in enumerate(A) if any(j!=i and A[j].contains(q.centroid) and A[j].area>q.area*2 for j in range(len(A)))}
        mid=sum(c.x for c in eye.values())/max(1,len(eye))
        def warp(i,x,y):
            c=eye[i] if i in eye else min(eye.values(),key=lambda c:abs(c.x-A[i].centroid.x));dx,dy=x-c.x,y-c.y;d=math.hypot(dx,dy);rim=min(q.exterior.distance(c) for j,q in enumerate(A) if j not in eye and q.contains(c))
            go=0 if len(eye)<2 else 13 if c.x>mid else -13
            f=(rim*1.2-max(25,rim*.5))/max(1,math.sqrt(A[i].area/math.pi)) if i in eye else 1+.2*max(0,min(1,(rim*2.1-d)/(rim*.9)))
            return(c.x+dx*f+go,c.y+dy*f+rim*.1)
        S[n][k]=[[[warp(i,x,y) for x,y in sg] for sg in S[n][k][i]] for i in range(len(A))]
        print(n,M.loc,'eye',[round(flp(S[n][k][i]).area) for i in eye])
exec(open(HERE+'/dots.py').read())
exec(open(HERE+'/inside.py').read())
# ---- dashes, brackets and quotes stand at the height of the small letters; their raised twins serve capitals and figures
DROP={**{un(c):-97 for c in '-–—«»‹›'},**{un(c):-50 for c in '()[]{}'},**{un(c):-194 for c in '¡¿'}};DROP={n:y for n,y in DROP.items() if n in names}
for n,dy in DROP.items():
    for k in range(NM):
        O[k][n]=([affinity.translate(q,SL*dy,dy) for q in aslist(O[k][n][0])],O[k][n][1])
        S[n][k]=[[[(p[0]+SL*dy,p[1]+dy) for p in sg] for sg in rg] for rg in S[n][k]]
# ---- optical spacing: compare the white between letters, not their edges
YS=np.arange(8,700,18.0)
def prof(g):
    """distance from the letter's own extreme to its ink, both sides, in the slanted frame"""
    P=[np.array(q.exterior.coords) for q in Q.gs(aslist(g))];P=[np.c_[p[:,0]-SL*p[:,1],p[:,1]] for p in P]
    x0=min(p[:,0].min() for p in P);x1=max(p[:,0].max() for p in P);L=np.full(len(YS),np.inf);R=np.full(len(YS),np.inf)
    for p in P:
        a,b=p,np.roll(p,-1,0)
        for i,y in enumerate(YS):
            m=(a[:,1]-y)*(b[:,1]-y)<=0;m&=a[:,1]!=b[:,1]
            if m.any():
                x=a[m,0]+(b[m,0]-a[m,0])*(y-a[m,1])/(b[m,1]-a[m,1]);L[i]=min(L[i],x.min()-x0);R[i]=min(R[i],x1-x.max())
    return x0,x1,L,R
LO=1e8            # marks the empty rows above a small letter: two small letters are compared only where they both have ink
def gap(RA,LB,T,near=.6):
    m=~((RA>1e7)&(LB>1e7)&((RA==LO)|(LB==LO)));d=np.minimum(RA+LB,9999)[m];cap=T*2.1;lo,hi=-420,T*1.6
    for _ in range(26):
        s=(lo+hi)/2
        if np.minimum(d+s,cap).mean()>T:hi=s
        else:lo=s
    mn=np.minimum(d,np.roll(d,1));return max(s,T*near-d.min())
lat=[n for n in names if O[0][n][1] in 'LP' and not n.startswith('uni06') ]+[n for n in names if n.startswith('uni06') and O[0][n][1]=='P']
PF=[{n:prof(O[k][n][0]) for n in lat} for k in range(NM)]
SML=[n for n in [un(c) for c in LOW+LOX]+['thorn','eth']];XHT=[n for n in SML if n in [un(c) for c in 'acegmnopqrsuvwxyzıȷæœø']]
SCN=[n for n in names if n.endswith('.sc')];OSF=[n for n in names if n.endswith('.osf')];SML+=SCN+OSF+['a.alt'];XHT+=SCN+OSF+['a.alt']
HT=lambda M,n:EX.HS(M) if n.endswith('.sc') else SM.XH(M)
for k,M in enumerate(MS):
    for n in XHT:
        for q in PF[k][n][2:]:q[YS>HT(M,n)+12]=LO
TT=lambda T,*n:T*(1-.05*sum(x in SML for x in n))
SB=[];ADV=[{} for _ in MS];DX=[{} for _ in MS]
for k,M in enumerate(MS):
    d={}
    for n in lat:
        H=PF[k]['n' if n in SML else 'H'];x0,x1,L,R=PF[k][n];T=TT(M.T,n,n)
        l=gap(H[3],L,T)-T/2;r=gap(R,H[2],T)-T/2
        if O[0][n][1]=='P':l=max(l,T*.36);r=max(r,T*.36)
        d[n]=(l,r);DX[k][n]=l-x0;ADV[k][n]=x1-x0+l+r
    SB.append(d)
LC=lambda k:f'wght={LOC[k][0]},wdth={LOC[k][1]},opsz={LOC[k][2]}'
KL=[0,1,2,3,5,6,8,9]           # kerning is measured where it changes, the font fills in the rest
def var(v,ks=range(NM)):
    v=[round(x*U) for x in v]
    return str(v[0]) if len(set(v))==1 else '('+' '.join(f'{LC(k)}:{x}' for k,x in zip(ks,v))+')'
ACCN={0x300:'grave',0x301:'acute',0x302:'circumflex',0x30C:'caron',0x303:'tilde',0x308:'dieresis',0x30A:'ring',0x304:'macron',0x306:'breve',0x307:'dotaccent',0x30B:'hungarumlaut',0x327:'cedilla',0x326:'commaaccent',0x328:'ogonek'}
COMP={}          # name -> per master list of (component, dx, dy); advance
cm={32:'space',160:'space',0x202F:'space'}
for n in lat:
    pass
rev={un(c):ord(c) for c in CAPS+DIG+''.join(Q.SYM)+'.,:;!?¡¿\'"’‘”“‚„…·•°÷¶ªºĐŁØĦÆŒẞ©®™'+LOW+LOX+'þð'}
for n in names:
    if n in rev:
        u=rev[n];cm[u]=n;l=chr(u).lower()
        if len(l)==1 and l!=chr(u) and un(l) not in names:cm[ord(l)]=n
    elif n.startswith('uni') and len(n)==7:cm[int(n[3:],16)]=n
cm.update({0x2010:'hyphen',0x2011:'hyphen',0x2212:'hyphen.case',0x2BC:'quoteright',0x2CC:'comma',0xD0:un('Đ'),0xDE:'Thorn',0x66B:'comma',0x66C:'quoteright',0x200C:'zwnj',0x200D:'zwj',0x200E:'zwnj',0x200F:'zwnj',0x2028:'zwnj',0x2029:'zwnj',**{0x6F0+i:'uni%04X'%(0x660+i) for i in(0,1,2,3,7,8,9)}})
CASEO={}
bx=lambda k,n:Q.gs(aslist(CASEO[n][k] if n in CASEO else O[k][n][0] if O[0][n][1]!='A' else O[k][n][0][0]))
def ext(k,n):
    g=bx(k,n);p=np.concatenate([np.array(q.exterior.coords) for q in g]);x=p[:,0]-SL*p[:,1];return x.min(),x.max(),p[:,1].min(),p[:,1].max()
E0=[{n:ext(k,n) for n in names} for k in range(NM)]
def foot(k,b):
    """where the ogonek grows from: the right-hand end of the ink that stands on the baseline"""
    L_,R_=LQ.sides(unary_union([Polygon(q.exterior) for q in bx(k,b)]));i=int(np.argmin(abs(LQ.YG-20)));return float(R_[i])-SL*20-Q.ACC(MS[k])*.95
bcl={}
ACU='ĶŴŶẀẂẄỲÀÁÂÃÄÅĀĂĄÇĆČĊĎÈÉÊËĒĖĘĚĞĢĠÌÍÎÏĪİĮĹĽĻŃŅŇÑÒÓÔÕÖŐŌŔŘŚŠŞȘŤȚÙÚÛÜŮŰŪŲÝŸŹŻŽ'
TOPY=lambda M,b:700 if b in CAPS or b not in SML else HT(M,b) if b in XHT or b in 'ij' else SM.AH
for c in ACU+''.join(x.lower() for x in ACU if len(x.lower())==1):
    b,a_=ud.normalize('NFD',c);n=un(c);r=[];an='acc.'+ACCN[ord(a_)]
    if ord(a_)==0x327 and b in 'KLNGRklnr':an='acc.commaaccent'
    if b=='i' and a_!='\u0328':b='dotlessi'
    alt=a_=='\u030c' and b in 'dlt'
    if alt or c=='ģ':an='acc.caronalt'
    for k,M in enumerate(MS):
        x0,x1,_,_=E0[k][b];o=DX[k][b];mid=(x0+x1)/2+o;e=E0[k][an]
        if c=='ģ':y=SM.XH(M)+36+M.T*.12-e[2];x=mid
        elif ord(a_) in(0x327,0x326):y=0;x=mid
        elif a_=='\u0328':y=0;x=foot(k,b)+o
        elif alt:y=SM.AH-e[3];x=x1+o+M.T*{'t':-.3,'d':.26,'l':-.12}[b]-e[0]
        else:y=TOPY(M,b)+36+M.T*.12-e[2];x=mid+(-8 if b in 'EF' else 0)
        if b=='L':x=x0+o+M.h*1.1+(40 if a_=='\u030c' else 0)
        r.append((an,x+SL*y,y));ADV[k][n]=ADV[k][b]+(e[1]-e[0]+M.T*.3 if alt else 0)
    COMP[n]=[[(b,0,0),q] for q in r];cm[ord(c)]=n
    bcl.setdefault('i' if b=='dotlessi' else b,[]).append(n)
# the same accents on the small capitals and on the alternate letters
SCM={c:c+'.sc' for c in CAPS};SCM.update({n[:-3]:n for n in SCN if '.alt' not in n});ALT={'E':'E.alt','I':'I.alt','a':'a.alt'};ALS={v:{v and b:v} for b,v in ALT.items()}
for b,v in[(c,c+'.sc') for c in CAPS]+list(ALT.items()):
    for n in list(bcl.get(b,[])):
        w=n+v[len(b):] if v.startswith(b+'.') else None;r_=[]
        for k,M in enumerate(MS):
            an,ax,ay=COMP[n][k][1];x0,x1,_,_=E0[k][b];X0,X1,_,_=E0[k][v];o,O_=DX[k][b],DX[k][v];dy=TOPY(M,v)-TOPY(M,b) if ay else 0
            if an=='acc.ogonek':x=foot(k,v)+O_
            elif b=='L':x=X0+O_+(ax-SL*ay-x0-o)*.8+SL*(ay+dy)
            else:x=(X0+X1)/2+O_+SL*(ay+dy)
            r_.append((an,x,ay+dy));ADV[k][w]=ADV[k][v]
        COMP[w]=[[(v,0,0),q] for q in r_];bcl.setdefault(v,[]).append(w)
        if v.endswith('.sc'):SCM[n]=w
        else:ALS[v][n]=w
for v,b in(('ø','o'),('đ','d'),('ħ','h'),('ł','l'),('ı','i'),('ȷ','j')):bcl.setdefault(b,[]).append(un(v))
for v,b in(('Đ','D'),('Ł','L'),('Ø','O'),('Ħ','H')):
    bcl.setdefault(b,[]).append(un(v))
    for k in range(NM):x0=E0[k][b][0];DX[k][un(v)]=DX[k][b];ADV[k][un(v)]=ADV[k][b]
# ---- accents standing alone, and accents that attach to any capital
LMK={};LAN={}
SPA={0xA8:'dieresis',0xAF:'macron',0xB4:'acute',0xB8:'cedilla',0x2C6:'circumflex',0x2C7:'caron',0x2D8:'breve',0x2D9:'dotaccent',0x2DA:'ring',0x2DB:'ogonek',0x2DC:'tilde',0x2DD:'hungarumlaut'}
for u,a_ in SPA.items():
    n=un(chr(u));n={0xAF:'macron',0x2C9:'macron'}.get(u,n);r=[]
    for k,M in enumerate(MS):
        e=E0[k]['acc.'+a_];y=0 if a_ in('cedilla','ogonek') else 700-e[3];r.append(('acc.'+a_,M.T*.5-e[0]+SL*y,y));ADV[k][n]=e[1]-e[0]+M.T
    COMP[n]=[[q] for q in r];cm[u]=n
for u,a_ in ACCN.items():
    n='uni%04X'%u;below=u in(0x327,0x326,0x328);r=[];an=[]
    for k,M in enumerate(MS):
        e=E0[k]['acc.'+a_];y=0 if below else 700+36+M.T*.12-e[2];r.append(('acc.'+a_,SL*y,y));ADV[k][n]=0
        yb=0 if below else 700;yt=y+e[3]+14;an.append((SL*yb,yb,SL*yt,yt))
    COMP[n]=[[q] for q in r];cm[u]=n;LMK[n]=('LOGO' if u==0x328 else 'LBOT' if below else 'LTOP',an)
for c in list(CAPS)+SML+['E.alt','I.alt','uni25CC']:
    a=[]
    for k,M in enumerate(MS):
        x0,x1,_,yt=E0[k][c];o=DX[k][c];mid=(x0+x1)/2+o+(-8 if c in 'EF' else 0);yy=470 if c=='uni25CC' else TOPY(M,c)
        a.append((mid+SL*yy,yy,mid,0,foot(k,c)+o if c!='uni25CC' else x1+o-.16*(x1-x0),0))
    LAN[c]=a
tw=[max(ADV[k][un(d)] for d in DIG) for k in range(NM)]
for d in '3456789':
    n=un(d);dy=0 if d in '68' else -194
    if d in '68':continue
    for v in[n]+[x for x in('nine.alt','four.alt') if x==n+'.alt']:
        w=v+'.osf';COMP[w]=[[(v,SL*dy,dy)] for _ in MS]
        for k in range(NM):ADV[k][w]=ADV[k][v]
DF=[un(d) for d in DIG]+['six.alt','nine.alt','four.alt','zero.slash']+[n for n in list(names)+list(COMP) if n.endswith('.osf')]
for v in DF:
    n=v+'.tf';COMP[n]=[[(v,(tw[k]-ADV[k][v])/2,0)] for k in range(NM)]
    for k in range(NM):ADV[k][n]=tw[k]
# small figures: raised, lowered, and the two halves of a fraction
SUP=['uni2070','uni00B9','uni00B2','uni00B3']+['uni207%d'%i for i in range(4,10)];SUB=['uni208%d'%i for i in range(10)]
PG=lambda k,c:unary_union([q if q.geom_type!='Polygon' else Polygon(q.exterior) for q in aslist(O[k][c][0])])
def small(n,k,parts):
    """set in a row; whatever stands next to the fraction bar keeps clear of it"""
    x=0;r_=[];g=max(12,MS[k].T*.2)
    def clear(c,cx,y):
        a=affinity.translate(PG(k,c),cx,y);b,bx_,by=r_[-1];b=affinity.translate(PG(k,b),bx_,by);d=0
        while a.distance(b)<g and d<160:d+=4;a=affinity.translate(a,4,0)
        return d
    for c,y in parts:
        e=E0[k][c];p=MS[k].T*.3;q=SL*y
        if c=='_frac':
            ac=e[3]/2-350;ac=0;lft=e[0];cx=x-(e[0]+(e[1]-e[0])*.66)+p*.6
            if r_:d=clear(c,cx,0);cx+=d;x+=d
            r_.append((c,cx,0));x+=max(4,p*1.2-(e[1]-e[0])*.30)
        else:
            if r_ and r_[-1][0]=='_frac':x+=clear(c,x+p-e[0]+q,y)
            r_.append((c,x+p-e[0]+q,y));x+=e[1]-e[0]+2*p
    COMP.setdefault(n,[]).append(r_);ADV[k][n]=x
for k,M in enumerate(MS):
    hn=EX.HN(M)
    for i,d in enumerate(DIG):
        c='num.'+un(d)
        for n,y in((SUP[i],762-hn),(SUB[i],-140),(un(d)+'.numr',700-hn),(un(d)+'.dnom',0)):small(n,k,[(c,y)])
    small('fraction',k,[('_frac',0)])
    for n,u,v in(('onehalf','one','two'),('onequarter','one','four'),('threequarters','three','four'),('uni2153','one','three'),('uni2154','two','three')):small(n,k,[('num.'+u,700-hn),('_frac',0),('num.'+v,0)])
for i in range(10):cm[int(SUP[i][3:],16)]=SUP[i];cm[int(SUB[i][3:],16)]=SUB[i]
cm.update({0x2044:'fraction',0x2215:'fraction',0xBD:'onehalf',0xBC:'onequarter',0xBE:'threequarters',0x2153:'uni2153',0x2154:'uni2154'})
for n,dy in DROP.items():
    c=n+'.case';COMP[c]=[[(n,-SL*dy,-dy)] for _ in MS];CASEO[c]=[[affinity.translate(q,-SL*dy,-dy) for q in Q.gs(aslist(O[k][n][0]))] for k in range(NM)]
    for k in range(NM):ADV[k][c]=ADV[k][n];PF[k][c]=prof(CASEO[c][k]);SB[k][c]=SB[k][n]         # raised signs meet other parts of their neighbours, so they get pairs of their own
# ---- the colon rises to the middle of capitals and figures, with spacing of its own
n=un(':');cc=n+'.case';COMP[cc]=[]
for k,M in enumerate(MS):
    e=E0[k][n];y=350-(e[2]+e[3])/2;x0,x1,L,R=PF[k][cc]=prof([affinity.translate(q,SL*y,y) for q in Q.gs(aslist(O[k][n][0]))]);T=M.T;H=PF[k]['H']
    l=max(gap(H[3],L,T)-T/2,T*.36);r=max(gap(R,H[2],T)-T/2,T*.36);SB[k][cc]=(l,r);COMP[cc].append([(n,SL*y+l-x0-DX[k][n],y)]);ADV[k][cc]=x1-x0+l+r
# between Arabic figures it is one glyph with even space on both sides, because those runs may be read in either order
ARD=[n for n in lat if n.startswith(('uni066','uni06F')) and n[3:] in ['%04X'%u for u in list(range(0x660,0x66A))+list(range(0x6F0,0x6FA))]];ca=n+'.arab';COMP[ca]=[]
for k,M in enumerate(MS):
    _,x,y=COMP[cc][k][0];T=M.T;_,_,L,R=PF[k][cc];x0,x1,_,_=PF[k][cc];l=max([gap(PF[k][d][3],L,T,1.1)-SB[k][d][1] for d in ARD]);r=max([gap(R,PF[k][d][2],T,1.1)-SB[k][d][0] for d in ARD])
    COMP[ca].append([(n,x+l-SB[k][cc][0],y)]);ADV[k][ca]=x1-x0+l+r
# ---- Arabic: letters are a body plus dots, both of them parts
INB=['noon','yeh']                    # share the beh tooth at the start and in the middle
FQ={'qaf':'feh','meem':'feh','hehd':'heh','hehg':'beh'}
TOP={('beh','i'):(130,335),('beh','m'):(106,335),('jeem','s'):(235,372),('jeem','i'):(225,372),('jeem','m'):(225,372),('jeem','f'):(235,372),('dal','s'):(178,392),('dal','f'):(142,392),('reh','s'):(246,300),('reh','f'):(228,300),
 ('seen','s'):(578,335),('seen','f'):(578,335),('seen','i'):(344,335),('seen','m'):(324,335),('sad','s'):(640,320),('sad','f'):(640,320),('sad','i'):(390,320),('sad','m'):(390,320),('tah','s'):(380,320),('tah','i'):(380,320),('tah','m'):(380,320),('tah','f'):(380,320),
 ('ain','s'):(240,378),('ain','i'):(225,352),('ain','m'):(268,384),('ain','f'):(270,384),('feh','s'):(518,330),('feh','f'):(518,330),('feh','i'):(238,330),('feh','m'):(238,330),('qaf','s'):(380,330),('qaf','f'):(380,330),('heh','s'):(210,362),('heh','f'):(210,342),
 ('alef','s'):(88,642),('alef','f'):(100,642),('waw','s'):(218,330),('waw','f'):(218,330),('yeh','s'):(285,356),('yeh','f'):(250,58),('lamalef','s'):(76,642),('lamalef','f'):(76,642),('lam','s'):(360,642),('lam','f'):(360,642),('lam','i'):(130,642),('lam','m'):(106,642),
 ('kaf','s'):(330,470),('kaf','f'):(330,470),('kaf','i'):(150,470),('kaf','m'):(150,470),('meem','s'):(258,330),('meem','f'):(258,330),('heh','i'):(350,366),('heh','m'):(238,330),('hamza','s'):(180,419),('beh','s'):(300,240),('beh','f'):(290,240),('noon','s'):(190,315),('noon','f'):(190,315)}
BOT={('beh','s'):(300,58),('beh','f'):(290,58),('beh','i'):(130,58),('beh','m'):(106,58),('jeem','i'):(205,58),('jeem','m'):(205,58),('yeh','s'):(285,-188),('yeh','f'):(250,-246),('alef','s'):(88,58),('alef','f'):(100,58),('lamalef','s'):(250,58),('lamalef','f'):(250,58)}
FIX={('noon','s'):(186,262),('noon','f'):(186,262),('beh','s'):(300,268),('beh','f'):(292,268),('jeem','s'):(288,-50),('jeem','f'):(288,-90)}
TTOP={'noon':(430,150),'beh':(480,196),'feh':(918,330),'qaf':(846,330),'seen':(1042,335),'sad':(1100,320)};TBOT={'beh':(480,-34),'yeh':(520,-200)}
def place(k,bn,nd,pos):
    """where the dots sit: always the same clear gap from the ink next to them"""
    M=MS[k];p=bn.split('.');n,f=p[0],p[1];kk=int(p[2][1:]) if len(p)>2 and p[2][0]=='k' else 0;tail=len(p)>2 and p[2]=='salt'
    gp=(36+.07*M.S)*(1.12-.12*(M.loc[2]-17)/79);hc=M.H*M.ca;r=M.r;K_=100*kk;comp='_dot%d'%nd;s3=0
    up=(2*r+(r*.34+5))*.866
    if tail:
        if pos=='d':cx,Y=TBOT[n];y=Q.y_(Y,M)-hc-gp-r;cx=cx if n=='beh' else 520-(20 if f=='f' else 0);y-=0 if n=='beh' or f=='s' else 22*M.kx/M.xs
        elif n in('feh','qaf','seen','sad'):cx,Y=TTOP[n];y=Q.y_(Y,M)+hc+gp+r
        else:cx,Y=TTOP[n];y=Q.y_(Y,M)+(r-40)*.35
        if n=='beh' and pos=='d' and nd==3:comp='_dot3b'
    elif (n,f) in FIX and not(n=='beh' and pos=='d') and not(n=='jeem' and pos=='u'):
        cx,Y=FIX[n,f];y=Q.y_(Y,M)+(6 if n=='noon' else 0)
        if n=='jeem':comp+='.s'
        if nd==3 and n!='jeem':y-=r*.35
        if nd==3 and n=='jeem':y-=r*.3
    elif pos=='u':
        cx,Y=TOP[n,f];y=Q.y_(Y,M)+hc+gp+r
        if (n,f,nd)==('reh','f',3):y+=.3*r;cx-=.15*r/M.kx      # clear of the dots on the letter before
    else:
        cx,Y=BOT[n,f];D=min(78,36+8*kk) if kk else 0;y=Q.y_(Y-D*.72,M)-hc-gp-r;cx-=14*kk
        if nd==3:comp='_dot3b'
    if len(p)>2 and p[2]=='w':cx+=Q.widen(M)
    x=(cx+K_)*M.kx
    if nd==3 and (n=='kaf' or n=='jeem' and pos=='d' and f in 'sf'):      # three dots take more room: move them until they are clear of the letter
        b=unary_union(aslist(O[k][bn][0][0]));dd=unary_union(aslist(O[k][comp][0]));g=max(20,gp*.6) if n=='kaf' else 15;best=None
        for t in range(0,121,2):
            for sx,sy in(((-.35,.94),) if n=='kaf' and f in 'im' else ((-.8,.6),) if n=='kaf' else((0,-1),(0,1),(-.7,-.7),(.7,-.7),(-1,-.3),(1,-.3))):
                xx,yy=x+sx*t,y+sy*t;w=affinity.translate(dd,xx+SL*yy,yy).distance(b)
                if best is None or w>best[0]+.5:best=(w,xx,yy)
            if best[0]>=g:break
        x,y=best[1:]
    return comp,x+SL*y,y
AADV=lambda k,bn:O[k][bn][0][1]
def sign(k,bn,c):
    """small tah, wasla or the hook of heh goal, set at the same clear gap as the dots"""
    M=MS[k];n,f=bn.split('.')[:2];hc=M.H*M.ca;g=.8*(36+.07*M.S);e=E0[k][c]
    if c=='_hook':cx,Y=BOT[n,f];y=Q.y_(Y,M)-hc-g-e[3]
    else:
        cx,Y=FIX.get((n,f)) or TOP[n,f]
        y=Q.y_(150 if (n,f) in FIX else Y,M)+hc+g-e[2]
    return c,cx*M.kx+SL*y,y
WIDE=[]
C=[(0x628,'beh',1,'d'),(0x62A,'beh',2,'u'),(0x62B,'beh',3,'u'),(0x66E,'beh',0,'u'),(0x67E,'beh',3,'d'),(0x646,'noon',1,'u'),(0x6BA,'noon',0,'u'),(0x64A,'yeh',2,'d'),(0x649,'yeh',0,'u'),(0x6CC,'yeh',9,'d'),(0x62C,'jeem',1,'d'),(0x62D,'jeem',0,'u'),(0x62E,'jeem',1,'u'),(0x686,'jeem',3,'d'),
(0x62F,'dal',0,'u'),(0x630,'dal',1,'u'),(0x631,'reh',0,'u'),(0x632,'reh',1,'u'),(0x698,'reh',3,'u'),(0x633,'seen',0,'u'),(0x634,'seen',3,'u'),(0x635,'sad',0,'u'),(0x636,'sad',1,'u'),(0x637,'tah',0,'u'),(0x638,'tah',1,'u'),(0x639,'ain',0,'u'),(0x63A,'ain',1,'u'),
(0x641,'feh',1,'u'),(0x6A4,'feh',3,'u'),(0x642,'qaf',2,'u'),(0x643,'kaf',0,'u'),(0x6A9,'kaf',0,'u'),(0x6AF,'kaf',0,'u'),(0x644,'lam',0,'u'),(0x645,'meem',0,'u'),(0x647,'heh',0,'u'),(0x6A1,'feh',0,'u'),(0x66F,'qaf',0,'u'),(0x763,'kaf',3,'u'),(0x679,'beh','_tah','u'),(0x688,'dal','_tah','u'),(0x691,'reh','_tah','u'),(0x671,'alef','_wasla','u'),(0x6BE,'hehd',0,'u'),(0x6C1,'hehg',0,'u'),(0x6D2,'yehb',0,'u'),(0x648,'waw',0,'u'),(0x627,'alef',0,'u'),(0x629,'heh',2,'u'),(0x621,'hamza',0,'u')]
SF={'s':'','i':'.init','m':'.medi','f':'.fina'};FT={'i':[],'m':[],'f':[]};SALT=[];KASHF=[];ANCH={};BODY={}
def body(bb,f):
    if f in 'im':
        if bb in INB:bb='beh'
        bb=FQ.get(bb,bb)
    elif bb=='hehg':bb='heh'
    return f'{bb}.{f}'
def addar(n,bn,parts):
    COMP[n]=[[(bn,0,0)]+[parts[k]] if parts else [(bn,0,0)] for k in range(NM)];BODY[n]=bn
    for k in range(NM):ADV[k][n]=AADV(k,bn)
    a=[]
    for k,M in enumerate(MS):
        p=bn.split('.');key_=(p[0],p[1]);kk=int(p[2][1:]) if len(p)>2 and p[2][0]=='k' else 0;tail=len(p)>2 and p[2]=='salt'
        cx=(TTOP.get(p[0],(520,0))[0] if tail else TOP.get(key_,(AADV(k,bn)/M.kx/2,0))[0]+100*kk)*M.kx
        tp=[E0[k][bn][3]];bt=[E0[k][bn][2]]
        if parts:c,x,y=parts[k];e=E0[k][c];tp.append(e[3]+y);bt.append(e[2]+y)
        yt=max(tp)+34;yb=min(min(bt),0)-34;a.append((cx+SL*yt,yt,cx+SL*yb,yb))
    ANCH[n]=a
for u,bb,nd,pos in C:
    n='uni%04X'%u;fs='sf' if u==0x629 else AB[bb] if bb not in('noon','yeh','qaf','meem','hehd','hehg') else 'simf'
    if u==0x6BA:fs='sf'
    for f in fs:
        bn=body(bb,f);sg=nd if isinstance(nd,str) else '_hook' if bb=='hehg' and f in 'im' else None;d=0 if isinstance(nd,str) else (2 if f in'im' else 0) if nd==9 else nd
        parts=[place(k,bn,d,pos) for k in range(NM)] if d else [sign(k,bn,sg) for k in range(NM)] if sg else None
        if u==0x6AF:
            parts=[]
            for k,M in enumerate(MS):x=(60+(190 if f in'sf' else 0))*M.kx;y=Q.y_(595,M)+M.H*.75+M.hw*1.0+16;parts.append(('_gaf',x+SL*y,y))
        addar(n+SF[f],bn,parts)
        if f=='s':cm[u]=n
        else:FT[f].append((n,n+SF[f]))
        if f in'sf' and bb in TAIL and u not in(0x6AF,0x763) and not sg:
            addar(n+SF[f]+'.salt',f'{bb}.{f}.salt',[place(k,f'{bb}.{f}.salt',d,pos) for k in range(NM)] if d else None);SALT.append((n+SF[f],n+SF[f]+'.salt'))
        if f in'im' and bn.split('.')[0]=='beh' and d>=2:
            addar(n+SF[f]+'.w',bn+'.w',[place(k,bn+'.w',d,pos) for k in range(NM)]);WIDE.append((n+SF[f],pos))
        if f in'im' and bn.split('.')[0] in KASH and u!=0x6AF and not sg:
            for kk in KN:
                b2=f'{bn}.k{kk}';addar(n+SF[f]+f'.k{kk}',b2,[place(k,b2,d,pos) for k in range(NM)] if d else None);KASHF.append((n+SF[f],kk))
def hz(k,bn,kind):
    M=MS[k];p=bn.split('.');hc=M.H*M.ca;g=.55*(36+.07*M.S)
    if kind=='b':cx,Y=BOT[p[0],p[1]];e=E0[k]['_hamza'];y=Q.y_(Y,M)-hc-g-14-e[3];c='_hamza'
    else:
        c='_madda' if kind=='m' else '_hamza';cx,Y=TOP[p[0],p[1]];e=E0[k][c]
        if (p[0],p[1])==('yeh','f'):y=Q.y_(150,M)+hc+g-e[2];cx=290
        else:y=Q.y_(Y,M)+hc+g-e[2]+((36 if M.loc[1]<100 else 16) if p[0]=='beh' and M.loc[0]<400 else 0)
        if kind=='m' and p[0]=='lamalef':cx+=20
    return c,cx*M.kx+SL*y,y
for u,bb,kind in[(0x623,'alef','a'),(0x625,'alef','b'),(0x622,'alef','m'),(0x624,'waw','a'),(0x626,'yeh','a')]:
    n='uni%04X'%u
    for f in('simf' if bb=='yeh' else 'sf'):
        bn=body(bb,f);addar(n+SF[f],bn,[hz(k,bn,kind) for k in range(NM)])
        if f=='s':cm[u]=n
        else:FT[f].append((n,n+SF[f]))
LIG=[]
for f in 'im':
    n='uni0626'+SF[f];addar(n+'.w',f'beh.{f}.w',[(lambda q:(q[0],q[1]+Q.widen(MS[k])*MS[k].kx,q[2]))(hz(k,f'beh.{f}','a')) for k in range(NM)]);WIDE.append((n,'u'))
for u,kind in[(0x627,''),(0x623,'a'),(0x625,'b'),(0x622,'m')]:
    for f in'sf':
        n='lam_%04X'%u+SF[f];bn='lamalef.'+f;addar(n,bn,[hz(k,bn,kind) for k in range(NM)] if kind else None)
        LIG.append(f"sub uni0644.{'init' if f=='s' else 'medi'} uni{u:04X}.fina by {n};")
MARKS={0x64E:'t',0x650:'b',0x64F:'t',0x652:'t',0x651:'t',0x64B:'t',0x64D:'b',0x64C:'t',0x670:'t',0x615:'t',0x653:'t',0x654:'t',0x655:'b',0x656:'b',0x658:'t',0x6DB:'t'}
TATK=[('uni0640',)]
# ---- the box: ink of every letter sits fully inside its own width, with the same margin left and right.
# The extra room is taken back between letters by two small kerning tables, so words keep their colour.
def ink(k,n):
    if n in COMP:
        r=[]
        for c,x,y in COMP[n][k]:a,b=ink(k,c);r.append((a+x,b+x))
        return min(a for a,_ in r),max(b for _,b in r)
    p=np.concatenate([np.array(q.exterior.coords) for q in bx(k,n)]);o=DX[k].get(n,0)-SL*350;return p[:,0].min()+o,p[:,0].max()+o
EDGE=lambda k:max(12,MS[k].T*.3)
TF=[n+'.tf' for n in DF];ARP=['uni060C','uni061B','uni061F'];LTR=[n for n in list(lat)+[n for n in COMP if n not in lat] if n not in BODY and n not in TF and n in ADV[0] and ADV[0][n]>0]
ARF=lambda n:BODY[n].split('.')[1]
PADL=[{} for _ in MS];PADR=[{} for _ in MS]
for k in range(NM):
    for n in LTR+list(BODY):
        a,b=ink(k,n);f=ARF(n) if n in BODY else 's';PADL[k][n]=EDGE(k)-a if f in 'sf' else 0;PADR[k][n]=EDGE(k)-(ADV[k][n]-b) if f in 'si' else 0
    IW={n:ink(k,n) for n in DF}
    simple=[n for n in LTR if n not in COMP]
    for n in list(COMP):
        if n in TF:continue
        pl=PADL[k].get(n,0);COMP[n][k]=[(c,x+pl-(PADL[k][c] if c in simple else 0),y) for c,x,y in COMP[n][k]]
    for n in simple:DX[k][n]=DX[k].get(n,0)+PADL[k][n]
    for n in LTR+list(BODY):ADV[k][n]+=PADL[k][n]+PADR[k][n]
    w=max(b-a for a,b in IW.values())+2*EDGE(k)
    for n in DF:a,b=IW[n];COMP[n+'.tf'][k]=[(n,(w-(b-a))/2-a-PADL[k][n],0)];ADV[k][n+'.tf']=w
    for n in LAN:q=LAN[n][k];o=PADL[k][n];LAN[n][k]=(q[0]+o,q[1],q[2]+o,q[3],q[4]+o,q[5])
    for n in ANCH:q=ANCH[n][k];o=PADL[k][n];ANCH[n][k]=(q[0]+o,q[1],q[2]+o,q[3])
# ---- the same letters with the DO pair in place of two round dots (setting ss07)
DOL=[]
for n in list(BODY):
    if n in COMP and len(COMP[n][0])>1 and any(c in DOM for c,_,_ in COMP[n][0]+COMP[n][-1]):
        m=n+'.do';COMP[m]=[[(DOM.get(c,c),x,y) for c,x,y in COMP[n][k]] for k in range(NM)];BODY[m]=BODY[n];ANCH[m]=ANCH[n];DOL.append((n,m))
        for k in range(NM):ADV[k][m]=ADV[k][n];PADL[k][m]=PADL[k][n];PADR[k][m]=PADR[k][n]
print('DO letters',len(DOL));DOS=dict(DOL)
CASEP=[c for c in CASEO];SPL=[un(c) for c in 'ĐŁØĦÆŒẞđłøħ']+['Thorn']
AZ=list(CAPS)+list(LOW)+['germandbls','ae','oe','thorn','eth']+list(ALT.values())+['six.alt','nine.alt','four.alt']+[cc]+[un(d) for d in DIG]+[un(c) for c in '.,-:;!?\'"’‘”“/()&»«–—[]{}@#*%']+[n for n in SPL if n in names]+CASEP
AZ=list(dict.fromkeys(AZ))
fea=['languagesystem DFLT dflt; languagesystem latn dflt; languagesystem arab dflt;']
bcl.setdefault('zero',[]).append('zero.slash')
for n in AZ:fea.append(f"@K_{n}=[{' '.join([n]+bcl.get(n,[]))}];")
kn=[];cnt=0;DGN=[un(d) for d in DIG]
QT=[un(c) for c in '\'"’‘”“'];DSH=[un(c) for c in '-–—']
LOWK=lambda a,b:-20 if (a in QT and b in(un(':'),un(';'),un('!'),un('?'))) or (b in QT and a in(un(':'),un(';'),un('!'),un('?'))) else -70 if a in DGN and b in('period','comma') else -15 if (a in DGN and b in DSH) or (b in DGN and a in DSH) else -40 if (a in QT and b in SML) or (b in QT and a in SML) else -240
SC_=[c+'.sc' for c in CAPS]
for n in SC_:fea.append(f"@K_{n}=[{' '.join([n]+bcl.get(n,[]))}];")
KV={}
NEAR=set(AZ)-{cc};DSHX={un(c)+x for c in '-–—«»' for x in('','.case')};_ip={}
def INKP(k,n):
    if (k,n) not in _ip:_ip[k,n]=affinity.translate(unary_union([Polygon(q.exterior) for q in bx(k,n)]).simplify(.4),DX[k][n[:-5] if n in CASEO else n]-SL*350-PADL[k][n[:-5] if n in CASEO else n],0)
    return _ip[k,n]
for a,b in[(a,b) for a in AZ for b in AZ]+[(a,b) for a in list(CAPS)+SC_ for b in SC_]:
    if 1:
        v=[]
        for k in KL:
            T=TT(MS[k].T,a,b);v.append(max(LOWK(a,b),min(140 if cc in(a,b) or a in SML or b in SML else 60,gap(PF[k][a][3],PF[k][b][2],T,1.15 if cc in(a,b) else .6)-SB[k][a][1]-SB[k][b][0])))
        if a in NEAR and b in NEAR:                       # measured in every direction, no two letters come closer than this
            for i,k in enumerate(KL):v[i]+=LQ.place(INKP(k,a),INKP(k,b),ADV[k][a]-PADL[k][a]-PADR[k][a]+v[i],MS[k].T*(.62 if (a in DSHX)!=(b in DSHX) else .34),0,160)
        if b=='j' and a in('g','j','y','q','p'):          # two tails under the line: keep them off each other
            for i,k in enumerate(KL):
                f_=lambda n:affinity.translate(unary_union([Polygon(q.exterior) for q in bx(k,n)]),DX[k][n]-SL*350-PADL[k][n],0);xx=ADV[k][a]-PADL[k][a]-PADR[k][a];v[i]+=LQ.place(f_(a),f_(b),xx+v[i],MS[k].T*.55,0,240)
        if max(abs(x) for x in v)<(9 if a in SML or b in SML else 5):continue
        kn.append(f'pos @K_{a} @K_{b} {var(v,KL)};');cnt+=1;KV[a,b]=v
exec(open(HERE+'/wet.py').read())
# ---- master fonts
order=['.notdef','space','zwnj','zwj']+[n for n in names if n!='_dot2.s']+[n for n in COMP]+list(WEB)
order=list(dict.fromkeys(order))
quad={n:[[[[tuple(np.array(p)*U) for p in s] for s in r] for r in S[n][k]] for k in range(NM)] for n in names}
print('curves',round(time.time()-t0))
pts=0
LEAN=round(SL*350*U)          # the letters lean around the middle of their height, so they sit centred in their own space
def ring(pen,n,R,ri,k,dx,f):
    r=R[k][ri];P=[];on=[]
    for s in r:P.append((s[0][0]+dx,s[0][1]));on.append(1);P+=[(p[0]+dx,p[1]) for p in s[1:-1]];on+=[0]*(len(s)-2)
    P=np.array(P);on=np.array(on);m=len(P)
    X=np.array([f((p[0]-dx,p[1]) if f.__defaults__ is None else tuple(p)) for p in P],float)
    for i in range(m):
        if f.__defaults__ and (tuple(X[i])!=(round(P[i,0]),round(P[i,1]))):on[i]=2;P[i]=X[i]
    sm=np.zeros(m,np.bool_)
    for i in range(m):
        if on[i] and (on[i-1]==0 or on[(i+1)%m]==0):
            a=P[i]-P[i-1];b=P[(i+1)%m]-P[i];q=np.hypot(*a)*np.hypot(*b);sm[i]=q>1e-6 and a@b/q>.985
    X=FA.settle(P,on.astype(np.int64),sm,X);p=0
    X=[(int(x)-LEAN,int(y)) for x,y in X];pen.moveTo(X[0])
    for s in r:
        w=X[p+1:p+len(s)-1]+[X[(p+len(s)-1)%m]];p+=len(s)-1
        (pen.lineTo(w[0]) if len(w)==1 else pen.qCurveTo(*w))
    pen.closePath()
def mkfont(k):
    M=MS[k];fb=FontBuilder(UPM,isTTF=True);fb.setupGlyphOrder(order);fb.setupCharacterMap(cm);gl={};mt={}
    for n in order:
        pen=TTGlyphPen(None)
        if n=='.notdef':
            for a in([(60,0),(60,700),(440,700),(440,0)],[(100,40),(400,40),(400,660),(100,660)]):
                pen.moveTo(tuple(round(v*U) for v in a[0]));[pen.lineTo(tuple(round(v*U) for v in p)) for p in a[1:]];pen.closePath()
            adv=500
        elif n in('zwnj','zwj'):adv=0
        elif n=='space':adv=(215 if M.xs==1 else 215*M.xs**.8)*(1.18-.18*(M.loc[2]-17)/79)
        elif n in WEB:draw(pen,WEB[n][k]);adv=0
        elif n in COMP:
            pen=TTGlyphPen({x:None for x in order})
            for c,x,y in COMP[n][k]:pen.addComponent(c,(1,0,0,1,round(x*U),round(y*U)))
            adv=ADV[k][n]
        else:
            dx=DX[k].get(n,0)*U
            for r in quad[n][k]:
                f=lambda p:(round(p[0]+dx),round(p[1]))
                if O[0][n][1]=='A' and n.split('.')[1:2] and n.split('.')[1] in 'imf':
                    # the joint: every letter meets the next one at exactly the same height
                    W=AADV(k,n)*U;tp=round(2*M.H*M.ca*U);el=[v for v,q in((-7*U,n.split('.')[1] in'im'),(W+7*U,n.split('.')[1] in'mf')) if q]
                    def f(p,el=el,tp=tp):
                        x,y=p
                        if any(abs(x-SL*y-e)<16 for e in el):
                            if abs(y-tp)<18:y=tp
                            elif abs(y)<14:y=0
                        return round(x),round(y)
                ring(pen,n,quad[n],quad[n][k].index(r),k,dx,f)
            adv=ADV[k][n] if n in ADV[k] else (AADV(k,n) if O[0][n][1]=='A' else 0)
        g=pen.glyph(dropImpliedOnCurves=False);gl[n]=g;mt[n]=(round(adv*U),0)
    fb.setupGlyf(gl);gt=fb.font['glyf']
    for n in order:g=gt[n];g.recalcBounds(gt);mt[n]=(mt[n][0],getattr(g,'xMin',0) or 0)
    fb.setupHorizontalMetrics(mt);fb.setupHorizontalHeader(ascent=round(940*U),descent=-round(490*U),lineGap=0)
    nm=dict(familyName=FAM,styleName='Regular')      # the real names are written by export.py
    fb.setupNameTable(nm,mac=False)
    fb.setupOS2(version=4,sTypoAscender=round(940*U),sTypoDescender=-round(490*U),sTypoLineGap=0,usWinAscent=round(1010*U),usWinDescent=round(540*U),sCapHeight=round(700*U),sxHeight=round(506*U),usWeightClass=400,fsSelection=0x40|0x80,fsType=0,achVendID='NONE',ulCodePageRange1=(1<<0)|(1<<1)|(1<<4)|(1<<6)|(1<<29),ulUnicodeRange1=0b1111|(1<<13),ySubscriptXSize=1300,ySubscriptYSize=1200,ySubscriptYOffset=150,ySuperscriptXSize=1300,ySuperscriptYSize=1200,ySuperscriptYOffset=700,yStrikeoutSize=120,yStrikeoutPosition=640)
    fb.setupPost(underlinePosition=-240,underlineThickness=140);fb.font['head'].fontRevision=float(VER);return fb.font
fonts=[mkfont(k) for k in range(NM)];print('masters',round(time.time()-t0))
# ---- features
# Arabic letters that never join to the left: same clear white after each of them
def sh(k,bn):return unary_union([Polygon(q.exterior) for q in bx(k,bn)]).simplify(2)
f1={'alef.s':['uni0671','uni0627','uni0623','uni0625','uni0622'],'dal.s':['uni062F','uni0630','uni0688'],'reh.s':['uni0631','uni0632','uni0698','uni0691'],'waw.s':['uni0648','uni0624'],'heh.s':['uni0629'],'lamalef.s':[f'lam_{u}' for u in('0627','0623','0625','0622')]}
f1.update({k_[:-1]+'f':[x+'.fina' for x in v] for k_,v in list(f1.items())})
for q_,x_ in(('s',''),('f','.fina')):f1['alef.'+q_].remove('uni0625'+x_);f1['alef.%s.low'%q_]=['uni0625'+x_]      # the hamza under alef needs room too
for v in f1.values():v+=[DOS[x] for x in v if x in DOS]
inv={}
for n,b in BODY.items():
    p=b.split('.')
    if (len(p)==2 or p[2]=='w') and p[1] in 'si' and (n.endswith(('.init','.init.w')) or '.' not in n) and not n.startswith('lam_'):
        q=COMP[n][0];inv.setdefault((b,q[1][0] if len(q)>1 else '',('d' if q[1][2]<0 else 'u') if len(q)>1 else ''),[]).append(n)
CN=lambda q:'S_'+q[0].replace('.','_')+(q[1].replace('.','').replace('_','')+q[2] if q[1] else '')
for b,v in f1.items():fea.append(f"@F_{b.replace('.','_')}=[{' '.join(x for x in v if x in order)}];")
for b,v in inv.items():       # stretched and long-tailed versions start the same way, so they share the spacing
    v+=[x for n in list(v) for x in [n+'.salt']+[f'{n}.k{q}' for q in KN] if x in BODY]
    v+=[DOS[x] for x in v if x in DOS]
for b,v in inv.items():fea.append(f"@{CN(b)}=[{' '.join(v)}];")
def shd(k,b,n=None):
    n=n or inv[b][0];g=[sh(k,COMP[n][k][0][0])]
    for c,x,y in COMP[n][k][1:]:g.append(affinity.translate(sh(k,DOM.get(c,c)),x-COMP[n][k][0][1],y))
    return unary_union(g)
ka=[]
SHP=[{**{b:shd(k,b,f1[b][0]) if b.endswith('.low') else sh(k,b) for b in f1},**{b:shd(k,b) for b in inv}} for k in range(NM)]
for a in f1:
    for b in inv:
        v=[]
        for k in KL:
            TA=MS[k].T*.98;d=0;A_,B_=SHP[k][a],SHP[k][b];W=AADV(k,b[0]);A0=sh(k,a[:-4]) if a.endswith('.low') else A_;B0=sh(k,b[0]) if b[2]=='d' else B_
            for _ in range(9):
                e=B0.distance(affinity.translate(A0,W+d,0))-TA
                if abs(e)<1.5:break
                d-=e
                if d<-190:d=-190;break
            d=max(-190,min(120,d))
            while d<170 and B_.distance(affinity.translate(A_,W+d,0))<TA*.42:d+=3      # dots under the line keep clear of the tail before them
            v.append(d)
        if max(abs(x) for x in v)<4:continue
        z=var(v,KL);ka.append(f"pos @F_{a.replace('.','_')} @{CN(b)} <{z} 0 {z} 0>;")
print('pairs',cnt,len(ka))
neg=lambda D,n:var([-D[k][n] for k in range(NM)])
big=lambda D,n:max(abs(D[k][n]) for k in range(NM))>=1
END=[n for n in BODY if ARF(n) in 'sf']+ARP;STA=[n for n in BODY if ARF(n) in 'si']+ARP;BOXL=[n for n in LTR if n not in ARP];PUN=[n for n in LTR if n in('period','colon','exclam','comma','parenleft','parenright','hyphen','guillemotleft','guillemotright')]
BOXC=f"@BOX=[{' '.join(BOXL)}];\n@BOXS=[space {' '.join(PUN+STA)}];\n@BOXE=[space {' '.join(PUN+END)}];\n@STA=[{' '.join(STA)}];\n@END=[{' '.join(END)}];"
PA=[f'pos {n} @BOX {neg(PADR,n)};' for n in BOXL if big(PADR,n)];PB=[f'pos @BOX {n} {neg(PADL,n)};' for n in BOXL if big(PADL,n)]
# word space: a letter that hangs out (f, j, T, y) keeps at least most of the white that a plain stem has next to a space
def spv(k,n,i):
    P=(PADL,PADR)[i][k];w=EDGE(k)-P[n];return (w*.6 if w<0 and (n in('j','uni0237') or n in bcl.get('j',[])) else max(w,.75*(EDGE(k)-P['n' if n in SML else 'H'])))-EDGE(k)
SPA=[f'pos {n} space {var([spv(k,n,1) for k in range(NM)])};' for n in BOXL if big(PADR,n)];SPB=[f'pos space {n} {var([spv(k,n,0) for k in range(NM)])};' for n in BOXL if big(PADL,n)]
rt=lambda v:f'<{v} 0 {v} 0>'
PC=[f'pos {n} @BOXS {rt(neg(PADL,n))};' for n in END if big(PADL,n)];PD=[f'pos @BOXE {n} {rt(neg(PADR,n))};' for n in STA if big(PADR,n)]
PC+=[f'pos {n} @STA {rt(neg(PADL,n))};' for n in PUN if big(PADL,n)];PD+=[f'pos @END {n} {rt(neg(PADR,n))};' for n in PUN if big(PADR,n)]
sb=lambda q:'\n'.join(f'sub {x} by {y};' for x,y in q)
# room for single pairs, measured on the finished shapes by clear.py: accents, bars, signs and dots that would come too near
import json
CLR=HERE+f'/clear{FACE}.json';CLR=json.load(open(CLR)) if os.path.exists(CLR) and not os.environ.get('NOCLEAR') else {}
cv=lambda v,r:f'<{z} 0 {z} 0>' if r and (z:=var([x/U for x in v],KL)) else var([x/U for x in v],KL)
cl1=[f'pos {q[0]} {q[1]} {cv(v,0)};' for k_,v in CLR.items() if len(q:=k_.split())==2 and q[0] in order and q[1] in order]
cl2=[f'pos {q[0]} {q[1]} {cv(v,1)};' for k_,v in CLR.items() if len(q:=k_.split())==3 and q[0] in order and q[1] in order]
CAX=f"lookup CA {{lookupflag RightToLeft IgnoreMarks; {chr(10).join(cl2)}}} CA;" if cl2 else ''
print('single pairs',len(cl1),len(cl2))
mk=[];mm=[]
for u,s in MARKS.items():
    n='uni%04X'%u;e=[E0[k][n] for k in range(NM)];y=[(x[2] if s=='t' else x[3]) for x in e];xx=[SL*v for v in y]
    mk.append(f"markClass {n} <anchor {var(xx)} {var(y)}> @{'TOP' if s=='t' else 'BOT'};")
    if s=='t':y2=[x[3]+16 for x in e];mm.append(f"pos mark {n} <anchor {var([SL*v for v in y2])} {var(y2)}> mark @TOP;")
mb=[f"pos base {n} <anchor {var([q[0] for q in a])} {var([q[1] for q in a])}> mark @TOP <anchor {var([q[2] for q in a])} {var([q[3] for q in a])}> mark @BOT;" for n,a in ANCH.items()]
for n,(cl,an) in LMK.items():
    mk.append(f"markClass {n} <anchor {var([q[0] for q in an])} {var([q[1] for q in an])}> @{cl};")
    if cl=='LTOP':mm.append(f"pos mark {n} <anchor {var([q[2] for q in an])} {var([q[3] for q in an])}> mark @LTOP;")
mb+=[f"pos base {n} "+' '.join(f"<anchor {var([q[i] for q in a])} {var([q[i+1] for q in a])}> mark @{c}" for i,c in((0,'LTOP'),(2,'LBOT'),(4,'LOGO')))+';' for n,a in LAN.items() if n!='uni25CC']
a=LAN['uni25CC'];mb.append("pos base uni25CC "+' '.join(f"<anchor {var([q[i] for q in a])} {var([q[i+1] for q in a])}> mark @{c}" for i,c in((0,'LTOP'),(2,'LBOT'),(4,'LOGO'),(0,'TOP'),(2,'BOT')))+';')
mset=['uni%04X'%u for u in MARKS]+list(LMK)+list(WEB);base=[n for n in order if n not in mset and n!='.notdef']
kas=[f"sub {n} {' '.join(['uni0640']*k)} by {n}.k{k};" for n,k in sorted(set(KASHF),key=lambda q:-q[1])]
nl='\n'
up=[n for n,p in WIDE if p=='u'];dn=[n for n,p in WIDE if p=='d'];med=lambda q:[n for n in q if n.endswith('.medi')]
tall=[n for n in order if BODY.get(n) in('lam.m','kaf.m','lam.f','kaf.f','alef.f','lamalef.f','heh.m') or n in('uni0698.fina','uni0698.fina.do')]
fea.append(f"lookup W1 {{lookupflag RightToLeft IgnoreMarks; {sb([(n,n+'.w') for n in up+dn])}}} W1;")
CAL=f"sub [{' '.join(up)}]' lookup W1 [{' '.join(med(up)+tall)}]; sub [{' '.join(dn)}]' lookup W1 [{' '.join(med(dn)+[n for n in order if BODY.get(n) in('yeh.f','heh.m')])}];"
exec(open(HERE+'/sets.py').read())
fea.append(f'''{nl.join(mk)}
feature ccmp {{lookup SD {{sub [i j]' [{' '.join(n for n,(cl,_) in LMK.items() if cl=='LTOP')}] by [dotlessi uni0237];}} SD;\nlookup SO {{sub iogonek by dotlessi uni0328;}} SO;\nlookup SX {{sub iogonek' lookup SO [{' '.join(n for n,(cl,_) in LMK.items() if cl=='LTOP')}];}} SX;}} ccmp;
feature init {{{sb(FT["i"])}}} init; feature medi {{{sb(FT["m"])}}} medi; feature fina {{{sb(FT["f"])}}} fina;
{SMALLC}
feature rlig {{lookupflag RightToLeft IgnoreMarks; {" ".join(LIG)}}} rlig;
feature liga {{lookupflag RightToLeft IgnoreMarks; {nl.join(kas)}}} liga;
feature calt {{ lookup WI {{lookupflag RightToLeft IgnoreMarks; {CAL}}} WI; lookup CO {{lookupflag IgnoreMarks; sub [{UPC}] {un(':')}' by {un(':')}.case; sub [{UPC}] [{DA}]' by [{DB}]; sub [{UPC}] space [{DA}]' by [{DB}]; sub [{OA}]' [{UPC}] by [{OB}]; sub [{' '.join(ARD)}] {un(':')}' [{' '.join(ARD)}] by {ca};}} CO; }} calt;
feature salt {{{sb(SALT)}}} salt;
{SETS}
{BOXC}
{WET}
feature kern {{ lookup PA {{lookupflag IgnoreMarks; {nl.join(PA)}}} PA; lookup PB {{lookupflag IgnoreMarks; {nl.join(PB)}}} PB; lookup SPA {{lookupflag IgnoreMarks; {nl.join(SPA)}}} SPA; lookup SPB {{lookupflag IgnoreMarks; {nl.join(SPB)}}} SPB; lookup PC {{lookupflag RightToLeft IgnoreMarks; {nl.join(PC)}}} PC; lookup PD {{lookupflag RightToLeft IgnoreMarks; {nl.join(PD)}}} PD; lookup KL {{lookupflag IgnoreMarks; {nl.join(kn)}}} KL; lookup KA {{lookupflag RightToLeft IgnoreMarks; {nl.join(ka)}}} KA; lookup CL {{lookupflag IgnoreMarks; {nl.join(cl1)}}} CL; {CAX} }} kern;
feature mark {{{nl.join(mb)}}} mark; feature mkmk {{{nl.join(mm)}}} mkmk;
table GDEF {{ GlyphClassDef [{" ".join(n for n in base if not n.startswith('lam_'))}],[{" ".join(n for n in base if n.startswith('lam_'))}],[{" ".join(mset)}],; {" ".join(f'LigatureCaretByPos {n} {round(ADV[0][n]*U/2)};' for n in base if n.startswith('lam_'))} }} GDEF;''')
exec(open(HERE+'/export.py').read())
