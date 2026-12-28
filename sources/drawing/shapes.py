"""Mekkdo: every outline as a function of weight, width and optical size.
Strokes are slanted first and inked after, so every stroke keeps one thickness and every end is a clean round."""
import sys,math
sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__)))
import numpy as np
from shapely.geometry import LineString,Point,Polygon,MultiPolygon,box
from shapely.ops import unary_union
from shapely import affinity
import eng,spl
# fine enough that the ink never shows a facet
_arc,_bz=eng.arc,spl.bz
eng.arc=lambda *q,n=72:_arc(*q,n=n*3)
spl.bz=lambda *q,n=60:_bz(*q,n=n*3)
arc,bz=eng.arc,spl.bz
from spl import sp
import arabic as AR
import symbols as OLD
SL=.2;b,t,m=63,637,350
a=lambda *q:arc(*q,n=72)
def lerp(x,pts):
    if x<=pts[0][0]:return pts[0][1]
    for (x0,y0),(x1,y1) in zip(pts,pts[1:]):
        if x<=x1:return y0+(y1-y0)*(x-x0)/(x1-x0)
    return pts[-1][1]
class M:
    def __init__(s,wght=400,wdth=100,opsz=96):
        s.loc=(wght,wdth,opsz);z=(opsz-17)/79
        s.xs=wdth/100;nf=max(0,(100-wdth)/25);wf=max(0,(wdth-100)/50);hf=(wght-400)/500
        cut=1-.2*nf*max(0,hf)+.05*wf*max(0,hf)
        s.ST=(lerp(wght,[(100,22),(400,78),(900,150)])+lerp(wght,[(100,9),(400,3),(900,-12)])*(1-z))*cut
        s.RC=lerp(wght,[(100,14),(400,42),(900,80)])*(.5+.5*z)*(1-.25*nf)
        s.S=(lerp(wght,[(100,22),(400,75),(900,136)])+lerp(wght,[(100,9),(400,3),(900,-12)])*(1-z))*cut
        s.R=lerp(wght,[(100,10),(400,34),(900,46)])*(.55+.45*z)*(1-.25*nf)
        s.h=s.ST/2;s.H=s.S/2
        s.wd=lerp(wght,[(100,.94),(400,.97),(900,1.1)])*s.xs
        s.kx=lerp(wght,[(100,.99),(400,1.03),(900,1.1)])*s.xs
        s.cl=lerp(wght,[(100,.97),(400,.94),(900,.9)])      # Latin: horizontals a touch thinner than verticals
        s.ca=lerp(wght,[(100,1.02),(400,1.05),(900,1.08)])  # Arabic: horizontals a touch heavier, as the reed pen does
        s.T=lerp(wght,[(100,118),(400,104),(900,76)])*(1.4-.4*z)*(1-.14*nf)*(1+.14*wf)
        s.os=11
        s.dot=14+s.h*1.0+(1-z)*4;s.r=(s.S*.41+12)*(1.1-.1*z)*(1-(.09+.055*max(0,hf))*nf);s.hw=8+s.S*.215;s.h2=6+s.S*.165
        s.op=1-z
def nholes(g,amin=30):return sum(1 for p in gs(g) for r in p.interiors if Polygon(r).area>amin)
def gs(g):
    if isinstance(g,list):return [p for q in g for p in gs(q)]
    return [p for p in(g.geoms if hasattr(g,'geoms') else [g]) if p.geom_type=='Polygon' and p.area>20]
def line(k,h):return mark((LineString(k) if len(k)>1 else Point(k[0])).buffer(h,48),[k])
SKEL={}      # drawing -> the strokes it was inked from, so that a point can be found again on the same spot of the same stroke
def mark(g,ss):SKEL[id(g)]=(g,[list(k) for k in ss]);return g
def ink(ss,h,rc,c=1,ro=.84):
    """strokes (already slanted) -> ink: round pen, then the bite, never closing a counter"""
    u=unary_union([line([(x,y/c) for x,y in k],h) for k in ss]);n=nholes(u);q=len(gs(u))
    r=rc
    while True:
        g=u.buffer(r,48).buffer(-r,48);g=g.buffer(-h*ro,48).buffer(h*ro,48)
        if nholes(g)==n or r<1.5:break
        r*=.86
    return mark(affinity.scale(g,1,c,origin=(0,0)),ss)
sk=lambda k:[(x+SL*y,y) for x,y in k]
def on(k,y):
    """x where a stroke crosses height y"""
    for (x0,y0),(x1,y1) in zip(k,k[1:]):
        if (y0-y)*(y1-y)<=0 and y0!=y1:return x0+(x1-x0)*(y-y0)/(y1-y0)
# ------------------------------------------------------------------ Latin skeletons
st=lambda x0,x1,x2:bz((x0,t),(x0-(x0-x1)*.9,t-190),(x1-(x1-x2)*.2,m-110),(x2,b))
N={}
def A(c,w,*s,k=1,o='',v=None):N[c]=(w,s,k,o)
s0,s1=bz((50,b),(112,420),(172,t),(285,t)),bz((285,t),(405,t),(452,480),(488,b))
A('A',540,s0+s1[1:],bz((on(s0,244),244),(200,226),(360,226),(on(s1,244),244)),k=.8,o='t')
V=st(82,66,63);B1=bz((390,507),(390,400),(290,362),(on(V,362),362))
A('B',510,V,bz((82,t),(280,t),(390,612),(390,507))+B1[1:],bz((on(V,362),362),(330,362),(447,322),(447,216))+bz((447,216),(447,100),(310,b),(63,b))[1:],k=.5)
A('C',500,a(268,m,205,287,48,310),o='tb')
A('D',530,V,bz((82,t),(330,t),(467,545),(467,345))+bz((467,345),(467,145),(310,b),(63,b))[1:])
A('E',480,[(425,t),(232,t)]+a(232,501,148,136,90,270)[1:]+[(318,365)],[(318,365),(218,365)]+a(218,214,155,151,90,270)[1:]+bz((218,b),(315,b),(380,95),(417,165))[1:],k=.55,o='b')
F0=st(122,86,63)
A('F',460,F0,[(122,t),(410,t)],bz((on(F0,350),350),(160,340),(260,340),(350,350)),k=.7)
A('G',550,a(270,m,207,287,48,270)+bz((270,b),(400,b),(487,150),(487,312))[1:],[(487,312),(340,312)],k=.6,o='tb')
H0,H1=st(82,68,63),st(470,460,477)
A('H',540,H0,H1,bz((on(H0,354),354),(180,336),(340,336),(on(H1,354),354)))
A('I',126,[(63,b),(63,t)])
A('J',420,bz((345,t),(368,340),(350,b),(198,b))+bz((198,b),(118,b),(72,105),(63,185))[1:],o='b')
K0=st(88,70,63);K1=bz((455,t),(385,520),(270,390),(on(K0,300),300))
A('K',540,K0,K1,bz((on(K1,338),338),(215,215),(330,88),(477,74)))
A('L',440,bz((88,t),(48,300),(20,b),(170,b))+bz((170,b),(250,b),(310,70),(377,94))[1:],o='b')
A('M',690,st(132,86,63),[(132,t),(306,214),(520,t)],st(520,545,627))
A('N',570,H0,[(82,t),(488,b)],st(507,488,488))
A('O',540,a(270,m,207,287,0,360),o='tb')
P0=st(82,68,63)
A('P',500,P0,bz((82,t),(310,t),(437,600),(437,468))+bz((437,468),(437,335),(300,286),(on(P0,284),284))[1:],k=.85)
A('Q',560,a(270,m,207,287,0,360),bz((405,128),(441,86),(494,43),(556,8)),k=.7,o='tb')
R1=bz((417,480),(417,370),(290,322),(on(P0,320),320))
A('R',530,P0,bz((82,t),(300,t),(417,600),(417,480))+R1[1:],bz((205,on([(y,x) for x,y in R1],205)),(275,195),(370,88),(480,74)),k=.75)
A('S',480,a(240,493,165,144,32,270)+a(240,206,175,143,90,-150)[1:],k=.5,o='tb')
T0=bz((52,630),(180,640),(320,640),(448,630))
A('T',500,T0,st(262,247,236))
A('U',530,bz((70,t),(40,240),(85,b),(250,b))+bz((250,b),(405,b),(462,250),(462,t))[1:],o='b')
A('V',530,bz((58,t),(80,360),(150,160),(248,b))+bz((248,b),(350,210),(440,400),(472,t))[1:])
A('W',750,bz((58,t),(66,400),(105,190),(180,b)),[(180,b),(360,480),(540,b)],bz((540,b),(615,190),(675,400),(692,t)),k=.8)
A('X',530,bz((72,t),(165,390),(315,170),(472,76)),bz((455,t),(365,440),(200,250),(58,b)))
A('Y',520,bz((58,t),(82,430),(160,336),(255,336))+bz((255,336),(355,336),(430,455),(462,t))[1:],bz((255,336),(228,250),(214,150),(212,b)))
A('Z',500,bz((66,630),(180,640),(320,640),(434,630)),bz((434,630),(320,430),(190,230),(63,76)),bz((63,76),(180,56),(320,56),(440,82)))
# figures, redrawn with the same moves as the capitals
A('0',480,a(240,m,177,287,0,360),o='tb')
A('1',330,bz((63,508),(140,520),(214,570),(236,t))+bz((236,t),(214,440),(204,240),(200,b))[1:],k=.7)
A('2',470,a(232,488,158,149,168,-12)+bz((387,457),(360,300),(180,205),(63,74))[1:],bz((63,74),(180,54),(300,56),(410,86)),k=.7,o='t')
A('3',460,a(213,501,146,136,146,-90),[(150,365),(213,365)]+a(213,214,176,151,90,-146)[1:],k=.55,o='tb')
A('4',500,bz((356,t),(250,470),(140,330),(60,196))+bz((60,196),(190,182),(320,182),(444,200))[1:],bz((356,t),(352,440),(342,240),(334,b)),k=.35)
A('5',460,[(392,t),(128,t)],bz((128,t),(112,540),(98,450),(92,362))+bz((92,362),(190,430),(396,430),(396,238))[1:]+bz((396,238),(396,120),(310,b),(212,b))[1:]+bz((212,b),(130,b),(82,100),(60,150))[1:],k=.6,o='b')
A('6',480,bz((372,t),(190,592),(63,420),(63,235))+a(238,235,175,172,180,540)[1:],k=.6,o='b')
A('7',450,bz((56,630),(160,640),(280,640),(392,630)),bz((392,630),(300,450),(196,250),(166,b)))
A('8',480,a(240,500,146,137,0,360),a(240,212,170,149,0,360),k=.45,o='tb')
A('9',480,bz((108,b),(290,108),(417,280),(417,465))+a(242,465,175,172,0,-360)[1:],k=.6,o='t')
A('Þ',480,P0,bz((on(P0,528),528),(320,528),(427,484),(427,350))+bz((427,350),(427,216),(300,172),(on(P0,170),170))[1:],k=.8)
# crowded letters carry a little less ink as the weight grows, so the grey stays even
THN={'B':.95,'E':.95,'8':.92,'4':.82,'S':.96,'M':.88,'W':.88,'V':.95,'Z':.92,'2':.95,'7':.96,'N':.92,'G':.96,'3':.95,'Q':.93,'5':.96,'6':.96,'9':.96}
THA={'heh':.84,'hehd':.84,'feh':.94,'qaf':.94,'meem':.94,'waw':.94,'sad':.9,'tah':.9}
BITE={'M':.5,'N':.5,'Q':.4,'V':.5,'W':.5,'X':.75,'Z':.5,'2':.55,'4':.6,'7':.6}      # their corners take a smaller bite as the weight grows, so the letter stays open
def lat(c,M,h=None):
    W,ss,k,o=N[c];k*=1-(1-BITE.get(c,1))*max(0,M.loc[0]-400)/500;h=h or M.h*(1-(1-THN.get(c,1))*max(0,M.loc[0]-400)/500);cl=M.cl;hc=h*cl;W2=W*M.wd
    if W>150:W2=max(W2,2*h+(W-126)*.55*M.xs)
    lo=-M.os if 'b' in o else 0;hi=700+(M.os if 't' in o else 0)
    f=lambda p:((h+(p[0]-63)*(W2-2*h)/(W-126)) if W>150 else h,lo+hc+(p[1]-63)*(hi-lo-2*hc)/574)
    return ink([sk([f(p) for p in q]) for q in ss],h,M.RC*k,cl)
SYM={k:v for k,v in OLD.L.items() if not k.isalnum() and k not in '.,:;!?"\'’'}
SYM['€']=(500,(*[[(x+40,y) for x,y in q] for q in OLD.L['C'][1]],[(45,432),(300,432)],[(45,268),(280,268)]),{});SYM['¥']=(500,([(58,637),(250,330),(442,637)],[(250,330),(250,63)],[(100,296),(400,296)],[(100,150),(400,150)]),{})
SYM['%']=(720,(a(150,500,87,137,0,360),a(570,200,87,137,0,360),[(505,637),(215,63)]),{})
SYM['«']=(560,([(230,520),(70,350),(230,180)],[(490,520),(330,350),(490,180)]),{});SYM['»']=(560,([(70,520),(230,350),(70,180)],[(330,520),(490,350),(330,180)]),{})
# half the stroke of each sign in the heaviest weight, and how much wider the sign gets to stay open
SYH={'#':58,'$':60,'€':60,'£':60,'¥':50,'¢':60,'₹':48,'&':64,'@':52,'%':54,'§':52,'*':50,'«':54,'»':54,'‹':54,'›':54,'{':52,'}':52,'~':54,'(':55,')':55}
SYW={'&':1.1,'@':1.07,'#':1.1,'€':1.06,'¥':1,'₹':1}
def sym(c,M):
    W,ss,_=SYM[c];h=min(M.h,lerp(M.loc[0],[(100,M.h),(400,M.h*.95),(900,SYH.get(c,57))]));W2=W*(1+(M.wd-1)*.8)*(1+(SYW.get(c,1.08 if c in '%$£¢§«»‹›*{}<>=+' else 1.05)-1)*max(0,M.loc[0]-400)/500)
    f=lambda p:((h+(p[0]-63)*(W2-2*h)/(W-126)) if W>150 else p[0]-63+h,h+(p[1]-63)*(700-2*h)/574)
    return ink([sk([f(p) for p in q]) for q in ss],h,M.RC*(.25 if c in '#@%&$€£¥¢§₹' else .45),1)
D=lambda x,y,r:Point(x+SL*y,y).buffer(r,32)
def punct(M):
    d,h=M.dot,M.h;o={}
    tl=lambda x,y,L=122:line(sk([(x,y),(x-14,y-L)]),h*.94)
    o['.']=D(0,d,d);o[',']=tl(0,d);o[':']=[D(0,d,d),D(0,440,d)];o[';']=[tl(0,d),D(0,440,d)]
    o['!']=[D(0,d,d),line(sk([(0,2*d+34+h+(1-0)*10),(6,700-h)]),h)];o['¡']=[affinity.rotate(g,180,origin=(70,350)) for g in o['!']]
    q=bz((58,560),(70,700-h),(330,740-h),(330,545))+bz((330,545),(330,430),(196,430),(196,2*d+30+h))[1:]
    q=[(x*M.xs if x!=196 else 196*M.xs,min(y,700-h+6)) for x,y in q]
    o['?']=[ink([sk(q)],h,20),D(196*M.xs,d,d)];o['¿']=[affinity.rotate(g,180,origin=(196*M.xs+70,350)) for g in o['?']]
    qs=lerp(M.loc[0],[(100,h),(400,h*.95),(900,58)]);g2=2*qs+34
    up=line(sk([(0,700-qs),(-14,548)]),qs);dn=affinity.rotate(up,180,origin=(125,624));T=affinity.translate
    o["'"]=line(sk([(0,700-qs),(0,540)]),qs);o['"']=[o["'"],T(o["'"],g2,0)];o['’']=up;o['‘']=dn;o['”']=[up,T(up,g2,0)];o['“']=[dn,T(dn,g2,0)]
    lo=T(up,-SL*600,-(up.bounds[1]+104));o['‚']=lo;o['„']=[lo,T(lo,g2,0)]
    o['…']=[D(i*(2*d+46),d,d) for i in range(3)];o['·']=D(0,350,d);o['•']=D(0,350,d*1.25+30)
    ac=ACC(M);o['°']=line(sk(a(0,580,74,74,0,360)),ac*.8)
    o['÷']=[line(sk([(63*M.xs,350),(367*M.xs,350)]),min(M.h,ac*1.18)),D(215*M.xs,350+ac+M.dot*.92+34+M.dot*.4,M.dot*.92),D(215*M.xs,350-ac-M.dot*.92-34-M.dot*.4,M.dot*.92)]
    bw=affinity.scale(Point(0,0).buffer(1,64),168*M.xs+h*.3,(700-300)/2);hh=min(h,62);xs=(300*M.xs,300*M.xs+2*hh+max(84,112*M.xs))
    o['¶']=affinity.affine_transform(unary_union([unary_union([affinity.translate(bw,210*M.xs+20,500),LineString([(xs[0],700-hh),(xs[0],300)]).buffer(hh,48)]).buffer(60,48).buffer(-60,48),LineString([(210*M.xs+20,700-hh),(xs[1],700-hh)]).buffer(hh,48),LineString([(xs[0],700-hh),(xs[0],hh)]).buffer(hh,48),LineString([(xs[1],700-hh),(xs[1],hh)]).buffer(hh,48)]),[1,SL,0,1,0,0])
    return o
ACC=lambda M:lerp(M.loc[0],[(100,M.h*1.0),(400,M.h*.85),(900,48)])
def accents(M):
    ac=ACC(M);L=lambda *k:line(sk(k),ac);y=0;P=lambda x,yy,r:D(x,yy,r);w=lerp(M.xs*100,[(75,.84),(100,1),(150,1.25)])
    e=lambda k:[(x*w,y) for x,y in k]
    return {'grave':L(*e([(-48,74),(44,0)])),'acute':L(*e([(50,74),(-42,0)])),'circumflex':ink([sk(e([(-80,0),(0,72),(80,0)]))],ac,M.RC*.25),'caron':ink([sk(e([(-80,72),(0,0),(80,72)]))],ac,M.RC*.25),
     'tilde':line(sk(e(sp((-105,6),(-50,50),(45,10),(105,54)))),ac*.92),'dieresis':[P(-82*w-ac*.2,22,ac*1.12),P(82*w+ac*.2,22,ac*1.12)],'ring':line(sk(a(0,40,48,48,0,360)),ac*.62),'macron':L(*e([(-85,18),(85,18)])),
     'breve':line(sk(e(a(0,72,82,72,190,350))),ac*.92),'dotaccent':P(0,24,ac*1.2),'hungarumlaut':[L((-22,74),(-76,0)),L((96,74),(42,0))],
     'cedilla':line(sk(sp((0,-6),(28,-80),(-10,-130),(-60,-128))),ac*.8),'commaaccent':L((8,-85),(-14,-150)),'ogonek':line(sk(sp((0,8),(-40,-68),(-14,-122),(36,-118))),ac*.75)}
# ------------------------------------------------------------------ Arabic
X_=300;G=AR.G
def y_(Y,M):hc=M.H*M.ca;return hc+(Y-58)*(700-2*hc)/584
def P_(p,M):return (p[0]*M.kx,y_(p[1],M))
XS={'beh':(130,106),'lam':(130,106),'seen':(126,106),'feh':(238,238),'ain':(230,268),'jeem':(180,180),'sad':(110,110),'tah':(150,150),'kaf':(300,300),'heh':(350,238)}
def tl_(x,y0,dp,ln,up):return bz((x,y0),(x,y0-(y0+dp)*.75),(x-ln*.22,-dp),(x-ln*.48,-dp))+bz((x-ln*.48,-dp),(x-ln*.72,-dp),(x-ln*.9,-dp+(up+dp)*.35),(x-ln,up))[1:]
def bs_(x,dp,ln,up):return bz((x,58),(x-ln*.16,40),(x-ln*.3,-dp),(x-ln*.5,-dp))+bz((x-ln*.5,-dp),(x-ln*.74,-dp),(x-ln*.9,-dp+(up+dp)*.35),(x-ln,up))[1:]
def tailskel(n,f):
    S=f=='s';e=lambda x,W:[] if S else [[(x,58),(W+X_,58)]]
    if n=='noon':W=900 if S else 934;return W,[[(824,315),(824,58)]+tl_(824,58,112,750,96)[1:]]+e(824,W)
    if n=='beh':W=980 if S else 1016;return W,[[(906,335),(906,58)]+bs_(906,34,832,176)[1:]]+e(906,W)
    if n=='feh':W=1130 if S else 1166;return W,[a(918,194,136,136,0,360),bs_(918,34,844,176)]+e(918,W)
    if n=='qaf':W=1060 if S else 1092;return W,[a(846,194,136,136,0,360),[(982,194),(982,58)]+tl_(982,58,112,908,96)[1:]]+e(982,W)
    if n=='yeh':
        if S:return 1010,[a(790,246,132,110,36,270)+a(790,-26,150,162,90,-20)[1:]+bz((931,-81),(890,-180),(700,-200),(520,-200))[1:]+bz((520,-200),(300,-200),(150,-130),(74,0))[1:]]
        return 990,[[(990+X_,58),(730,58)]+a(730,-68,150,126,90,-20)[1:]+bz((871,-111),(830,-205),(660,-222),(490,-222))[1:]+bz((490,-222),(290,-222),(150,-150),(74,-20))[1:]]
    if n=='seen':d=464;W=872+d if S else 892+d;return W,[[(824,315),(824,58)]+tl_(824,58,112,750,96)[1:],[(824,58),(796+d+(0 if S else 96+X_),58)],[(578+d,315),(578+d,58)],[(796+d,335),(796+d,58)]]
    if n=='sad':d=464;W=890+d if S else 926+d;return W,[[(824,275),(824,58)]+tl_(824,58,112,750,96)[1:],AR.lp(370+d,814+d)]+([] if S else [[(600+d,58),(W+X_,58)]])
    if n=='lam':W=900 if S else 934;return W,[[(824,642),(824,58)]+tl_(824,58,112,750,96)[1:]]+e(824,W)
    if n=='kaf':d=420;W=660+d if S else 680+d;return W,[[(570+d,642),(290+d,440),(500+d,58)]+bs_(500+d,34,846,176)[1:]]+([] if S else [[(500+d,58),(W+X_,58)]])
def skel(n,f,k=0):
    """raw strokes, width; k = kashida steps; the ain head comes back separately because it takes a smaller bite"""
    if k=='tail':w,s=tailskel(n,f);return w,[list(q) for q in s],None
    w,s=G[n][f];s=[list(q) for q in s];hd=None
    if n=='ain' and f in'mf':
        c0={'m':268,'f':270}[f];w+=60;hd=[(c0,58),(c0-208,384),(c0+208,384),(c0,58)]
        s=[[(-X_,58),(w+X_,58)]] if f=='m' else [[(c0,58),(w+X_,58)],bz((c0+70,58),(c0+5,58),(c0-76,46),(c0-123.1,-6.3))+a(c0+24,-122,192,180,140,302)[1:]]
    if n=='jeem' and f in'sf':
        cy=-52 if f=='s' else -92;s[0]=[(66,385),(372,335)]+bz((372,335),(250,235),(82,130),(82,cy))[1:]+a(262,cy,180,184,180,300)[1:]
        if f=='f':s[1][0]=(on(s[0],58),58)
    if n=='reh' and f=='f':s[1][0]=(on(s[0],58),58)
    if n=='waw' and f=='f':s[2][0]=(on(s[1],58),58)
    if n=='qaf' and f=='f':s[2][0]=(516,58)
    if k:
        K=100*k;x0=XS[n][0 if f=='i' else 1];o=[]
        for z in s:
            if z[0][0]==-X_:z=z[::-1]
            if z[-1][0]==-X_:
                z=z[:-1]
                if len(z)==1 and z[0][0]>x0:z=[z[0],(x0,58)]
                elif len(z)>1 and z[-1][1]==58 and z[-1][0]>x0:z.append((x0,58))
            if len(z)>1:o.append([(x+K,y) for x,y in z])
        x=x0+K;D_=min(78,36+8*k);Ln=x
        o.append([(x-Ln*u,58-D_*6.75*u*(1-u)**2) for u in [i/90 for i in range(91)]]+[(-X_,58)])     # one unbroken pull, no seam in it
        s=o;w+=K
        if hd:hd=[(x+K,y) for x,y in hd]
    return w,s,hd
def widen(M):
    """extra room for a tooth whose dots would touch the next letter's dots; nothing in the light weights"""
    g=M.r*.34+5;return max(0,(4*M.r+2.3*g)-212*M.kx)/M.kx
def arb(n,f,M,k=0):
    ex=0
    if k=='w':ex=widen(M);k=0
    w,s,hd=skel(n,f,k)
    if ex or n=='beh':
        if ex:s=[[(x+ex if x!=-X_ else x,y) for x,y in q] for q in s];w+=ex
    R=M.R;H=M.H
    if n=='hamza':H*=.78;R*=.35
    if n=='yehb':R*=.4
    if n=='seen':R*=1-.62*max(0,M.loc[0]-400)/500*max(0,min(1,(1.12-M.xs)/.37))      # keep the three teeth open where they crowd
    if (n,f)==('hehd','s'):H*=1-.14*max(0,M.loc[0]-400)/500;R*=.7
    if (n in('ain','yeh') and f=='s') or (n=='yeh' and k=='tail'):R*=.2
    if (n,f)==('ain','i'):R*=.5
    T=lambda q:sk([P_(p,M) for p in q])
    th=1-(1-(1 if (n,f)==('hehd','s') else THA.get(n,1)))*max(0,M.loc[0]-400)/500
    if th<1:
        cl=lambda q:abs(q[0][0]-q[-1][0])<1 and abs(q[0][1]-q[-1][1])<1
        rg=[q for q in s if cl(q) or ((n,f) in(('heh','i'),('hehd','s')) and len(q)==2 and q[0][0]==q[1][0])];ot=[q for q in s if q not in rg]
        lo=(H-H*th)*M.ca      # stretch the thinner ring down so it still sits on the baseline
        y0=y_(58,M);yt=max([p[1] for q in rg for p in T(q)],default=y0+1)
        if n in('waw','qaf'):ot=[[(x-(H-H*th)/M.kx,y) for x,y in q] if q[0][1]==194 else q for q in ot]      # the tail leaves the ring on one outer edge
        thin=[]          # a stroke that runs into the foot of a ring takes the ring's thickness there, so the counter stays round
        for i,q in enumerate(ot):
            for g_ in rg:
                X_s=[x for x,_ in g_];cx=(min(X_s)+max(X_s))/2;cut=(max(X_s)-min(X_s))/2-41
                if len(g_)>2 and cut>0:
                    for e in(0,-1):
                        if abs(q[e][1]-58)<1 and abs(q[e][0]-cx)<3:
                            z=np.array(q if e==0 else q[::-1],float);z=np.concatenate([np.linspace(z[j],z[j+1],40,endpoint=False) for j in range(len(z)-1)]+[z[-1:]]);j=int(np.argmax(np.abs(z[:,0]-cx)>cut))
                            if j:thin.append([tuple(p) for p in z[:j+1]]);q=[tuple(p) for p in z[j:]];q=q if e==0 else q[::-1]
            ot[i]=q
        rg=rg+thin
        u=unary_union([line([(x,(y-lo*max(0,min(1,(yt-y)/(yt-y0))))/M.ca) for x,y in T(q)],H*th) for q in rg]+[line([(x,y/M.ca) for x,y in T(q)],H) for q in ot]);nh=nholes(u);r=R
        while True:
            g=u.buffer(r,48).buffer(-r,48);g=g.buffer(-H*th*.84,32).buffer(H*th*.84,32)
            if nholes(g)==nh or r<1.5:break
            r*=.86
        g=affinity.scale(g,1,M.ca,origin=(0,0))
    else:g=ink([T(q) for q in s],H,R,M.ca)
    if hd:
        g=g.union(ink([T(hd)],H*.9,R*.25,M.ca));r=min(12,R*.5);g=g.buffer(r,24).buffer(-r,24)
    W=w*M.kx;l=-7 if (f in'im') else -3000;r=W+7 if f in'mf' else W+3000
    if k=='tail' and f=='s':l,r=-3000,W+3000
    cp=Polygon([(l+SL*-900,-900),(r+SL*-900,-900),(r+SL*1500,1500),(l+SL*1500,1500)])
    return mark(g.intersection(cp),[T(q) for q in s]+([T(hd)] if hd else [])),W
def small(M):
    """dots, hamza, madda, marks: parts that are placed on the letters"""
    r=M.r;hw=M.hw;g=r*.34+5;d=r+g/2;o={};up=(2*r+g)*.866
    for nm,q in(('',1),('.s',.68)):
        o['_dot1'+nm]=D(0,0,r*q)
        o['_dot2'+nm]=[D(-d*q,0,r*q),D(d*q,0,r*q)];o['_dot3'+nm]=[D(-d*q,0,r*q),D(d*q,0,r*q),D(0,up*q,r*q)]
    o['_dot3b']=[D(-d,0,r),D(d,0,r),D(0,-up,r)]
    o['_hamza']=ink([sk(arc(4,20,56,50,45,270)+[(60,-30)]),sk([(-62,-64),(64,-30)])],hw,6)
    o['_madda']=line(sk(sp((-130,-20),(-60,28),(50,-20),(130,28))),hw)
    h2=M.h2;d2=min(h2,4+M.S*.12);L=lambda *k:line(sk(k),h2);fat=lambda y:L((-58,y-14),(58,y+22));g2=2*h2+18
    dam=lambda x,y:line(sk(arc(x,y+36,27,25,-60,300)+[(x+25,y+10),(x-36,y-30)]),d2)
    T=affinity.translate
    o['uni064E']=fat(0);o['uni0650']=fat(0);o['uni064F']=dam(0,14);o['uni0652']=line(sk(arc(0,34,38,38,0,360)),d2);o['uni0651']=line(sk([(-66,48),(-66,0),(66,0),(66,62)]),d2).union(line(sk([(0,0),(0,38)]),d2))
    o['uni064B']=[fat(0),fat(g2)];o['uni064D']=[fat(0),fat(-g2)];o['uni064C']=[dam(-46,14),dam(54,14)];o['uni0670']=L((0,-6),(0,96))
    d3=min(M.h2,3+M.S*.115)      # small signs above letters: a finer pen so their eyes stay open
    o['_tah']=line(sk([(-34,0),(-34,128)]),d3).union(line(sk([(-66,0),(18,0)]),d3)).union(line(sk(arc(18,33,47,33,-90,180)),d3))
    o['_wasla']=line(sk(arc(24,34,42,32,-90,270)+[(-30,2),(-68,34)]),d3)
    o['_hook']=line(sk(bz((34,0),(34,-74),(-18,-100),(-78,-86))),hw)
    o['uni0615']=o['_tah'];o['uni0653']=o['_madda'];o['uni0654']=o['_hamza'];o['uni0655']=o['_hamza'];o['uni0656']=o['uni0670']
    o['uni0658']=[line(sk(bz((-52,44),(-40,-8),(40,-8),(52,44))),d3),D(0,52+d3*.5,d3+4)]
    o['uni06DB']=o['_dot3.s']
    return o
def ardig(M):
    h=M.H;o={};AD={1:(180,[bz((74,637),(96,440),(100,240),(96,63))]),2:(400,[bz((70,637),(92,440),(96,240),(92,63)),bz((78,560),(100,400),(330,380),(330,637))]),3:(520,[bz((70,637),(92,440),(96,240),(92,63)),bz((78,560),(90,410),(262,400),(262,637)),bz((262,600),(270,410),(452,400),(452,637))]),
     4:(420,[a(230,500,152,137,58,270)+[(300,363)],[(300,363),(230,363)]+a(230,212,160,149,90,300)[1:]]),5:(470,[a(235,330,172,200,0,360)]),6:(400,[[(63,637),(318,637)],bz((318,637),(336,440),(338,240),(330,63))]),
     7:(470,[bz((58,637),(110,430),(180,220),(235,63))+bz((235,63),(290,220),(360,430),(412,637))[1:]]),8:(470,[bz((58,63),(110,270),(180,480),(235,637))+bz((235,637),(290,480),(360,270),(412,63))[1:]]),9:(420,[a(200,490,137,147,0,360),bz((337,490),(344,330),(344,190),(338,63))])}
    AD['p4']=(440,[bz((80,637),(98,440),(100,240),(96,63)),a(300,522,104,115,62,270)+[(372,407)],[(99,407),(300,407)]])
    AD['p5']=(500,[bz((250,637),(150,520),(63,340),(63,205))+bz((63,205),(63,60),(214,20),(250,178))[1:]+bz((250,178),(286,20),(437,60),(437,205))[1:]+bz((437,205),(437,340),(350,520),(250,637))[1:]])
    AD['p6']=(420,[a(232,492,152,145,52,270)+[(352,347)]+bz((352,347),(230,310),(128,210),(100,63))[1:]])
    for d,(w,ks) in AD.items():
        f=lambda p:(p[0]*M.kx,h+(p[1]-63)*(700-2*h)/574);o[d]=ink([sk([f(p) for p in z]) for z in ks],h,M.R*.8,1)
    o[0]=D(0,300,M.dot+10);return o
