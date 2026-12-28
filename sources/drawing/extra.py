"""The second set of drawings: small capitals, small and old-style figures, and the alternate letters behind the stylistic sets.
All of them use the pen of the main alphabet; a letter that is drawn smaller gets its stroke put back to weight."""
import math
import shapes as Q,small as SM
from shapes import bz,on,st,lerp,sk,line,b,t,m
from shapely import affinity
from shapely.ops import unary_union
a=lambda *q:Q.arc(*q,n=72)
A=Q.A
A('6alt',480,[(303,t),(93,331)]+a(238,235,175,172,146,506)[1:],k=.6,o='b')
A('9alt',480,[(177,b),(387,369)]+a(242,465,175,172,-34,326)[1:],k=.6,o='t')
A('4alt',500,bz((176,t),(152,480),(92,330),(62,222))+bz((62,222),(190,208),(320,208),(444,222))[1:],bz((352,455),(349,330),(342,190),(334,b)),k=.5)
E0=st(98,78,63)
A('Ealt',470,bz((408,t),(300,t),(200,t),(98,t)),E0,bz((on(E0,356),356),(160,348),(250,346),(346,352)),bz((63,b),(180,b),(290,b),(398,74)),k=.7)
A('Ialt',340,st(182,170,158),bz((66,t),(140,t),(220,t),(290,t)),bz((52,b),(130,b),(200,b),(272,b)),k=.7)
Q.THN.update({'6alt':.96,'9alt':.96,'Ealt':.95,'4alt':.94})
SM.A('aalt',455,bz((84,362),(112,462),(380,474),(388,300))+[(386,b)],bz((386,258),(330,260),(270,258),(222,258))+bz((222,258),(28,258),(28,b),(204,b))[1:]+bz((204,b),(300,b),(372,130),(386,210))[1:],k=.35,o='tb',th=.84)
HS=lambda M:SM.XH(M)*1.05            # small capitals stand a little above the small letters
HN=lambda M:lerp(M.loc[0],[(100,400),(400,410),(900,432)])
def mini(g,M,H,keep,wide=1.04):
    """scale to height H, then give the stroke back until it is `keep` of the full one"""
    sk0=Q.SKEL.get(id(g));h=M.h;s=(H-2*h*keep)/(700-2*h);d=h*(keep-s);g=unary_union(Q.gs(g))
    g=affinity.scale(g,s*wide,s,origin=(0,0)).buffer(d,48)
    r=M.RC*.3;n=Q.nholes(g);ar=lambda q:[Q.Polygon(i).area for p in Q.gs(q) for i in p.interiors];A0=min(ar(g),default=0)
    while r>1.5:                       # the inner corners keep their bite at the small size
        q=g.buffer(r,48).buffer(-r,48)
        if Q.nholes(q)==n and min(ar(q),default=0)>=.95*A0:g=q;break
        r*=.8
    g=affinity.translate(g,SL*d,d);return Q.mark(g,[[(x*s*wide+SL*d,y*s+d) for x,y in k] for k in sk0[1]]) if sk0 else g
SL=Q.SL
SC='ABCDEFGHIJKLMNOPQRSTUVWXYZ';NAMES={'0':'zero','1':'one','2':'two','3':'three','4':'four','5':'five','6':'six','7':'seven','8':'eight','9':'nine'}
def forms(M,special):
    o={}
    for c in SC:o[c+'.sc']=(mini(Q.lat(c,M),M,HS(M),.93),'L')
    for c,n in(('Æ','AE'),('Œ','OE'),('Ø','Oslash'),('Đ','Dcroat'),('Ł','Lslash'),('Ħ','Hbar'),('ẞ','uni1E9E')):o[n+'.sc']=(mini(special(c,M),M,HS(M),.93),'L')
    o['Thorn.sc']=(mini(Q.lat('Þ',M),M,HS(M),.93),'L');o['E.alt.sc']=(mini(Q.lat('Ealt',M),M,HS(M),.93),'L');o['I.alt.sc']=(mini(Q.lat('Ialt',M),M,HS(M),.93),'L')
    for c,n in NAMES.items():
        o['num.'+n]=(mini(Q.lat(c,M),M,HN(M),lerp(M.loc[0],[(100,1),(400,.84),(900,.72)]),1.1),'C')
        if c in '012':o[n+'.osf']=(mini(Q.lat(c,M),M,SM.XH(M)+(M.os if c!='1' else 0),.97,1.08),'L')
    for c,n in(('6alt','six.alt'),('9alt','nine.alt'),('4alt','four.alt'),('Ealt','E.alt'),('Ialt','I.alt')):o[n]=(Q.lat(c,M),'L')
    o['a.alt']=(SM.low('aalt',M),'L')
    W=480*M.wd;W=max(W,2*M.h+354*.55*M.xs);r=Q.ACC(M)*.6;x=lambda u:M.h+(u-63)*(W-2*M.h)/354
    hc=M.h*M.cl;y=lambda v:hc-M.os+(v-63)*(700+2*M.os-2*hc)/574;C,Z=math.cos(.9),math.sin(.9)
    o['zero.slash']=(unary_union([Q.lat('0',M),line(sk([(x(240-177*C),y(350-287*Z)),(x(240+177*C),y(350+287*Z))]),r)]),'L')
    ac=Q.ACC(M)*lerp(M.loc[0],[(100,1),(400,.9),(900,.8)]);o['_frac']=(line([(0,ac),(.42*(700-2*ac),700-ac)],ac),'C')
    return o
