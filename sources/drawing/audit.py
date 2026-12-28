import sys,os;sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np,math
from fontTools.ttLib import TTFont
from fontTools.varLib.instancer import instantiateVariableFont as iv
from fontTools.pens.basePen import BasePen
from fontTools.pens.pointPen import SegmentToPointPen
from shapely.geometry import Polygon,LineString,box
from shapely.ops import unary_union
from shapely import affinity
import shapes as Q
F='../../fonts/variable/Mekkdo[opsz,wdth,wght].ttf'
class P(BasePen):
    def __init__(s,g):super().__init__(g);s.c=[]
    def _moveTo(s,p):s.c.append([p])
    def _lineTo(s,p):s.c[-1].append(p)
    def _curveToOne(s,a,b,d):
        q=s.c[-1][-1]
        for i in range(1,9):
            t=i/8;s.c[-1].append(tuple((1-t)**3*q[j]+3*(1-t)**2*t*a[j]+3*(1-t)*t*t*b[j]+t**3*d[j] for j in(0,1)))
def shape(gs,n):
    p=P(gs);gs[n].draw(p);o=[];h=[]
    for c in p.c:
        q=Polygon(c);a=sum(x0*y1-x1*y0 for (x0,y0),(x1,y1) in zip(c,c[1:]+c[:1]))
        (o if a<0 else h).append(q.buffer(0))
    return affinity.scale(unary_union(o).difference(unary_union(h)) if h else unary_union(o),.5,.5,origin=(0,0))
def run(g,y):
    i=g.intersection(LineString([(-900,y),(4000,y)]));return [(s.bounds[0],s.bounds[2]) for s in(i.geoms if hasattr(i,'geoms') else [i]) if s.length>1]
def col(g,x):
    i=g.intersection(LineString([(x-140,-700),(x+220,1100)]));return [(s.bounds[1],s.bounds[3]) for s in(i.geoms if hasattr(i,'geoms') else [i]) if s.length>1]
if __name__=='__main__':
    print('--- drawing accuracy between the masters (mean distance from the true drawing, units of 1000)')
    for loc in[(250,100,96),(650,100,96),(780,88,96),(550,125,60),(900,100,50),(150,150,17)]:
        f=iv(TTFont(F),dict(wght=loc[0],wdth=loc[1],opsz=loc[2]));gs=f.getGlyphSet();M=Q.M(*loc);w=[]
        for c in 'ABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789':
            n=c if c.isalpha() else ['zero','one','two','three','four','five','six','seven','eight','nine'][int(c)]
            g=shape(gs,n);tr=Q.lat(c,M);tr=affinity.translate(tr,g.bounds[0]-tr.bounds[0],0);w.append((g.symmetric_difference(tr).area/tr.length,c))
        for n,ff in[(a,b) for a in('beh','jeem','seen','sad','ain','feh','kaf','heh','meem','waw','yeh') for b in'sf' ]+[('beh','m'),('ain','m'),('heh','m')]:
            tr=Q.arb(n,ff,M)[0];g=shape(gs,f'{n}.{ff}');w.append((g.symmetric_difference(tr).area/tr.length,f'{n}.{ff}'))
        w.sort();print(loc,'mean %.2f'%np.mean([x for x,_ in w]),'worst',[(round(x,2),n) for x,n in w[-4:]])
    print('--- anatomy')
    for loc in[(100,100,96),(400,100,96),(700,100,96),(900,100,96),(900,50,96),(900,150,96),(400,100,17)]:
        f=iv(TTFont(F),dict(wght=loc[0],wdth=loc[1],opsz=loc[2]));gs=f.getGlyphSet();hm=f['hmtx']
        H,Og,A,B_,E=[shape(gs,n) for n in('H','O','uni0627','beh.m','E')]
        st=run(H,200)[0];st=(st[1]-st[0])*math.cos(math.atan(.2));x=(H.bounds[0]+H.bounds[2])/2;br=[q for q in col(H,x-70)][0];al=run(A,350)[0];al=(al[1]-al[0])*math.cos(math.atan(.2));bl=col(B_,1)[0]
        hh=run(H,350);print(loc,'H stem %.0f bar %.0f (%.2f) | alef %.0f base %.0f (%.2f) | ar/lat %.2f | O over %+.0f %+.0f | cap %.0f alef %.0f | bar centre %.0f%% | base y %.0f..%.0f | H adv %d'%(st,br[1]-br[0],(br[1]-br[0])/st,al,bl[1]-bl[0],(bl[1]-bl[0])/al,al/st,Og.bounds[3]-700,Og.bounds[1],H.bounds[3],A.bounds[3],(br[0]+br[1])/14,bl[0],bl[1],hm['H'][0]/2))
        ref=None;bad=[]
        for n in f.getGlyphOrder():
            p=n.split('.')
            if len(p)>=2 and p[1] in('i','m','f') and p[0] in('beh','jeem','dal','reh','seen','sad','tah','ain','feh','qaf','kaf','lam','meem','heh','waw','alef','yeh','noon','lamalef'):
                g=shape(gs,n);W=hm[n][0]/2
                for sd,x in(('L',0),('R',W)):
                    if (sd=='L' and p[1]=='f') or (sd=='R' and p[1]=='i'):continue
                    c=[q for q in col(g,x) if q[0]<bl[1]]
                    if not c or abs(c[0][0]-bl[0])>1.6 or abs(c[0][1]-bl[1])>1.6:bad.append((n,sd,[(round(a),round(b)) for a,b in c][:1]))
        print('     joints that miss:',len(bad),bad[:6])
