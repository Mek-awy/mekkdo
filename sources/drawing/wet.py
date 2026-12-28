# ---- Liquid: place the pairs, grow the bridges (see liquid.py)
from fontTools.varLib.models import VariationModel
import json
def shape_(k,n):return unary_union([Polygon(q.exterior) for q in bx(k,n)]).simplify(.35)
WL=list(CAPS)+list(LOW)+list(ALT.values());WD=[un(d) for d in DIG]
nrm=lambda l:{'w':(l[0]-400)/(500 if l[0]>400 else 300),'d':(l[1]-100)/50,'z':(l[2]-96)/79};vm=VariationModel([nrm(LOC[k]) for k in KL],axisOrder=['w','d','z'])
CLR=HERE+f'/clear{FACE}.json';CLR=json.load(open(CLR)) if os.path.exists(CLR) and not os.environ.get('NOCLEAR') else {}
def kerned(a,b):
    v=KV.get((a,b));c=CLR.get(f'{a} {b}')          # the usual kerning plus the room clear.py asked for
    if v is None and c is None:return [0.]*NM
    v=[x+y/U for x,y in zip(v or [0.]*len(KL),c or [0]*len(KL))]
    v=[round(x*U)/U for x in v];return [v[KL.index(k)] if k in KL else vm.interpolateFromMasters(nrm(LOC[k]),v) for k in range(NM)]
GEO=[]
for k,M in enumerate(MS):
    g={n:affinity.translate(shape_(k,n),DX[k].get(n,0)-SL*350,0) for n in WL+WD};w=M.loc[0];q=M.xs**.35
    GEO.append(dict(g=g,s={n:LQ.sides(x) for n,x in g.items()},st=2*M.h,G=lerp(w,[(100,50),(400,42),(900,50)])*q*(1+.15*M.op),nk=lerp(w,[(100,30),(400,86),(900,150)])*q,cap=lerp(w,[(100,40),(400,64),(900,112)])*q,far=lerp(w,[(100,130),(400,110),(900,90)])*q))
WJ=[(a,b,[ADV[k][a]-PADR[k][a]-PADL[k][b]+kv for k,kv in enumerate(kerned(a,b))]) for a in WL+WD for b in WL+WD]
WC=HERE+'/wet.pkl'
REDO=set(filter(None,os.environ.get('REDO','').split(',')))      # letters that were redrawn: only their pairs are solved again
if not os.path.exists(WC):WR=LQ.run(GEO,WJ,[0,1,2,5,8]);pickle.dump(WR,open(WC,'wb'))
else:
    WR=pickle.load(open(WC,'rb'))
    if REDO:
        got={(x[0],x[1]):x for x in WR};got.update({(x[0],x[1]):x for x in LQ.run(GEO,[j for j in WJ if j[0] in REDO or j[1] in REDO],[0,1,2,5,8])});WR=[got[j[:2]] for j in WJ];pickle.dump(WR,open(WC,'wb'))
WG,WW=LQ.share(WR,3.2,np.array([2.6 if M.loc[0]==100 else 1. for M in MS]));WEB={f'web.{i}':w for i,w in enumerate(WG)};print('rough',sorted([(round(x[4],1),x[0]+' '+x[1]) for x in WR])[-40:]);print('bridges',len(WR),len(WG),round(time.time()-t0))
def draw(pen,P):
    A=sum(P[i-1][0]*P[i][1]-P[i][0]*P[i-1][1] for i in range(len(P)));X=[(round(x*U),round(y*U)) for x,y in P];on=LQ.ONS
    for i in range(1,len(X)):
        while X[i]==X[i-1] or(i==len(X)-1 and X[i]==X[0]):X[i]=(X[i][0]+1,X[i][1])
    pen.moveTo(X[0]);pen.qCurveTo(*X[1:7]);pen.lineTo(X[7]);pen.lineTo(X[8]);pen.lineTo(X[9]);pen.qCurveTo(*X[10:16]);pen.lineTo(X[16]);pen.lineTo(X[17]);pen.closePath()
wl=[];wr=[];wp=[]
for i in WEB:
    j=int(i[4:]);aa=sorted({r_[0] for r_,q in zip(WR,WW) if q==j});gl_=list(dict.fromkeys(x for a in aa for x in[a]+[y for y in bcl.get(a,[]) if y!='zero.slash' or 1]))
    wl.append(f"lookup B{j} {{{' '.join(f'sub {x} by {x} {i};' for x in gl_)}}} B{j};")
for (a,b,d,_,_),q in zip(WR,WW):
    wr.append(f"sub @K_{a}' lookup B{q} @K_{b};")
    if max(abs(x) for x in d)>=2:wp.append(f"pos @K_{a} @K_{b} {var(d)};")
WET='\n'.join(wl)+"\nfeature ss01 {featureNames { name \"Liquid\"; }; lookup WS {lookupflag IgnoreMarks; "+'\n'.join(wr)+"} WS; lookup WP {lookupflag IgnoreMarks; "+'\n'.join(wp)+"} WP;} ss01;"
