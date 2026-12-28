import sys,os,math,pickle,itertools,time,unicodedata as ud
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from multiprocessing import Pool
import shapes as Q,small as SM,extra as X,track as K,fair
from shapes import SL,lerp
lerp5=lambda M:min(Q.ACC(M),50)
from shapely import affinity
from shapely.ops import unary_union
from shapely.geometry import Polygon
OPS=(96,17);WDS=(100,75,150);WTS=(400,100,900)
LOC=[(w,d,z) for z in OPS for d in WDS for w in WTS]
MS=[Q.M(*l) for l in LOC];NM=len(MS);UPM=2000;U=UPM/1000
LOC=[(w,50 if d==75 else d,z) for w,d,z in LOC]      # the narrowest drawing is named 50 on the width axis
from fontTools.agl import UV2AGL
un=lambda c:UV2AGL.get(ord(c),'uni%04X'%ord(c))
aslist=lambda g:g if isinstance(g,list) else [g]
trans=lambda g,x,y=0:[affinity.translate(q,x,y) for q in aslist(g)]
# ---------------------------------------------------------------- outlines per master, unspaced
CAPS='ABCDEFGHIJKLMNOPQRSTUVWXYZ';DIG='0123456789';LOW='abcdefghijklmnopqrstuvwxyz';LOX='ıȷßæœøđłħ'
AB={'beh':'simf','noon':'sf','yeh':'sf','jeem':'simf','dal':'sf','reh':'sf','seen':'simf','sad':'simf','tah':'simf','ain':'simf','feh':'simf','qaf':'sf','kaf':'simf','lam':'simf','meem':'sf','heh':'simf','waw':'sf','alef':'sf','lamalef':'sf','hamza':'s','hehd':'sf','yehb':'sf'}
TAIL=['noon','beh','feh','qaf','yeh','seen','sad','lam','kaf'];KASH=['beh','lam','seen','feh','ain','jeem','sad','tah','kaf','heh'];KN=(2,3,4,5)
def special(c,M):
    if c in 'ĐŁØĦ':
        b=Q.lat({'Đ':'D','Ł':'L','Ø':'O','Ħ':'H'}[c],M);h=Q.ACC(M);W=Q.N[{'Đ':'D','Ł':'L','Ø':'O','Ħ':'H'}[c]][0]*M.wd
        k={'Đ':[(-.1*W,350),(.42*W,350)],'Ł':[(-.12*W,235),(.46*W,395)],'Ø':[(.06*W,-26),(.94*W,726)],'Ħ':[(-.1*W,548),(1.0*W,548)]}[c]
        return unary_union([b,Q.line(Q.sk(k),h*.85 if c in 'ØĦ' else h)])
    if c in 'ÆŒẞ':
        a,bz,on=Q.a,Q.bz,Q.on
        if c=='Æ':
            L=bz((55,63),(150,230),(260,460),(330,637));sp=bz((408,637),(396,440),(380,240),(372,63));W=720;ss=[L,[(330,637),(655,637)],sp,[(on(sp,362),362),(610,362)],[(372,63),(655,63)],[(on(L,222),222),(on(sp,222),222)]]
        elif c=='Œ':
            sp=bz((392,637),(380,440),(364,240),(356,63));W=720;ss=[a(270,350,207,287,90,270),[(270,637),(655,637)],[(270,63),(655,63)],sp,[(on(sp,362),362),(610,362)]]
        else:
            W=520;ss=[bz((63,63),(66,300),(74,420),(78,470))+a(232,480,154,157,180,0)[1:]+bz((386,480),(380,430),(320,405),(262,390))[1:]+bz((262,390),(390,372),(457,310),(457,220))[1:]+bz((457,220),(457,110),(340,63),(232,72))[1:]]
        h=M.h*(1-.14*max(0,M.loc[0]-400)/500);W2=W*M.wd;f=lambda k:Q.sk([(h+(x-63)*(W2-2*h)/(W-126),h*M.cl+(y-63)*(700-2*h*M.cl)/574) for x,y in k])
        return Q.ink([f(k) for k in ss],h,M.RC*.3,M.cl)
    if c in '©®™':
        if c=='™':
            z=lambda ch,x:affinity.translate(affinity.scale(Q.lat(ch,M,min(M.h*1.35,72)),.4,.4,origin=(0,0)),x+SL*420,420);w=max(p[0] for q in Q.gs(Q.lat('T',M,min(M.h*1.35,72))) for p in q.exterior.coords)*.4;return [z('T',0),z('M',w-10)]
        h=Q.ACC(M);R=Q.line(Q.sk(Q.a(350,350,310-h,310-h,0,360)),h*.75);L=affinity.scale(Q.lat('C' if c=='©' else 'R',M,min(M.h*1.25,66)),.46,.46,origin=(0,0));b=L.bounds
        return [R,affinity.translate(L,350+SL*350-(b[0]+b[2])/2,350-(b[1]+b[3])/2)]
def outlines(i):
    M=MS[i];o={}
    for c in CAPS+DIG:o[un(c)]=(Q.lat(c,M),'L')
    for c in Q.SYM:
        if c in 'ʼ·°':continue
        o[un(c)]=(Q.sym(c,M),'P')
    for c,g in Q.punct(M).items():o[un(c)]=(g,'P')
    for c in 'ĐŁØĦÆŒẞ':o[un(c)]=(special(c,M),'L')
    o['Thorn']=(Q.lat('Þ',M),'L')
    for c in LOW+LOX:o[un(c)]=(SM.low(c,M),'L')
    o['thorn']=(SM.low('þ',M),'L');o['eth']=(SM.low('ð',M),'L')
    o['acc.caronalt']=(Q.line(Q.sk([(0,0),(-10,-min(104,60+Q.ACC(M)))]),Q.ACC(M)),'C')
    for c,q in(('ª','A'),('º','O')):
        g=Q.lat(q,M,min(M.h*1.35,72));g=affinity.scale(g,.48,.48,origin=(0,0));o[un(c)]=(affinity.translate(g,SL*364,364),'P')
    for c in '©®™':o[un(c)]=(special(c,M),'P')
    for n,g in Q.accents(M).items():o['acc.'+n]=(g,'C')
    for n,fs in AB.items():
        for f in fs:o[f'{n}.{f}']=(Q.arb(n,f,M),'A')
    for n in TAIL:
        for f in 'sf':o[f'{n}.{f}.salt']=(Q.arb(n,f,M,'tail'),'A')
    for n in KASH:
        for f in 'im':
            for k in KN:o[f'{n}.{f}.k{k}']=(Q.arb(n,f,M,k),'A')
    for f in 'im':o[f'beh.{f}.w']=(Q.arb('beh',f,M,'w'),'A')
    for n,g in Q.small(M).items():o[n]=(g,'M' if n.startswith('uni') else 'C')
    for d,g in Q.ardig(M).items():o['uni%04X'%(0x660+d) if isinstance(d,int) else 'uni06F'+d[1]]=(g,'P')
    pc=Q.punct(M);fl=lambda g:[affinity.scale(q,-1,1,origin=(0,0)) for q in aslist(g)]
    o['uni061F']=([affinity.affine_transform(q,[1,2*SL,0,1,0,0]) for q in fl(pc['?'])],'P')
    com=Q.line(Q.sk([(0,M.dot),(14,M.dot+118)]),M.h*.94);o['uni060C']=(com,'P');o['uni061B']=([affinity.translate(com,0,2*M.dot+40),Q.D(4,M.dot,M.dot)],'P')
    h=Q.ACC(M);r=min(M.dot,58);o['uni066A']=([Q.line(Q.sk([(60,60),(400,640)]),h),Q.D(140,540,r),Q.D(320,160,r)],'P')
    o['uni0609']=([Q.line(Q.sk([(60,60),(400,640)]),h),Q.D(140,540,r),Q.D(300,150,r),Q.D(300+2*r+30,150,r)],'P')
    o['uni060D']=(Q.line(Q.sk(Q.bz((0,40),(60,190),(130,330),(250,430))),M.h*.94),'P');o['uni06D4']=(Q.line(Q.sk([(0,M.h),(150*M.xs+M.h*.6,M.h)]),M.h),'P')
    sr=lerp5(M);o['uni066D']=(Q.ink([Q.sk([(0,350),(150*math.cos(math.radians(90+72*i)),350+150*math.sin(math.radians(90+72*i)))]) for i in range(5)],sr,6),'P')
    for u,sx in((0xFD3E,1),(0xFD3F,-1)):
        q=lambda k:Q.sk([(sx*x,y) for x,y in k])
        o['uni%04X'%u]=([Q.line(q(Q.bz((120,730),(-10,560),(-10,140),(120,-30))),ha:=min(h,40)),Q.line(q(Q.bz((120+2*ha+44,560),(60+2*ha+40,440),(60+2*ha+40,260),(120+2*ha+44,140))),ha*.8),Q.D(sx*(150+3*ha+60),350,ha+8)],'P')
    dc=lerp(M.loc[0],[(100,11),(400,17),(900,24)]);o['uni25CC']=([Q.D(178*math.cos(math.radians(30*i)),235+178*math.sin(math.radians(30*i)),dc) for i in range(12)],'P')
    # tatweel
    y=M.H*M.ca;W=100*M.kx;g=affinity.scale(Q.line([(-300,y/M.ca),(W+300,y/M.ca)],M.H),1,M.ca,origin=(0,0));o['uni0640']=((g.intersection(Polygon([(-7+SL*-99,-99),(W+7+SL*-99,-99),(W+7+SL*400,400),(-7+SL*400,400)])),W),'A')
    g=affinity.scale(Q.line(Q.sk([(0,0),(258*M.kx,175)]),M.hw),1,1);o['_gaf']=(g,'C')
    o.update(X.forms(M,special))
    return o
key=lambda r:(r[0],0 if not r[0] else round(r[1][:,1].mean()/90),r[1][:,0].mean())
def solve1(job):
    n,G,H=job;R=[sorted(K.rings(aslist(g)),key=key) for g in G]
    if n.startswith('_dot') or n in('dieresis',):R=[sorted(r,key=lambda q:(round(q[1][:,1].mean()/30),q[1][:,0].mean())) for r in R]
    if n=='zero.slash':R=[sorted(r,key=lambda q:(q[0],-np.ptp(q[1][:,0]) if not q[0] else q[1][:,1].mean())) for r in R]
    if n in('copyright','registered'):R=[sorted(r,key=lambda q:(q[0],-np.ptp(q[1][:,0]))) for r in R]
    if len({len(r) for r in R})>1 or len({tuple(q[0] for q in r) for r in R})>1:return n,None,[len(r) for r in R]
    out=[[] for _ in G];w=0
    for i in range(len(R[0])):
        o,e=fair.solve([r[i][1] for r in R],H);w=max(w,e)
        for k in range(len(G)):out[k].append(o[k])
    return n,out,w
if __name__=='__main__':
    t=time.time()
    with Pool(2) as p:
        O=p.map(outlines,range(NM));print('outlines',len(O[0]),round(time.time()-t))
        jobs=[(n,[o[n][0][0] if o[n][1]=='A' else o[n][0] for o in O],[M.hw if n in('_hamza','_madda','_gaf','_hook','uni0653','uni0654','uni0655') else M.h2 if n in('_tah','_wasla') or n.startswith('uni06') and len(n)==7 and O[0][n][1]=='M' else M.r if n.startswith('_dot') else Q.ACC(M) if n.startswith('acc') or n=='_frac' else M.H if O[0][n][1]=='A' else M.h*(.84 if n[:3]=='num' else .93 if n.endswith('.sc') else 1) for M in MS]) for n in O[0]]
        S={};bad=[];w=[]
        for n,o,e in p.imap_unordered(solve1,jobs,chunksize=4):
            if o is None:bad.append((n,e));continue
            S[n]=o;w.append((round(float(e),1),n))
    print('solved',len(S),round(time.time()-t),'BAD',len(bad))
    for b in bad:print('  ',b)
    print('worst',sorted(w)[-25:])
    pickle.dump((O,S),open('mdo.pkl','wb'))
