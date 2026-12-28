"""Room between neighbours: shape every pair of the built font, measure the real white between the two shapes
and write down how much each pair needs to stay clear of its neighbour.  python clear.py FONT OUT.json [EARLIER.json]"""
import sys,json,io,unicodedata as ud
import uharfbuzz as hb,shapely
from multiprocessing import Pool
from fontTools.ttLib import TTFont
from fontTools.varLib.instancer import instantiateVariableFont as inst
from fontTools.pens.recordingPen import DecomposingRecordingPen
from shapely import affinity
from shapely.geometry import Polygon
from shapely.ops import unary_union
from shapes import M
P=sys.argv[1]
KL=[0,1,2,3,5,6,8,9]
LOC=[(w,d,z) for z in(96,17) for d in(100,50,150) for w in(400,100,900)]
def ring(pts):
    """on-curve polygon of a quadratic contour"""
    return pts
def flat(gs,n,st=6):
    pen=DecomposingRecordingPen(gs);gs[n].draw(pen);out=[];cur=[]
    for op,a in pen.value:
        if op=='moveTo':cur=[a[0]]
        elif op=='lineTo':cur.append(a[0])
        elif op=='qCurveTo':
            q=list(a);p0=cur[-1] if cur else None
            if q[-1] is None:
                q=q[:-1];s=((q[0][0]+q[-1][0])/2,(q[0][1]+q[-1][1])/2);cur=[s];p0=s;q=q+[s]
            for i in range(len(q)-1):
                c=q[i];e=q[i+1] if i==len(q)-2 else((q[i][0]+q[i+1][0])/2,(q[i][1]+q[i+1][1])/2)
                for k in range(1,st+1):t=k/st;cur.append(((1-t)**2*p0[0]+2*t*(1-t)*c[0]+t*t*e[0],(1-t)**2*p0[1]+2*t*(1-t)*c[1]+t*t*e[1]))
                p0=e
        elif op in('closePath','endPath'):
            if len(cur)>2:out.append(Polygon(cur).buffer(0))
            cur=[]
    return unary_union(out)           # openings are filled in: only the outside counts here
COM='"\'()[]!?.,:;-–—“”‘’«»%/…*'
LAT='ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz';DIG='0123456789';PUN='"\'()[]{}/\\|*?!.,:;-–—“”‘’‚„‹›«»&@#%$€£¥§•·…¿¡_+=<>~^°©®™'
JO='بتثجحخسشصضطظعغفقكلمنهيئپچڤگکیݣ';NJ='ءآأؤإاةدذرزوىٱڈڑژےۓ';APU='؟،؛.:!()«»[]-–—٪*"…٠١٢٣٤٥٦٧٨٩0123456789'
def texts(cm):
    ACC=[chr(c) for c in cm if 0xBF<c<0x250 or 0x1E00<c<0x2000];ACC=[c for c in ACC if ud.category(c)[0]=='L'];pun=[c for c in PUN if ord(c) in cm];T=[]
    A=list(LAT)+ACC
    plain=set(LAT)
    T+=[(a+b,None) for a in A for b in A if not(a in plain and b in plain)]+[(a+b,None) for a in A for b in pun+list(DIG)]+[(a+b,None) for a in pun+list(DIG) for b in A]+[(a+b,None) for a in DIG+COM for b in DIG+COM]
    low=[c for c in A if c.islower()];T+=[(a+b,'smcp') for a in low+pun for b in low]+[(a+b,'smcp') for a in low for b in pun]
    for f,s in(('ss02','69'),('ss03','4'),('ss04','EÉ'),('ss05','aáà'),('ss06','IÍİ'),('onum','0123456789')):
        T+=[(a+b,f) for a in s for b in list(LAT)+pun+list(DIG)]+[(a+b,f) for b in s for a in list(LAT)+pun+list(DIG)]
    ok=lambda s:''.join(c for c in s if ord(c) in cm);jo,nj,ap=map(ok,(JO,NJ,APU))
    E=[a for a in nj]+['ب'+a for a in nj if a not in 'ء'];S=[b for b in jo+nj]+[b+'ب' for b in jo]
    T+=[(a+b,x) for a in E for b in S for x in(None,'ss07')]
    F=E+[b for b in jo]+['ب'+b for b in jo];T+=[(a+p,None) for a in F for p in ap]+[(p+b,None) for p in ap for b in S]+[(a+b,None) for a in ap for b in ap]
    return list(dict.fromkeys(T))
def shaper(P,l):
    w,d,z=l;f=inst(TTFont(P),dict(wght=w,wdth=d,opsz=z));b=io.BytesIO();f.save(b);gs=f.getGlyphSet();H=hb.Font(hb.Face(b.getvalue()));C={}
    def g(n):
        if n not in C:C[n]=flat(gs,n)
        return C[n]
    def sh(t,ft):
        q=hb.Buffer();q.add_str(t);q.guess_segment_properties();hb.shape(H,q,{ft:True} if ft else {});x=0;r=[]
        for i,s in zip(q.glyph_infos,q.glyph_positions):r.append((H.glyph_to_string(i.codepoint),x+s.x_offset,s.y_offset,i.cluster));x+=s.x_advance
        return r
    return f,g,sh
def need(l):
    """pair -> white between the two glyphs that meet"""
    f,g,sh=shaper(P,l);cm=f.getBestCmap();out={};m=M(l[0],75 if l[1]==50 else l[1],l[2]);T=m.T*2
    for t,ft in texts(cm):
        r=sh(t,ft)
        rtl=0x590<ord(t[0])<0x780 or 0x590<ord(t[-1])<0x780
        if rtl:
            c=len(t)
            # the two glyphs either side of the break: the last letter that does not join and what follows
            r=sorted(r,key=lambda q:q[3]);k=None
            for i in range(1,len(r)):
                a=t[r[i-1][3]];
                if a in NJ or a in APU or t[r[i][3]] in APU or t[r[i][3]]=='ء':k=i;break
            if k is None:continue
            A,B=r[k-1],r[k]
            if A[0].split('.')[1:2] and A[0].split('.')[1] in('init','medi'):continue
        else:
            if len(r)<2:continue
            A,B=r[0],r[-1]
        key=(A[0]+' '+B[0]+(' R' if rtl else ''))
        if key in out:continue
        a,b=g(A[0]),g(B[0])
        if a.is_empty or b.is_empty:continue
        ab,bb=a.bounds,b.bounds
        if max(bb[0]+B[1]-ab[2]-A[1],ab[0]+A[1]-bb[2]-B[1])>T*.6:continue
        u=affinity.translate(b,B[1]-A[1],B[2]-A[2]);lim=max(10,T*.28)
        d=a.distance(u)
        if d>=lim-.6:continue
        s=-1 if rtl else 1;e=0
        for _ in range(60):
            e+=max(2,(lim-d)*.8);d=a.distance(affinity.translate(u,s*e,0))
            if d>=lim-.5:break
        if e>=6:out[key]=round(min(e,200 if B[0] in('j','uni0237') and 'ogonek' in A[0] else 260))
    return l,out
if __name__=='__main__':
    with Pool(2) as p:R=dict(p.map(need,[LOC[k] for k in KL],chunksize=1))
    old=json.load(open(sys.argv[3])) if len(sys.argv)>3 else {}
    keys=dict.fromkeys(list(old)+[k for v in R.values() for k in v]);out={}
    for k in keys:
        v=[old.get(k,[0]*len(KL))[i]+R[LOC[q]].get(k,0) for i,q in enumerate(KL)]
        if max(v)>=3:out[k]=v
    json.dump(out,open(sys.argv[2],'w'),ensure_ascii=False);new=sum(any(R[LOC[q]].get(k,0)>2 for q in KL) for k in keys);print('pairs',len(out),'still short now',new,'largest',sorted(((max(v),k) for k,v in out.items()),reverse=True)[:25])
