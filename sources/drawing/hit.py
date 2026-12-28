"""type pairs of Arabic letters at the corners and look for parts that touch when they should not"""
import uharfbuzz as hb,numpy as np,itertools
from fontTools.ttLib import TTFont
from shapely import affinity
from shapely.ops import unary_union
import audit as A
from fontTools.varLib.instancer import instantiateVariableFont as iv
F='../../fonts/variable/Mekkdo[opsz,wdth,wght].ttf';L='بتثنيجخسشصضطظعغفقكلمه';LB=L+'ادروةى';bad={}
for loc in[(100,100,96),(400,100,96),(700,100,96),(900,100,96),(900,50,96),(400,50,96),(900,150,96)]:
    f=iv(TTFont(F),dict(wght=loc[0],wdth=loc[1],opsz=loc[2]));f.save('/tmp/i.ttf');f=TTFont('/tmp/i.ttf');gt=f['glyf'];gs=f.getGlyphSet();o=f.getGlyphOrder();hf=hb.Font(hb.Face(hb.Blob.from_file_path('/tmp/i.ttf')));C={}
    def parts(n):
        if n not in C:
            g=gt[n];C[n]=[(c.glyphName,affinity.translate(A.shape(gs,c.glyphName),c.x/2,c.y/2)) for c in g.components] if g.isComposite() else [(n,A.shape(gs,n))]
        return C[n]
    c=[];mn={}
    for a,b in itertools.product(L,LB):
        for t in('م'+a+b+'م',a+b,'ا'+a+b):
            bf=hb.Buffer();bf.add_str(t);bf.guess_segment_properties();hb.shape(hf,bf);X=0;P=[]
            for i,p in zip(bf.glyph_infos,bf.glyph_positions):
                for nm,g in parts(o[i.codepoint]):P.append((i.cluster,nm,affinity.translate(g,(X+p.x_offset)/2,p.y_offset/2)))
                X+=p.x_advance
            d=[q for q in P if q[1].startswith('_')];bd=[q for q in P if not q[1].startswith('_')]
            for i,q in enumerate(d):
                for r in d[i+1:]:
                    e=q[2].distance(r[2])
                    if e<6:c.append((round(e),t,'dot-dot'))
                for r in bd:
                    e=q[2].distance(r[2])
                    if e<9:c.append((round(e),t,q[1]+' on '+r[1]))
    k={}
    for e,t,w in c:k.setdefault(w,[]).append((e,t))
    print(loc,len(c),{w:(len(v),min(v)) for w,v in sorted(k.items(),key=lambda z:-len(z[1]))[:9]})
