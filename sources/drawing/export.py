# writes the editable sources: one UFO per master, a designspace and the feature file
import ufoLib2,shutil
from ufoLib2.objects import Glyph,Component
from fontTools.designspaceLib import AxisLabelDescriptor
MD=SRC+'/masters';shutil.rmtree(MD,ignore_errors=True);os.makedirs(MD)
REV={}
for u,n in cm.items():REV.setdefault(n,[]).append(u)
import zipfile
def packed(p):
    """one .ufoz file per master instead of thousands of small ones"""
    with zipfile.ZipFile(p+'z','w',zipfile.ZIP_DEFLATED,compresslevel=9) as z:
        for d,_,f in os.walk(p):
            for n in sorted(f):q=os.path.join(d,n);z.write(q,os.path.relpath(q,MD))
    shutil.rmtree(p);return p+'z'
def lim(f):
    gt=f['glyf'];q=[gt[n] for n in f.getGlyphOrder() if gt[n].numberOfContours]
    return max(g.yMax for g in q),min(g.yMin for g in q)
LM=[lim(f) for f in fonts];top=max(a for a,_ in LM);bot=min(b for _,b in LM)
def ufo(k):
    f=fonts[k];gt=f['glyf'];w,d,o=LOC[k];uf=ufoLib2.Font();I=uf.info
    I.familyName=FAM;I.styleName=f'wght{w} wdth{d} opsz{o}' if k else 'Regular';I.unitsPerEm=UPM;I.capHeight=round(700*U);I.xHeight=round(506*U);I.ascender=round(940*U);I.descender=-round(490*U);I.italicAngle=0
    I.versionMajor,I.versionMinor=int(VER.split('.')[0]),int(VER.split('.')[1]);I.copyright=f'Copyright {YEAR} The {FAM} Project Authors ({URL})'
    I.openTypeNameDesigner=DESIGNER;I.openTypeNameDesignerURL='https://mekkdo.com/';I.openTypeNameManufacturer='Mekawy';I.openTypeNameManufacturerURL='https://font.mekkdo.com/'
    I.openTypeNameLicense='This Font Software is licensed under the SIL Open Font License, Version 1.1. This license is available with a FAQ at: https://openfontlicense.org';I.openTypeNameLicenseURL='https://openfontlicense.org'
    I.openTypeNameDescription='A bilingual Arabic and Latin headline typeface with weight, width and optical size axes.'
    I.openTypeOS2VendorID='NONE';I.openTypeOS2Type=[];I.openTypeOS2Selection=[7];I.openTypeOS2TypoAscender=round(940*U);I.openTypeOS2TypoDescender=-round(490*U);I.openTypeOS2TypoLineGap=0
    I.openTypeHheaAscender=round(940*U);I.openTypeHheaDescender=-round(490*U);I.openTypeHheaLineGap=0;I.openTypeOS2WinAscent=top;I.openTypeOS2WinDescent=-bot
    I.postscriptUnderlinePosition=-240;I.postscriptUnderlineThickness=140
    for n in order:
        g=Glyph(n);g.width=f['hmtx'][n][0]
        if k==0:g.unicodes=sorted(REV.get(n,[]))
        else:g.unicodes=sorted(REV.get(n,[]))
        q=gt[n]
        if q.isComposite():
            for c in q.components:g.components.append(Component(c.glyphName,(1,0,0,1,c.x,c.y)))
        elif q.numberOfContours>0:
            g.lib['public.truetype.overlap']=True;C,E,F=q.getCoordinates(gt);s=0;pen=g.getPointPen()
            for e in E:
                P=[(C[i],F[i]&1) for i in range(s,e+1)];s=e+1
                P=[P[0]]+P[:0:-1]            # counter-clockwise outside, as design sources expect
                pen.beginPath()
                for i,(p,on) in enumerate(P):pen.addPoint(p,('line' if P[i-1][1] else 'qcurve') if on else None,smooth=bool(on and not(P[i-1][1] and P[(i+1)%len(P)][1])))
                pen.endPath()
        uf.addGlyph(g)
    uf.lib['public.glyphOrder']=order;uf.lib['com.github.googlei18n.ufo2ft.featureWriters']=[]
    marks=set(mset);uf.lib['public.openTypeCategories']={n:'mark' if n in marks else 'base' for n in order if n!='.notdef'}
    uf.lib['public.openTypeMeta']={'dlng':['ar-Arab','en-Latn'],'slng':['ar-Arab','en-Latn','fa-Arab','ur-Arab','und-Latn']}
    if k==0:uf.features.text='include(../features.fea);\n'
    p=f"{MD}/{PS}-wght{w}-wdth{d}-opsz{o}.ufo";uf.save(p,overwrite=True);return packed(p)
open(SRC+'/features.fea','w').write('\n'.join(fea)+'\n')
ds=DesignSpaceDocument();ds.elidedFallbackName='Regular'
for tag,nm,a,d,z in(('opsz','Optical Size',17,96,96),('wdth','Width',50,100,150),('wght','Weight',100,400,900)):
    ax=AxisDescriptor();ax.tag,ax.name,ax.minimum,ax.default,ax.maximum=tag,nm,a,d,z;ds.addAxis(ax)
for k in range(NM):
    s=SourceDescriptor();s.path=ufo(k);s.location={'Weight':LOC[k][0],'Width':LOC[k][1],'Optical Size':LOC[k][2]};s.name=os.path.basename(s.path)[:-5];s.familyName=FAM;s.styleName=f'wght{LOC[k][0]} wdth{LOC[k][1]} opsz{LOC[k][2]}';ds.addSource(s)
for w,wn in((100,'Thin'),(200,'ExtraLight'),(300,'Light'),(400,'Regular'),(500,'Medium'),(600,'SemiBold'),(700,'Bold'),(800,'ExtraBold'),(900,'Black')):
    i=InstanceDescriptor();i.familyName=FAM;i.styleName=wn;i.postScriptFontName=PS+'-'+wn;i.location={'Weight':w,'Width':100,'Optical Size':96};ds.addInstance(i)
ds.write(f'{SRC}/{PS}.designspace');print(len(order),'glyphs',len(cm),'characters, win',top,bot,round(time.time()-t0))
