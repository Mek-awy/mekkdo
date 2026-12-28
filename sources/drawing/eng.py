import math
from shapely.geometry import LineString,Polygon,MultiPolygon,Point
from shapely.ops import unary_union
from shapely import affinity
ST=112; RC=66; SK=0.2
def arc(cx,cy,rx,ry,a0,a1,n=28):
    return [(cx+rx*math.cos(math.radians(a0+(a1-a0)*i/n)),cy+ry*math.sin(math.radians(a0+(a1-a0)*i/n))) for i in range(n+1)]
def melt(g,rc=RC,ro=None):
    g=g.buffer(rc,24).buffer(-rc,24)
    ro=ro or ST*0.42
    return g.buffer(-ro,24).buffer(ro,24)
def draw(strokes,st=ST,dots=(),rc=RC,skew=SK,keep=None):
    g=unary_union([LineString(s).buffer(st/2,24) if len(s)>1 else Point(s[0]).buffer(st/2,24) for s in strokes])
    g=melt(g,rc,st*.42)
    for d in dots: g=g.union(Point(d[0],d[1]).buffer(d[2] if len(d)>2 else 66,24))
    return affinity.affine_transform(g,[1,skew,0,1,0,0]) if skew else g
