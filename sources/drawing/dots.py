# The DO pair: wherever two dots stand side by side, a D and an O that meet at one point.
# Drawn from the round dots, so size and place are the same in every weight and width.
DOM={'_dot2':'_do2','_dot3':'_do3','_dot3b':'_do3b','_dot3.s':'_do3.s'}
def dring(cx,cy,r,c=.05):
    """D: straight side on the left, leaning like the letters, half a circle on the right"""
    a=math.radians(45);q=r/math.cos(a/2);P=lambda t,s:(cx+s*math.sin(t),cy+s*math.cos(t))
    arc=[(cx,cy+r)]+[P(a*(i+.5),q) for i in range(4)]+[(cx,cy-r)]
    bl=(cx-r-SL*r,cy-r);tl=(cx-r+SL*r,cy+r);e=c*r;L=math.hypot(SL,1);ux,uy=SL/L*e,e/L
    T=[arc,[arc[-1],(bl[0]+e,bl[1])],[(bl[0]+e,bl[1]),bl,(bl[0]+ux,bl[1]+uy)],[(bl[0]+ux,bl[1]+uy),(tl[0]-ux,tl[1]-uy)],[(tl[0]-ux,tl[1]-uy),tl,(tl[0]+e,tl[1])],[(tl[0]+e,tl[1]),arc[0]]]
    return [[np.array(p,float) for p in s] for s in T]
def flatr(rg):
    o=[]
    for s in rg:
        on=s[0];of=s[1:-1]
        if not of:o.append(tuple(on));continue
        for i,c in enumerate(of):
            e=s[-1] if i==len(of)-1 else (np.array(c)+of[i+1])/2
            for t in np.linspace(0,1,6)[:-1]:o.append(tuple((1-t)**2*np.array(on)+2*t*(1-t)*np.array(c)+t*t*np.array(e)))
            on=e
    return Polygon(o)
for n,m in DOM.items():
    S[m]=[];z_,up_=(1.,.12) if n=='_dot3.s' else (1.08,.24)     # inside the bowl of jeem there is less room
    for k in range(NM):
        B=[]
        for rg in S[n][k]:
            q=flatr(rg);x0,y0,x1,y1=q.bounds;B.append(((x0+x1)/2,(y0+y1)/2,(y1-y0)/2,rg))
        if k==0:
            pr=min(((i,j) for i in range(len(B)) for j in range(i+1,len(B))),key=lambda t:abs(B[t[0]][1]-B[t[1]][1]));pr=tuple(sorted(pr,key=lambda i:B[i][0]));rest=[i for i in range(len(B)) if i not in pr]
        a,b=B[pr[0]],B[pr[1]];r=a[2]*z_;mx,my=(a[0]+b[0])/2,(a[1]+b[1])/2;ov=.03*r
        R=[dring(mx-r+ov,my,r),[[(np.array(p)-(b[0],b[1]))*z_+(mx+r-ov,my) for p in s] for s in b[3]]]+[[[np.array(p)+(SL*z*up_*r,z*up_*r) for p in s] for s in B[i][3]] for i in rest for z in[1 if B[i][1]>my else -1]]
        S[m].append(R);O[k][m]=([flatr(x) for x in R],O[k][n][1])
    names.append(m)
