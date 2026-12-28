def sp(*P):
    P=[P[0]]+list(P)+[P[-1]];o=[]
    for i in range(1,len(P)-2):
        p0,p1,p2,p3=P[i-1:i+3]
        for j in range(24):
            t=j/24
            o.append(tuple(.5*(2*p1[k]+(p2[k]-p0[k])*t+(2*p0[k]-5*p1[k]+4*p2[k]-p3[k])*t*t+(3*p1[k]-p0[k]-3*p2[k]+p3[k])*t**3) for k in(0,1)))
    return o+[P[-1]]

def bz(p0,c1,c2,p3,n=60):
    return [tuple((1-t)**3*p0[k]+3*(1-t)**2*t*c1[k]+3*(1-t)*t*t*c2[k]+t**3*p3[k] for k in(0,1)) for t in [i/n for i in range(n+1)]]
