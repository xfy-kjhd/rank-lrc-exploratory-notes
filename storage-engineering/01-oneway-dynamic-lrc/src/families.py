"""Arbitrary group counts. Exact generating functions, byte-field constructions."""
from storage import *
from math import comb
from collections import defaultdict
def poly(A,B):
    # marker 0,1,2,3+ for number of extra losses
    d=Counter()
    for (i,a),x in A.items():
        for (j,b),y in B.items():d[i+j,min(3,a+b)]+=x*y
    return d
def count(G,R,forced=False):
    d={(0,0):1}
    for j in range(G):
        p={(i,max(0,i-1)):comb(R,i) for i in range(R+1)}
        if j==G-1 and forced:p={(i,i-1):comb(R-2,i-2) for i in range(2,R+1)}
        d=poly(d,p)
    return d
def exact(H,R,G):
    points=transpose(H[-2:]);g=len(points)//R-G
    # Canonical direction of the reserved pair on A (works without normalization).
    def slope(x,y):
        a,b=plus(x,y);assert a or b
        return prod(b,inv(a)) if a else 256
    h=slope(*points[R*G-2:R*G])
    A=count(G,R);P=count(G,R,True);B=count(g,R)
    S=[points[i:i+R] for i in range(R*G,len(points),R)]
    directions={slope(x,y) for w in S for x,y in combinations(w,2)}
    T0=Counter();TH=Counter()
    for d in directions:
        p={(0,0):1}
        for w in S:
            L=Counter(a if d==256 else b^prod(d,a) for a,b in w)
            f={(0,0):1,(1,0):R}
            for n in L.values():
                for i in range(2,n+1):f[i,i-1]=f.get((i,i-1),0)+comb(n,i)
            p=poly(p,f)
        for (i,b),x in p.items():
            if b:T0[i,b]+=x
            if b and d==h:TH[i,b]+=x
    rows=[[0,0] for _ in range(len(points)+1)]
    for (i,a),x in A.items():
        p=P[i,a]
        for (j,b),y in B.items():
            if a+b<=2:rows[i+j][0]+=x*y-(x*T0[j,b] if b==2 else 0)-(p*TH[j,b] if a==b==1 else 0)
            rows[i+j][1]+= x*y if a==0 or a<=2 and b==0 else p*y+(x-p)*T0[j,b] if a==1 else p*TH[j,b] if a==2 else 0
    return rows
def one(R,G,g):
    assert R in (4,16) and G>=1 and g>=1 and G*(R-1)<=255
    F=[x for x in range(256) if power(x,R)==x]
    used=set();w=[]
    for b in range(1,256):
        if b in used:continue
        L=[prod(x,b) for x in F];used.update(L)
        w.extend([[x,prod(x,x)] for x in L])
        if len(w)==R*G:break
    w+=[[0,i] for i in range(R)]*g
    H=[[int(i//R==j) for i in range(len(w))] for j in range(G+g)]+transpose(w)
    info=[i for i in range(len(w)) if i%R!=R-1 and i not in (G*R-2,len(w)-2)]
    C=systematic(H,info)
    assert all(not any(v[:G*R]) for v in C[G*(R-1)-1:])
    return H,C
def run():
    cert=json.load(open('data/pareto_matrices.json'))
    for item in cert:assert exact(item['checks'],4,2)[5]==[item['full'],item['priority']]
    for name in ('oneway','both'):
        rows=exact(matrix(name)[0],4,2)
        data=[list(map(int,r[3:5])) for r in list(csv.reader(open('data/exact.csv')))[1:] if r[0]==name]
        assert [r[::-1] for r in rows]==data
    out=[['R','left','right','weight','full','priority']]
    for R,G,g in [(4,3,5),(4,12,18),(16,2,3)]:
        H,C=one(R,G,g)
        rows=exact(H,R,G)
        a=count(G,R);b=count(g,R)
        test=[[0,0] for _ in rows]
        for (i,x),u in a.items():
            for (j,y),v in b.items():
                test[i+j][0]+=u*v*int(y<=1 and x+y<=2)
                test[i+j][1]+=u*v*int(x<=1 or x==2 and y==0)
        assert test==rows
        out.extend([R,G,g,i,*v] for i,v in enumerate(rows))
    writer('families',out)
    print('All weights agree for both reference designs and all 47 Pareto points agree at weight five.')
if __name__=='__main__':run()
