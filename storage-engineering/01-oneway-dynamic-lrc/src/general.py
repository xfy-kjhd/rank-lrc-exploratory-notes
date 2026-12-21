"""Arbitrary local MDS checks and any two global budgets. Binary extensions."""
from ff import *
from math import comb
from itertools import combinations
from collections import Counter,defaultdict
from pathlib import Path
import json

def supports(R,a,g,h,start=0,p=()):
    if p:yield p
    for j in range(start,g):
        for c in range(1,min(R-a,h)+1):
            for z in combinations(range(j*R,j*R+R),a+c):
                yield from supports(R,a,g,h-c,j+1,p+z)

def model(R,a,left,right,active):
    # Local anchors come first, then extra parity sites, then information.
    assert len(right)==len(active) and 0<a<R<=256
    G=len(left);g=G+len(right);n=R*g
    assert all(0<=e<=R-a for e in left+right)
    assert all(0<=k<=R-a-e for k,e in zip(active,right))
    assert 0<sum(left)<G*(R-a) and 0<sum(right)<len(right)*(R-a)
    inactive=set(i for j,k in enumerate(active,G) for i in range(j*R,j*R+R-k))
    info=[i for j,e in enumerate(left+right) for i in range(j*R+a+e,j*R+R)]
    H=[[power(i%R,b) if i//R==j else 0 for i in range(n)] for j in range(g) for b in range(a)]
    def res(z):return sum(max(0,c-a) for c in Counter(i//R for i in z).values())
    def dims(z):return res(z),res(inactive.intersection(z))
    return H,info,inactive,dims

def avoid(normals,n,q):
    # Normalize only for de-duplication. A last nonzero component forbids one value.
    buckets=defaultdict(set)
    for z in normals:
        i=max(k for k,x in enumerate(z) if x)
        c=inv(z[i])
        buckets[i].add(tuple(prod(c,x) for x in z[:i]))
    x=[]
    for i in range(n):
        bad={dot(x,v) for v in buckets[i]}
        y=next((t for t in range(q) if t not in bad),None)
        if y is None:raise ValueError('greedy step exhausted field')
        x.append(y)
    return x,sum(map(len,buckets.values()))

def construct(R,a,left,right,active,q=256,force=None):
    H,I,L,dims=model(R,a,left,right,active)
    n=len(H[0]);A=sum(left);B=sum(right)
    tests=[(z,*dims(z)) for z in supports(R,a,n//R,A+B)]
    stats=[]
    for s in range(1,A+B+1):
        b=max(0,s-A)
        def normals():
            for z,d,v in tests:
                if d>s or v>b:continue
                W=ker(restrict(H,z),len(z))
                if not W:continue
                assert len(W)==1
                u=[0]*n
                for j,x in zip(z,W[0]):
                    if b or j not in L:u[j]=x
                if force:
                    # All coordinates of force lie on the left, first nonzero is 1.
                    t=force[0];z0=u[t]
                    for i in force:u[i]^=z0
                if any(u):yield u
                else:assert force and set(force)<=set(z)
        row,m=avoid(normals(),n,q)
        if force:row[force[0]]=add(row[j] for j in force[1:])
        assert b or not any(row[i] for i in L)
        H.append(row);stats.append(m)
    G=systematic(H,I)
    assert all(bool(any(row[:len(left)*R]))==(i not in L) for row,i in zip(G,I) if i>=len(left)*R)
    return H,G,I,stats

def plan(G,live,target):
    # Rows map the available coordinates directly to the requested systematic data.
    table=restrict(G,live);p=[]
    for i in target:
        r=solve(table,[row[i] for row in G],len(live))
        if r is None:return None
        p.append(r)
    return p

def ranktable(G):
    V=transpose(G);n=len(V);tab=bytearray(1<<n)
    def rec(start,m,p):
        tab[m]=len(p)
        for i in range(start,n):
            w=V[i];q=p
            for j in range(len(w)):
                if not w[j]:continue
                if j not in p:
                    q=dict(p);c=inv(w[j]);q[j]=[prod(c,a) for a in w];break
                w=[x^prod(w[j],y) for x,y in zip(w,p[j])]
            rec(i+1,m|(1<<i),q)
    rec(0,0,{})
    return tab

def check(params,q=256,force=None):
    R,a,left,right,active=params
    _,_,L,dims=model(*params)
    H,G,I,stats=construct(*params,q=q,force=force)
    n=len(H[0]);A=sum(left);B=sum(right);D=ranktable(G)
    pr=[i for i in I if i<R*len(left)];P=sum(1<<i for i in pr)
    def nu(z):
        d,v=dims(z)
        return max(0,d-A-B,v-B)
    counts=[[0,0,0] for _ in range(n+1)]
    examples={};dev=[]
    for z in range(1<<n):
        live=((1<<n)-1)^z;w=z.bit_count()
        lost=[i for i in range(n) if z>>i&1]
        full=len(I)-D[live];u=D[live|P]-D[live]
        f0=nu(lost);u0=f0-nu(set(lost)-set(pr))
        if full!=f0 or u!=u0:
            assert force and set(force)<=set(lost) and full>=f0
            dev.append(w)
        counts[w][0]+=full==0;counts[w][1]+=u==0;counts[w][2]+=full
        if z&P:examples.setdefault((full>0,u>0),lost)
    if force:assert min(dev)==len(force)
    for key,Z in examples.items():
        live=[i for i in range(n) if i not in Z]
        for t,bad in zip([I,pr],key):
            alg=plan(G,live,t)
            assert (alg is None)==bad
            if not bad:assert mm(restrict(G,live),transpose(alg))==restrict(G,t)
    print(params,q,stats,counts[6:10],flush=True)
    return dict(params=params,q=q,checks=H,generator=G,information=I,hyperplanes=stats,counts=counts,
                forced=force,disagreements_by_weight=sorted(Counter(dev).items()),examples=list(examples.values()))

def sparse(R,a,g,parity,neighbors,q=256):
    """neighbors[j] are allowed information coordinates for extra parity j."""
    h=len(parity);n=R*g
    assert len(neighbors)==h and len(set(parity))==h
    free={i for i in range(n) if i%R>=a};assert set(parity)<=free
    I=sorted(free-set(parity));assert all(set(z)<=set(I) for z in neighbors)
    H=[[power(i%R,b) if i//R==j else 0 for i in range(n)] for j in range(g) for b in range(a)]
    stats=[]
    for j,(u,W) in enumerate(zip(parity,neighbors)):
        S=set(W)|{u}
        def normals():
            for z in supports(R,a,g,j+1):
                V=ker(restrict(H,z),len(z))
                for v in V:
                    x=[0]*n
                    for i,b in zip(z,v):
                        if i in S:x[i]=b
                    if any(x):
                        yield x;break
        row,ct=avoid(normals(),n,q)
        assert row[u] and {i for i,x in enumerate(row) if x}==S
        H.append([prod(inv(row[u]),v) for v in row]);stats.append(ct)
    G=systematic(H,I)
    assert all({k for k,r in enumerate(parity) if v[r]}=={k for k,w in enumerate(neighbors) if i in w} for i,v in zip(I,G))
    return H,G,I,stats

def maskcheck(R,a,g,P,T):
    n=R*g
    H,G,I,stats=sparse(R,a,g,P,T)
    U=[]
    for mask in range(1<<len(P)):
        u=0
        for i,(p,ns) in enumerate(zip(P,T)):
            if mask>>i&1:u|=sum(1<<x for x in [p]+ns)
        U.append((u,len(P)-mask.bit_count()))
    D=ranktable(G);res=[]
    M=[((1<<R)-1)<<(j*R) for j in range(g)]
    for z in range(1<<n):res.append(sum(max(0,(z&m).bit_count()-a) for m in M))
    totals=Counter()
    for z in range(1<<n):
        nu=max(res[z&~u]-h for u,h in U)
        assert nu==len(I)-D[z^((1<<n)-1)]
        totals[z.bit_count(),nu]+=1
    return dict(R=R,a=a,g=g,parity=P,neighbors=T,checks=H,generator=G,information=I,
                hyperplanes=stats,distribution=sorted([w,t,v] for (w,t),v in totals.items()))

def balancecheck():
    # Exhaust every pair and every pair of thresholds via discrete prefix sums.
    checks=0;comparisons=0
    for R in range(3,12):
        for a in range(1,R):
            def local(l):
                for i in range(l+1):
                    for j in range(R-l+1):
                        yield i+j,max(0,i+j-a),max(0,i-a),comb(l,i)*comb(R-l,j)
            def dist(x,y):
                data=Counter()
                for i,s,p,u in local(x):
                    for j,t,r,v in local(y):
                        data[i+j,s+t,p+r]+=u*v
                return data
            for x in range(a+2,R+1):
                for y in range(a,x-1):
                    old=dist(x,y);new=dist(x-1,y+1)
                    k=2*(R-a)+1
                    for w in range(2*R+1):
                        cum=[0]*k
                        for s in range(k):
                            b=0
                            for v in range(k):
                                b+=new[w,s,v]-old[w,s,v];cum[v]+=b
                                assert cum[v]>=0
                                comparisons+=1
                    checks+=1
    return checks,comparisons

def main():
    cases=[]
    for k in [[0,0],[0,1],[1,1]]:
        cases.append(check((4,1,[2],[1,0],k)))
    assert [x['counts'][6][0] for x in cases]==[208,388,586]
    for k in [[0,2],[1,1]]:
        cases.append(check((4,1,[1,2],[1,0],k)))
    assert [x[1]-y[1] for x,y in zip(cases[-2]['counts'],cases[-1]['counts'])][7:11]==[-3,75,463,171]
    for p in [(4,2,[1],[1,1],[1,0]),(5,2,[2],[1,0],[1,2]),(4,2,[1,1],[1,1],[0,1])]:
        cases.append(check(p))
    cases.append(check((3,1,[1,1,0],[1],[0]),force=[0,2,3,5,6,8]))
    masks=[
        maskcheck(4,1,3,[3,7,11],[[1,2,5,9],[2,5,6,10],[1,6,9,10]]),
        maskcheck(4,2,4,[3,7,11],[[2,6,14],[6,10,15],[2,10,14,15]]),
        maskcheck(5,2,3,[3,4,9,14],[[2,7,12],[7,8],[8,12,13],[2,13]])]
    tests=balancecheck()
    print('masks',len(masks),'balancing',tests,flush=True)
    Path('data/general.json').write_text(json.dumps(dict(cases=cases,masks=masks,balancing=tests),indent=1))
if __name__=='__main__':main()
