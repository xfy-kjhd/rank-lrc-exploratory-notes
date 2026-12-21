"""Binary XOR alphabet constructions. The first right group holds the reserved site.
Run from the research directory. No external dependencies.
"""
from functools import lru_cache
from itertools import combinations
from math import lcm
from pathlib import Path
import json

class Field:
    def __init__(self,m):
        assert m>=2
        self.m=m;self.q=q=1<<m
        for f in range(q+1,2*q,2):
            row=[];x=1
            for _ in range(q-1):
                row.append(x)
                x=x<<1
                if x>=q:x^=f
                if x==1:break
            if len(row)==q-1 and x==1:break
        assert len(set(row))==q-1 and x==1
        self.mod=f;self.log={v:i for i,v in enumerate(row)}
        self.exp=row*2
    def mul(self,x,y):
        return self.exp[self.log[x]+self.log[y]] if x and y else 0
    def pw(self,x,n):
        assert x or n>0
        return self.exp[self.log[x]*n%(self.q-1)] if x else 0
    def div(self,x,y):
        assert y
        return self.exp[self.log[x]-self.log[y]] if x else 0
    def subfield(self,s):
        assert self.m%s==0
        return [0]+self.exp[:self.q-1:(self.q-1)//((1<<s)-1)]
    def blocks(self,r,s):
        L=self.subfield(s);assert r%s==0 and r>=2
        basis=[];Z={0}
        for x in range(1,self.q):
            if x not in Z:
                basis.append(x)
                Z={a^self.mul(b,x) for a in Z for b in L}
        def span(B):
            z=[0]
            for x in B:z=[a^self.mul(b,x) for a in z for b in L]
            return z
        while len(basis)>=r//s:
            U=span(basis[:r//s]);basis=basis[r//s:]
            for a in span(basis):yield a,U
    def cyclic(self,c,split):
        q=self.q;assert c%2 and c>=3
        if split:
            assert (q-1)%c==0
            T=self.exp[:q-1:(q-1)//c]
            for b in self.exp[:(q-1)//c]:
                yield [(u,self.div(b,u)) for u in T]
            return
        assert (q+1)%c==0
        # w^2=w+d irreducible. Directions are represented by (x,y) = x+y*w.
        d=min(set(range(q))-{self.mul(x,x)^x for x in range(q)})
        def prod(u,v):
            x,y=u;a,b=v;yb=self.mul(y,b)
            return self.mul(x,a)^self.mul(d,yb),self.mul(x,b)^self.mul(y,a)^yb
        def norm(u):
            x,y=u;return prod(u,(x^y,y))[0]
        def power(u,n):
            v=(1,0)
            while n:
                if n&1:v=prod(v,u)
                u=prod(u,u);n>>=1
            return v
        for x in range(q):
            g=power((x,1),q-1);z=(1,0);row=[]
            while True:
                row.append(z);z=prod(z,g)
                if z==(1,0):break
            if len(row)==q+1:break
        assert len(row)==q+1 and all(norm(u)==1 for u in row)
        T=row[::(q+1)//c];missed=0
        for b in row[:(q+1)//c]:
            pts=[prod(u,b) for u in T]
            if not all(x for x,y in pts) or len({x for x,y in pts})<c:
                missed+=1;continue
            yield pts
        assert missed==1

@lru_cache(None)
def field(m):return Field(m)

def construct(m,R,left,right,mode='auto'):
    """Return normalized point groups. Each anchor is first, each reserved site second.
    A right group's last k positions are active. Permute these to the desired data slots.
    """
    f=field(m);q=f.q
    assert left>=1 and R>=3 and right and right[0]<=R-2 and all(0<=x<R for x in right)
    c=R-1+R%2;F=left+right.count(R-1);P=sum(0<x<R-1 for x in right)
    if c*F+(R-1)*P>q:raise ValueError('impossible by neighbor bound')
    mid=[k for k in right if 1<k<R-1]
    r=c.bit_length()
    if mode=='auto':
        mode='flat' if c+1==1<<r else 'split' if (q-1)%c==0 else 'circle'
    if mode=='flat':
        assert c+1==1<<r
        if mid:assert R==1<<r and all(k+1==1<<k.bit_length() for k in mid)
        s=r if m%r==0 else lcm(1,*(k.bit_length() for k in mid))
        assert m%s==r%s==0
        stream=f.blocks(r,s)
    else:
        assert mode in ('split','circle') and not mid
        stream=f.cyclic(c,mode=='split')
    groups=[None]*(left+len(right));used=set()
    for j,k in enumerate([R-1]*left+right):
        if k<=1:continue
        if mode=='flat':
            a,U=next(stream)
            used.update(a^x for x in U if x)
            if k==R-1:
                G=[(x,f.mul(x,x)^f.mul(a,x)) for x in U[:R]]
            else:
                b=U[1];V=[f.div(x,b) for x in U]
                if s==r:
                    W=[0]
                    for x in V:
                        if x not in W:W+= [u^x for u in W]
                        if len(W)==k+1:break
                else:W=f.subfield(k.bit_length())
                assert set(W)<=set(V)
                pts=[(0,x) for x in V if not x or x not in W]+[(f.div(1,t),t) for t in W if t]
                G=[(x,f.mul(y,b)^f.mul(x,a)) for x,y in pts]
        else:
            G=next(stream)+([(0,0)] if R%2==0 else [])
            used.update(f.div(y^v,x^u) for (x,y),(u,v) in combinations(G,2))
        groups[j]=G
    assert len(used)==c*(F+len(mid))
    rest=iter(sorted(set(range(q))-used))
    for j,k in enumerate(right,left):
        if k==1:groups[j]=[(0,next(rest)) for _ in range(R-1)]+[(1,0)]
        if not k:groups[j]=[(0,x) for x in range(R)]
    G=[[(x^A[0][0],y^A[0][1]) for x,y in A] for A in groups]
    a,b=G[0][1];assert a and not G[left][1][0]
    t=G[left][1][1]
    return [[(f.div(x,a),f.div(y^f.mul(b,f.div(x,a)),t)) for x,y in A] for A in G]

def check(m,R,left,right,G):
    f=field(m)
    assert G[0][1]==(1,0) and G[left][1]==(0,1)
    total=set();pairs=0
    for j,A in enumerate(G):
        k=R-1 if j<left else right[j-left]
        assert A[0]==(0,0) and len(A)==len(set(A))==R
        assert [i for i,(x,y) in enumerate(A) if x]==list(range(R-k,R))
        stars=[set() for _ in A];slopes=set()
        for a,b in combinations(range(R),2):
            x,y=A[a];u,v=A[b];pairs+=1
            if x==u:
                assert not x
                continue
            z=f.div(y^v,x^u);assert z not in stars[a] and z not in stars[b]
            stars[a].add(z);stars[b].add(z);slopes.add(z)
        assert len(slopes)==(R-1+int(k==R-1 and R%2) if k else 0)
        assert total.isdisjoint(slopes);total.update(slopes)
    return dict(groups=len(G),edges=pairs,used=len(total),free=f.q-len(total))

def run():
    reports=[]
    def test(m,R,L,B,mode):
        G=construct(m,R,L,B,mode)
        z=check(m,R,L,B,G)
        reports.append(dict(bits=m,poly=field(m).mod,R=R,left=L,right=B,mode=mode,**z))
    for m in range(2,9):
        q=1<<m
        for r in range(2,m+1):
            for R in (2**r-1,2**r):
                n=q//(2**r-1)
                test(m,R,n,[0,0],'flat')
                if n>=2:test(m,R,1,[1]+[R-1]*(n-2),'flat')
                if R==2**r and n>=2:
                    for s in range(2,r):
                        if m%r==0 or m%s==r%s==0:
                            test(m,R,1,[2**s-1]*(n-1),'flat')
        for c in range(3,q,2):
            for w,name in [(q-1,'split'),(q+1,'circle')]:
                if w%c:continue
                for R in [c,c+1]:
                    n=q//c
                    test(m,R,n,[0],name)
                    if n>=2:test(m,R,1,[1]+[R-1]*(n-2),name)
    test(8,7,34,[1,1,1],'flat')
    try:construct(8,7,35,[1,1])
    except ValueError as e:assert 'neighbor bound' in str(e)
    else:raise AssertionError('overcapacity')
    test(8,64,1,[3,3,63],'flat')
    test(9,4,1,[1]*169,'flat')
    test(9,19,26,[1],'circle')
    out=dict(cases=len(reports),groups=sum(x['groups'] for x in reports),
             edges=sum(x['edges'] for x in reports),tests=reports)
    print(list(out.items())[:3])
    Path('data/packing.json').write_text(json.dumps(out,indent=1))
if __name__=='__main__':run()
