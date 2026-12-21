"""Deterministic byte-field construction for every attainable size-four mask.
All positions in a group are data first, optional reserve, then anchor."""
from storage import *
from math import comb as C
from pareto import col,dirs
from families import exact

def need(G,ks):
    assert G>0 and ks and all(0<=j<=3 for j in ks) and ks[-1]<=2
    special=ks[-1]==2 and all(j==3 for j in ks[:-1])
    return 3*G+sum([0,3,4,3][i] for i in ks)-2*special

def triple(u,v,w):
    b=prod(u^w,inv(v^w))
    return [(1,u),(b,prod(b,v)),(1^b,u^prod(b,v)),(0,0)]

def shear(p,t):return [(x,y^prod(t,x)) for x,y in p]
def build(G,ks):
    if need(G,ks)>256:raise ValueError('insufficient byte slopes')
    special=ks[-1]==2 and all(j==3 for j in ks[:-1])
    D=set(range(256));bs=[]
    for j in ks:
        if j!=2 or special:bs.append(None);continue
        t=next(u for u in sorted(D) if {u,u^1,u^2,u^4}<=D)
        D.difference_update({t,t^1,t^2,t^4})
        bs.append(shear([(1,1),(inv(2),1),(0,3),(0,0)],t))
    def take(n):
        r=sorted(D)[:n];assert len(r)==n;D.difference_update(r);return r
    for i,j in enumerate(ks):
        if j==0:bs[i]=[(0,3),(0,2),(0,1),(0,0)]
        if j==1:
            u,v,w=take(3);bs[i]=[(1,u),(0,u^v),(0,u^w),(0,0)]
        if j==2 and special:
            u,v=take(2);bs[i]=[(1,u),(1,v),(0,u^v),(0,0)]
        if j==3:bs[i]=triple(*take(3))
    left=[triple(*take(3)) for _ in range(G)]
    x,y=left[-1][-2]
    groups=[shear(p,prod(y,inv(x))) for p in left+bs]
    assert len(D)==256-need(G,ks)
    verify(groups,G,ks)
    return groups

def verify(groups,G,ks,full=True):
    used=set()
    for i,p in enumerate(groups):
        assert len(set(p))==4 and p[-1]==(0,0)
        k=3 if i<G else ks[i-G]
        assert sum(x!=0 for x,y in p)==k
        d=dirs(p)
        assert not used&d
        used.update(d)
        h=sum(y==v for (x,y),(u,v) in combinations(p,2))
        if i<G or full:assert col(p)==C(4-k,3)
        if i<G:
            assert len(set(x for x,y in p))==4
            if not full:assert h==(i==G-1)
        if i>=G and full:
            assert not h
            if any(j!=i-G and m<3 for j,m in enumerate(ks)):
                assert sum(x==u for (x,y),(u,v) in combinations(p,2))==C(4-k,2)
    assert groups[G-1][-2][1]==groups[-1][-2][0]==0

def checks(groups):
    return [[int(i//4==j) for i in range(4*len(groups))] for j in range(len(groups))]+transpose(sum(groups,[]))

def loss(R,g,L):
    pairs=[C(l,2) for l in L]
    t=sum(C(l,3) for l in L);e=sum(x*y for x,y in combinations(pairs,2))
    return [sum(c*C(g+2-j,w-j)*R**(w-j) for j,c in [(3,t),(4,e)] if j<=w) for w in range(g+3)]
def balanced(R,B,k):
    a,b=divmod(R*B-k,B)
    return [a]*(B-b)+[a+1]*b
def main():
    table={(int(p),int(q),int(w)):[int(f),int(u)] for p,q,w,f,u,*_ in list(csv.reader(open('data/frontier.csv')))[1:]}
    cert=[]
    for p,q in ((i,j) for i in range(4) for j in range(3)):
        H=checks(build(2,[p,q]));G=systematic(H,I);D=ranktab(G)
        assert sum(any(row[:8]) for row in G[5:])==p+q
        totals=[[0,0] for _ in range(17)]
        for z in range(65536):
            s=65535^z;w=z.bit_count();a,b=residual(z,0),residual(z,2)
            v=sum(max(0,((z>>offset)&(15^((1<<k)-1))).bit_count()-1) for k,offset in [(p,8),(q,12)])
            f=D[s]==10;u=D[s|mask(A)]==D[s]
            assert f==(a+b<=2 and v<=1)
            assert u==(a==0 or a==1 and (b<=1 or v==b or z&192==192) or a==2 and b==0)
            totals[w][0]+=f;totals[w][1]+=u
        assert totals==[table[p,q,w] for w in range(17)]
        cert.append(dict(active=[p,q],checks=H,counts=totals))
    large=[]
    for G,ks in [(4,[2]*61),(84,[0,2]),(84,[2]),(85,[0]*100),(1,[3]*83+[2]),(1,[2])]:
        groups=build(G,ks)
        large.append(dict(G=G,ks=ks,slopes=need(G,ks),groups=groups))
    assert need(4,[2]*62)>256
    from itertools import combinations_with_replacement
    tested=0
    for R in range(3,10):
        for B0 in range(1,8):
            for G in [1,3]:
                g=G+B0
                curve=[loss(R,g,balanced(R,B0,k)) for k in range(B0*(R-1))]
                for x,y,z in zip(curve,curve[1:],curve[2:]):
                    assert all(a-b>=b-c>=0 for a,b,c in zip(x,y,z))
                for L in combinations_with_replacement(range(1,R+1),B0):
                    if L[-1]==1:continue
                    k=R*B0-sum(L);v=loss(R,g,L)
                    assert all(a>=b for a,b in zip(v,curve[k]))
                    if L[-1]-L[0]>1:assert all(a>b for a,b in zip(v[3:],curve[k][3:]))
                    tested+=1
    print('checked',tested,'allocations and',65536*len(cert),'rank tests')
    Path('data/placement.json').write_text(json.dumps(dict(small=cert,examples=large,allocations=tested),indent=1))
if __name__=='__main__':main()
