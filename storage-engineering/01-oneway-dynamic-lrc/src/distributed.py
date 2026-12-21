"""Bounds for distributed reserved positions and a full byte certificate.
Run python -B src/distributed.py. Only the certificate assumes local XOR.
"""
from itertools import combinations,combinations_with_replacement,product
from collections import Counter
from packing import Field
from random import Random
from math import isqrt
from pathlib import Path
import json
from ff import add,prod,inv,rank,ker,restrict,dot,basis
from universal import construct,subsets,local,supports

def profile(a,c,k):
    """Maximum number of erased variable sites at local dimension <= k."""
    gains=sorted((min(x,a+1) for x in c if x),reverse=True)
    return sum(gains[:k])+min(max(0,k-len(gains)),sum(max(0,x-a-1) for x in c))

def width(a,c,B,left):
    h=B+sum(left)
    return max(t*profile(a,c,h-t+1) for t in range(1,max(left)+1))

def graph(n,l):
    # smallest v with v(v-1) >= 2^l (2^n - 1)
    u=((1<<n)-1)<<l
    v=(1+isqrt(1+4*u))//2
    return v+int(v*(v-1)<u)

def check_profiles():
    count=0
    for a,d,g in product(range(1,5),range(1,6),range(1,5)):
        for c in combinations_with_replacement(range(d+1),g):
            maxima={}
            for u in product(range(d+1),repeat=g):
                k=sum(u)
                v=sum(map(min,u,c))
                f=sum(min(x,a+t) for t,x in zip(u,c) if t)
                maxima[k]=max(maxima.get(k,(-1,-1)),(f,v))
            for k,(f,v) in maxima.items():
                assert (f,v)==(profile(a,c,k),min(k,sum(c)))
                count+=1
    return count

def all_sums(v):
    out=[0]
    for x in v:out += [z^x for z in out]
    return out

def plane_obstruction():
    # Three right directions normalized to (1,0),(0,1),(1,1).
    # Whichever of two axes is named first, all ordered pairs occur.
    f=Field(5)
    L=sorted({tuple(sorted((u,v,u^v))) for u,v in combinations(range(2,32),2) if u^v!=1})
    full=Counter();masks=set()
    for A,B in product(L,repeat=2):
        if set(A)&set(B):continue
        D={f.div(a,b) for a in A for b in B}
        D.update(f.div(a^1,b^1) for a in (0,)+A for b in (0,)+B)
        D.remove(1)
        full[len(D)]+=1
        masks.add(sum(1<<v for v in D))
    # There are only 30 private directions. Test every pair that can fit.
    V=sorted(masks,key=int.bit_count)
    tests=0
    for i,x in enumerate(V):
        if 2*x.bit_count()>30:break
        for y in V[i+1:]:
            if x.bit_count()+y.bit_count()>30:break
            tests+=1
            assert x&y
    assert tests>0
    return dict(modulus=f.mod,spaces=len(L),pairs=sum(full.values()),histogram=dict(sorted(full.items())),
                distinct_private_sets=len(masks),compatible_size_pairs_checked=tests)

def certificate():
    X={2,5};Y={8,10,11,13,14}
    p=[7,1,4];F=[X|Y,X,X];O=[set(),Y,Y]
    # The 27th reproducible candidate ordering. Only this order is needed.
    rng=Random(822);order=list(range(256))
    for _ in range(27):rng.shuffle(order)
    I,B,C=construct(3,1,5,p,F,O,order=order)
    # Reduced erasures. Compute the eligibility formula by row subsets
    # and the actual row ranks by eliminating the XOR anchor in each group.
    def loss(z):return len(z)-len({i//3 for i in z})
    tests=[]
    for z in supports(3,1,5,3):
        links=[];groups={}
        for x in z:
            if x//3 in groups:links.append((x,groups[x//3]))
            else:groups[x//3]=x
        assert len(links)==loss(z)
        tests.append((set(z),links))
    total=ok=0
    for u,v in product(subsets(Y),repeat=2):
        S=[X|Y|{7},X|u|{1},X|v|{4}]
        A=[[x if j in s else 0 for j,x in enumerate(row)] for row,s in zip(B,S)]
        sets=[(set(),3)]
        for s in S:sets+=[(e|s,k-1) for e,k in sets]
        for z,links in tests:
            nu=max(loss(z-e)-b for e,b in sets)
            if nu:continue
            total+=1
            M=[[row[i]^row[j] for i,j in links] for row in A]
            assert rank(M)==len(links)
            ok+=1
    # Right ambiguity plane. Each pair is a local XOR line.
    z=[7,8,10,11,13,14]
    H=local(3,1,5)+B[:1]
    plane=ker(restrict(H,z),len(z))
    assert len(plane)==2
    V={i:tuple(r[z.index(i)] for r in plane) for i in Y}
    def direction(x,y):
        assert x or y
        return prod(x,inv(y)) if y else 256
    shared={direction(*v) for v in V.values()}
    assert len(shared)==3
    private=[];checks=[]
    for j in [1,2]:
        D=set()
        vals=[[prod(B[j][i],V[i][k]) for i in sorted(Y)] for k in [0,1]]
        for x,y in list(zip(*map(all_sums,vals)))[1:]:D.add(direction(x,y))
        assert D>=shared and len(D)>=17
        private.append(D-shared)
        # At the helper's full mask the last kernel vector has support Y.
        W=ker(restrict(H+[B[3-j]],z),len(z))
        assert len(W)==1 and all(W[0])
        delta=[prod(B[j][i],W[0][z.index(i)]) for i in sorted(Y)]
        assert len(set(all_sums(delta)))==32
        # Fix the first class value (coordinate 8) in all 255 other fibers.
        # Look up the endpoints of each colored pair by solving two equations.
        f=V[8];normals=list(zip(*map(all_sums,vals)))
        counts=set()
        for b in range(1,256):
            pairs=set();points=set()
            for s in range(2,32,2):
                ends=[]
                for x,y in [normals[s],normals[s+1]]:
                    t=prod(b,inv(prod(f[0],y)^prod(f[1],x)))
                    point=(prod(y,t),prod(x,t))
                    assert dot(point,f)==b and dot(point,[x,y])==0
                    ends.append(point)
                assert ends[0]!=ends[1]
                pairs.add(tuple(sorted(ends)));points.update(ends)
            assert len(pairs)==15 and len(points)==len(D)-1>=graph(4,1)
            counts.add(len(points))
        checks.append(dict(directions=sorted(D),helper_differences=delta,
                           vertices=sorted(counts),fibers=255))
    assert not (private[0]&private[1])
    return dict(information=I,reserved=p,variable=sorted(Y),generator_rows=[[r[i] for i in I] for r in B],
                checked_planes=checks,shared=sorted(shared),tests=C,policies=1024,
                reduced_supports=len(tests),eligible_reduced_pairs=ok,old_bits=4,
                helper_bits=width(1,[1,2,2],1,[1,1]),Q_linear_lower=2+2*(16-2),
                Q_graph_lower=2+2*(graph(4,1)-2))

if __name__=='__main__':
    result=dict(profile_cases=check_profiles(),GF32=plane_obstruction(),distributed=certificate())
    print(result,flush=True)
    Path('data/distributed.json').write_text(json.dumps(result,indent=2)+'\n')
