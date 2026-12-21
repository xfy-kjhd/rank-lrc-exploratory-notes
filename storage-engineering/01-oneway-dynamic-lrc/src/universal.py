"""Simultaneous permission tables. Run python -B src/universal.py from research/.
Field is the binary tower of ff.py. Examples below use its byte subfield.
Coordinates are zero based. The first a sites of each group are local parities.
"""
from itertools import product
from pathlib import Path
import json
from general import supports,ranktable,plan
from ff import power,ker,restrict,inv,prod,dot,systematic,mm,transpose

def subsets(xs):
    xs=tuple(sorted(xs))
    for v in range(1<<len(xs)):
        yield {x for j,x in enumerate(xs) if v>>j&1}

def local(R,a,g):
    return [[power(i%R,l) if i//R==j else 0 for i in range(R*g)]
            for j in range(g) for l in range(a)]

def construct(R,a,g,p,fixed,optional,bits=8,order=None):
    """Independent switches. Synchronizing any subset of them remains valid."""
    assert bits in (8,16,32,64,128) and 0<a<R<=256
    candidates=range(1<<bits) if order is None else order
    if order is not None:
        assert len(order)==1<<bits and set(order)==set(range(1<<bits))
    n=R*g
    D={i for i in range(n) if i%R>=a}
    assert len(set(p))==len(p)==len(fixed)==len(optional) and set(p)<=D
    I=sorted(D-set(p))
    for F,O in zip(fixed,optional):
        assert F|O<=set(I) and not F&O
    H=local(R,a,g)
    B=[];counts=[]
    for s,r in enumerate(p):
        tests=[set() for _ in I]
        for z in supports(R,a,g,s+1):
            A=restrict(H,z);Z=set(z)
            for masks in product(*(list(subsets(O&Z)) for O in optional[:s])):
                rows=[[B[j][i] if i==p[j] or i in fixed[j] or i in M else 0
                       for i in z] for j,M in enumerate(masks)]
                V=ker(A+rows,len(z))
                if len(V)!=1:continue
                v=dict(zip(z,V[0]))
                for M in subsets(optional[s]&Z):
                    w=[v.get(i,0) if i in fixed[s] or i in M else 0 for i in I]
                    if not any(w):continue # impossible or already satisfied
                    j=max(i for i,x in enumerate(w) if x)
                    f=inv(w[j])
                    tests[j].add(tuple(prod(f,x) for x in [v.get(r,0)]+w[:j]))
        row=[0]*n;row[r]=1;assigned=[1]
        for i,group in zip(I,tests):
            bad={dot(assigned,z) for z in group}
            x=next((v for v in candidates if v not in bad),None)
            if x is None:raise ValueError(('field exhausted',s,i))
            row[i]=x;assigned.append(x)
        assert {i for i in I if row[i]}==fixed[s]|optional[s]
        B.append(row);counts.append(list(map(len,tests)))
    return I,B,counts

def verify(name,R,a,g,p,F,O,bits=8):
    I,B,counts=construct(R,a,g,p,F,O,bits)
    n=R*g;allset=(1<<n)-1
    # Independent oracle for all losses, based on max over row subsets.
    local_masks=[((1<<R)-1)<<(R*i) for i in range(g)]
    loss=[sum(max(0,(z&r).bit_count()-a) for r in local_masks) for z in range(1<<n)]
    cases=eligible=plans=0
    signatures=[]
    for masks in product(*(list(subsets(o)) for o in O)):
        S=[f|m|{r} for r,f,m in zip(p,F,masks)]
        H=local(R,a,g)+[[v if i in s else 0 for i,v in enumerate(row)]
                        for row,s in zip(B,S)]
        G=systematic(H,I)
        if name=="concentrated":
            signatures.append((masks[1:],G))
        D=ranktable(G)
        for i,x in zip(I,G):
            assert all(x[r]==(row[i] if i in s else 0) for r,row,s in zip(p,B,S))
        sets=[(allset,len(p))]
        for s in S:
            mask=sum(1<<i for i in s)
            sets+=[(z&~mask,t-1) for z,t in sets]
        best=0
        for z in range(1<<n):
            u=max(loss[z&r]-t for r,t in sets)
            assert len(I)-D[allset^z]==u
            eligible+=u==0;cases+=1
            if not u and z.bit_count()>best.bit_count():best=z
        live=[i for i in range(n) if not best>>i&1]
        T=plan(G,live,I)
        assert T is not None and mm(restrict(G,live),transpose(T))==restrict(G,I)
        plans+=1
    transitions=0
    for a0,G0 in signatures:
        for a1,G1 in signatures:
            if a0==a1:continue
            for i,v0,v1 in zip(I,G0,G1):
                change={j for j,(x,y) in enumerate(zip(v0,v1)) if x!=y}
                predicted={j+1 for j,(x,y) in enumerate(zip(a0,a1)) if i in x^y}
                if predicted:predicted.add(0)
                assert change==predicted
            transitions+=1
    print(name,bits,cases,eligible,plans,transitions,flush=True)
    return dict(name=name,R=R,a=a,g=g,bits=bits,p=p,I=I,fixed=list(map(sorted,F)),
                switches=list(map(sorted,O)),coefficients=B,tests=counts,
                transitions=transitions,mask_loss_pairs=cases,correctable=eligible,recovery_plans=plans)

if __name__=='__main__':
    Y={7,8,10,11}
    out=[verify('rectangle',3,1,4,[1,2,4],[{5},{5},Y],[Y,Y,set()]),
         verify('all',3,1,3,[1,4,7],[set()]*3,[{2,5,8}]*3),
         verify('two pools',3,1,4,[1,4,7],[{2,5},{2,5},{2,5,8,10,11}],
                [{8,10,11},{8,10,11},set()])]
    X={4,5};Y={10,11,13,14}
    out.append(verify('concentrated',3,1,5,[7,1,2],[X|Y|{8},X,X],[set(),Y,Y]))
    Path('data/universal.json').write_text(json.dumps(out,indent=2)+'\n')
