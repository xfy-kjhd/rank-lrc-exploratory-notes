"""Exact 5-loss Pareto envelope for all linear byte codes with four fixed XORs and d>=3."""
from storage import *
from itertools import product,permutations
def pairs(L):return {p for p in combinations(range(4),2) if L[p[0]]==L[p[1]]}
def dirs(P):
    return {prod(b^d,inv(a^c)) for (a,b),(c,d) in combinations(P,2) if a!=c and b!=d}
def col(P):
    return sum(prod(x^u,y^v)==prod(x^s,y^t) for (x,y),(u,t),(s,v) in combinations(P,3))
def signatures(j):
    res={}
    seq=[v for v in product(range(4),repeat=4) if v[0]==0 and all(v[i]<=1+max(v[:i]) for i in range(1,4))]
    def values(L):
        if max(L)==0:yield L;return
        for v in permutations([x for x in range(2,256) if power(x,16)==x],max(L)-1):
            yield tuple((0,1,*v)[i] for i in L)
    for X,Y in product(seq,repeat=2):
        if j and X[1]!=X[0]:continue
        V=pairs(X);H=pairs(Y)
        if V&H:continue
        expected={0,1} if max(len(H),len(V))<3 else {1}
        if max(len(H),len(V))==6 or (not H and not V):expected.add(4)
        if max(len(H),len(V))==6:expected={4}
        if max(len(H),len(V))<=2 and not any(all(set(p)-set(tr) for p in H|V) for tr in combinations(range(4),3)):expected.discard(1)
        if 4 in expected and len(V)+len(H) not in (0,6):expected.discard(4)
        found=set()
        for xx,yy in product(values(X),values(Y)):
            P=list(zip(xx,yy));n=col(P)
            assert n in expected
            key=(n,len(H),len(V),4-X.count(0));res[key]=P;found.add(n)
            if found==expected:break
        assert expected==found,(X,Y,expected,found)
    return res
def make(P,Q):
    # normalize anchor first, B2 extra parity second. Choose disjoint oblique slopes.
    for z in range(1,256):
        V=[(prod(x,z),y) for x,y in Q]
        if not dirs(P)&dirs(V):break
    else:raise AssertionError
    Bpts=P[1:]+P[:1]+V[2:]+[V[1],V[0]]
    rng=random.Random(218)
    used=dirs(P)|dirs(V);W=[]
    for j in range(2):
        while True:
            p=[(rng.randrange(256),rng.randrange(256)) for _ in range(4-2*j)]+([(1,0),(0,0)] if j else [])
            D=dirs(p)
            if len(D)==6-j and not used&D:break
        used|=D;W+=p
    H=loc+transpose(W+Bpts);G=systematic(H,I)
    return H,G
def main():
    S,T0=signatures(0),signatures(1)
    print(len(S),len(T0))
    pts={}
    for x,y in product(S,T0):
        t=x[0]+y[0];h=x[1]+y[1];e=x[1]*y[1]+x[2]*y[2]
        k=x[3]+y[3]
        pts[k,4032-48*t-8*(h+e),4112+11*t+2*h]=x,y
    top=[p for p in pts if not any(q!=p and q[0]<=p[0] and q[1]>=p[1] and q[2]>=p[2] for q in pts)]
    print(len(top),sorted(top),flush=True)
    rows=[['active','full','priority','B1_signature','B2_signature']];witness=[]
    for k,f,a in sorted(top):
        x,y=pts[k,f,a];H,G=make(S[x],T0[y])
        assert sum(any(g[:8]) for g in G[5:])==k
        D=ranktab(G)
        assert all(D[65535^mask(z)]==10 for z in combinations(U,2))
        ss=[65535^mask(z) for z in combinations(U,5)]
        assert f==sum(D[m]==10 for m in ss)
        assert a==sum(D[m]==D[m|mask(A)] for m in ss)
        rows.append([k,f,a,x,y]);witness.append(dict(budget=k,full=f,priority=a,checks=H,generator=G))
    writer('pareto',rows)
    Path('data/pareto_matrices.json').write_text(json.dumps(witness,indent=1))
if __name__=='__main__':main()
