"""General masks on a binary subfield, and exact whole/punctured line packing."""
from placement import *
from itertools import product as cartesian
def members(Q):
    assert Q in [2,4,16,256]
    return sorted(x for x in range(256) if power(x,Q)==x)
def span(L):
    W=[0]
    for x in L:
        if x not in W:W+=[t^x for t in W]
    return W
def local(R,k,Q,kind='ordinary'):
    F=members(Q);assert R<=Q
    if kind=='left':p=[(x,prod(x,x)) for x in F[:R]]
    elif kind=='whole':
        assert k==2 and Q==R and math.gcd(255,R-2)==1
        r=power(2,255//(R-1))
        p=[(1,0),(inv(r),0)]+[(0,power(r,j)) for j in range(R-2)]
    elif kind=='exception':
        assert k==2 and Q==R
        p=[(1,0),(1,1)]+[(0,x) for x in F if x not in [0,1]]
    else:
        W=span(F)[:1<<k.bit_length()]
        assert Q>=R-k+len(W)-1 and len(W)>k
        p=[(inv(x),x) for x in W[1:k+1]]+[(0,c) for c in [0]+[u for u in F if u not in W]][:R-k]
    assert len(p)==R
    return [tuple(plus(a,p[-1])) for a in p]
def affine(p,c,t):
    return [(x,prod(c,y)^prod(t,x)) for x,y in p]
def audit(groups,G,ks):
    R=len(groups[0]);used=set()
    assert len(groups)==G+len(ks) and groups[-1][-2][0]==0 and groups[G-1][-2][0]!=0
    for i,p in enumerate(groups):
        k=R-1 if i<G else ks[i-G]
        assert len(set(p))==R and p[-1]==(0,0)
        assert [x!=0 for x,y in p]==[True]*k+[False]*(R-k)
        finite=set()
        for a in p:
            d=set()
            for b in p:
                if a==b:continue
                x,y=plus(a,b)
                if not x:
                    assert i>=G and (a[0]==0 or (ks[-1]==2 and all(j==R-1 for j in ks[:-1])))
                else:
                    h=prod(y,inv(x));assert h not in d
                    d.add(h);finite.add(h)
        assert not finite&used
        used.update(finite)
    return len(used)
def subfield(R,G,ks,Q):
    assert G>0 and ks and ks[-1]<R-1
    F=members(Q);D=set(range(1,256));groups=[]
    for i,k in enumerate([R-1]*G+ks):
        p=local(R,k,Q,'left' if i<G else 'ordinary')
        if k:
            c=min(D);D.difference_update(prod(c,x) for x in F[1:]);p=affine(p,c,0)
        groups.append(p)
    audit(groups,G,ks)
    return groups
def pack(R,G,ks):
    assert R in [4,16,256] and G>0 and ks and ks[-1]<R-1 and all(k==2 or k&(k+1)==0 for k in ks)
    assert all(0<=k<R for k in ks) and math.gcd(255,R-2)==1
    exc=ks[-1]==2 and all(j==R-1 for j in ks[:-1])
    n=ks.count(2)-exc;N=256//R-n
    assert N>=0 and G+sum(k>0 for k in ks)-n<=N+N//(R-1)
    F=members(R)
    H=[0]
    for j in range(1,8//(R.bit_length()-1)):
        H=[a^prod(power(2,j),b) for a,b in cartesian(H,F)]
    assert len(set(H))==256//R and len({x^y for x,y in cartesian(H,F)})==256
    D=set(H)-{0};centers=[];extra=[]
    while D:
        c=min(D);T=[prod(c,y) for y in F[1:]]
        assert set(T)<=D;D.difference_update(T);centers+=T;extra.append((c,0))
    centers.append(0)
    whole=iter((1,t) for t in centers[N:])
    partial=iter([(1,t) for t in centers[:N]]+extra[:N//(R-1)])
    groups=[]
    for i,k in enumerate([R-1]*G+ks):
        kind='left' if i<G else ('exception' if exc else 'whole') if k==2 else 'ordinary'
        c,t=next(whole) if kind=='whole' else next(partial) if k else (1,0)
        groups.append(affine(local(R,k,R,kind),c,t))
    audit(groups,G,ks)
    return groups
def main():
    trials=0;cases=[]
    for R in [4,16]:
        for n in range(256//R):
            G=(256-n*R)//(R-1)
            ks=[2]*n+[0]
            groups=pack(R,G,ks)
            assert audit(groups,G,ks)==G*(R-1)+R*n
            trials+=1
            if R==16 and n in [1,15]:cases.append(dict(R=R,G=G,ks=ks,groups=groups))
        for k in range(R):
            if k&(k+1)==0 or k==2:
                ks=[k] if k<R-1 else [k,0]
                groups=pack(R,1,ks);trials+=1
    tests=0
    for R in range(3,17):
        for k in range(R):
            Q=16 if 16>=R-k+(1<<k.bit_length())-1 else 256
            if Q==16:
                groups=subfield(R,1,[k,0],Q)
            else:
                p=local(R,k,Q)
                assert len(set(p))==R and col(p)==C(R-k,3)
            tests+=1
    for R in [5,7,8]:
        ks=list(range(R))+[0];G=17-R+1
        groups=subfield(R,G,ks,16)
        cases.append(dict(R=R,G=G,ks=ks,groups=groups))
    Path('data/palette.json').write_text(json.dumps(dict(packed=trials,local=tests,examples=cases),indent=1))
    print('packed',trials,'local',tests)
if __name__=='__main__':main()
