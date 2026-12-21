"""Moore completion with systematic update permissions. Binary small-field reference.
Local words obey unweighted Vandermonde checks, ordinary pool size one or two.
Left group specification (R,d,reserved), right (R,d,reserved,active).
The first a slots are local parity, then reserved, then data. Active data come last.
"""
from itertools import combinations
from math import prod
from pathlib import Path
from functools import lru_cache
import json,random
from packing import field
from width import Code,total

def power(f,x,i):
    return f.pw(x,i) if i else 1

def basislabels(f,e):
    q=1<<e
    assert (f.q-1)%(q-1)==0
    g=f.pw(2,(f.q-1)//(q-1))
    L=[0]
    for i in range(e):
        c=power(f,g,i)
        L+=[x^c for x in L]
    assert len(set(L))==q and all(f.pw(x,q)==x for x in L)
    return L

def rank(f,A):
    piv={}
    for r in A:
        x=list(r)
        for i,y in sorted(piv.items()):
            if x[i]:x=[u^f.mul(x[i],v) for u,v in zip(x,y)]
        j=next((i for i,u in enumerate(x) if u),None)
        if j is not None:piv[j]=[f.div(u,x[j]) for u in x]
    return len(piv)

def moments(f,X,n):
    return [[power(f,x,j) for x in X] for j in range(n)]

def localmap(f,X,k,a,h,root,full,improve=True,wrong=False):
    """Part 2, with p(X)=(X-root)X^(h-2) on the partial groups.
    For full right groups local rows are eliminated later."""
    b=h-1;R=len(X);d=R-a
    if not k:return []
    if full:
        if b>=d:return [[int(i==j) for j in range(R)] for i in range(a,R)]
        return [[f.div(power(f,x,j),f.pw(x^root,b)) for x in X] for j in range(b)]
    s=(a//2 if improve else (a+1)//2)
    if b+s>=k:return [[int(i==j) for j in range(R)] for i in range(R-k,R)]
    assert X[0]==0
    root=0 if wrong else root
    return [[0]*(R-k)+[f.div(power(f,x,j),f.mul(x^root,power(f,x,b-1))) for x in X[-k:]]
            for j in range(b+s)]

def clear_local(f,a,H,row):
    row=row[:]
    work=[x[:] for x in H]+[row]
    for j in range(a):
        v=next(i for i in range(j,a) if work[i][j])
        work[j],work[v]=work[v],work[j]
        pivot=work[j]
        for i in range(j+1,a+1):
            t=f.div(work[i][j],pivot[j])
            work[i]=[x^f.mul(t,y) for x,y in zip(work[i],pivot)]
    assert not any(work[-1][:a])
    return work[-1]

class MaskCode(Code):
    def __init__(self,left,right,e=None):
        assert left and right
        self.ha=sum(x[2] for x in left);self.hb=sum(x[2] for x in right)
        h=self.ha+self.hb
        assert self.ha>=1 and self.hb in (1,2)
        spec=[(R,d,c,d) for R,d,c in left]+right
        self.cut=sum(R for R,d,c in left)
        self.groups=[(R,d,k) for R,d,c,k in spec]
        assert all(2<=d<R and 0<=c<=d and 0<=k<=d-(c if i>=len(left) else 0)
                   for i,(R,d,c,k) in enumerate(spec))
        assert sum(d-c for R,d,c in left)>0 and sum(d-c for R,d,c,k in right)>0
        self.N=n=sum(R for R,d,c,k in spec)
        self.rows=[[int(i==j) for j in range(n)] for i in range(n)]
        self.info=[];allowed=set()
        r=max(R for R,d,c,k in spec);b=1<<(r-1).bit_length()
        need=max(2*b,len(spec)*b if self.hb==2 else len(spec))
        self.e=e=e if e is not None else (need-1).bit_length()
        q=1<<e;assert q>=need
        self.widths=W=[min(k,h-1 if k==d else h-1+(R-d)//2) for R,d,c,k in spec]
        self.ell=ell=sum(sorted(W,reverse=True)[:h])
        self.m=e*ell
        if self.m>16:raise ValueError('small-field log-table reference supports at most 16 bits')
        self.f=f=field(self.m);L=basislabels(f,e);self.labels=L[:r]
        basic=[];eta=[];U=[];V=[];offset=0
        for i,(R,d,c,k) in enumerate(spec):
            a=R-d;X=L[:R]
            H=moments(f,X,a+2)
            basic.extend([0]*offset+row+[0]*(n-offset-R) for row in H[:a])
            self.info+=list(range(offset+a+c,offset+R))
            allowed.update(range(offset+R-k,offset+R))
            U+=H[a]
            if self.hb==2:
                V.extend(y^f.mul(x,L[b*i]) for x,y in zip(H[a],H[a+1]))
            A=localmap(f,X,k,a,h,L[-1],k==d)
            assert len(A)==W[i]
            if i>=len(left):A=[clear_local(f,a,H[:a],x) for x in A]
            row=[0]*R
            start=0
            for j in range(max(W)):
                height=min(h,sum(w>j for w in W))
                if j<len(A):
                    beta=total(f.mul(power(f,2,start+l),power(f,L[i],l)) for l in range(height))
                    row=[x^f.mul(beta,y) for x,y in zip(row,A[j])]
                start+=height
            assert start==ell
            eta+=row
            offset+=R
        self.priority=[i for i in self.info if i<self.cut]
        assert all(eta[i]==0 for i in range(self.cut,n) if i not in allowed)
        self.B=[U]+([V] if V else [])
        self.global_rows=basic+self.B+[[f.pw(x,q**s) for x in eta] for s in range(self.ha)]
        self.enc=self.plan(self.info,range(n))
        assert all(x is not None for x in self.enc)
        assert rank(f,self.global_rows)==len(self.global_rows)==n-len(self.info)
        for j,i in enumerate(self.info):
            u=[row[j] for row in self.enc]
            assert not any(self.apply(self.global_rows,u))
            assert [u[k] for k in self.info]==[int(k==i) for k in self.info]
            if i>=self.cut:assert any(u[:self.cut])==(i in allowed)
    def nu(self,z):
        t=v=r=0
        for n,d,k in self.groups:
            t+=max(0,sum(i in z for i in range(r,r+n))-n+d)
            if r>=self.cut:v+=max(0,sum(i in z for i in range(r,r+n-k))-n+d)
            r+=n
        return max(0,t-self.ha-self.hb,v-self.hb)

def local_checks():
    trials=crit=0;rows=[]
    for R in range(4,11):
        f=field(R.bit_length()+1)
        X=list(range(R));pole=f.q-1
        for a in range(1,R-1):
            d=R-a;H=moments(f,X,a+1)
            for h in range(2,min(d,4)+1):
                for k in range(1,d+1):
                    A=localmap(f,X,k,a,h,pole,k==d)
                    for n in range(a+1,a+h+1):
                        T=H[:a+(n==a+h)]
                        for E in combinations(range(R),n):
                            # No vector in the local kernel of the tests can have an active entry.
                            U=[[row[i] for i in E] for row in T+A]
                            Y=[[int(i==j) for i in E] for j in E if j>=R-k]
                            assert rank(f,U)==rank(f,U+Y)
                            trials+=1
                            if a%2 and k<d and len(A)<k and n==a+h and len(Y)==len(A)+1:crit+=1
    f=field(3);X=[0,3,1,2];z=X
    bad=localmap(f,X,2,1,2,4,False,wrong=True)
    good=localmap(f,X,2,1,2,4,False)
    def synd(A):return [total(f.mul(u,v) for u,v in zip(z,row)) for row in moments(f,X,2)+A]
    assert synd(bad)==[0]*3 and synd(good)[-1]
    return dict(tests=trials,critical=crit,labels=X,word=z,wrong=synd(bad),correct=synd(good))

def check(L,B):
    c=MaskCode(L,B)
    r=random.Random(89212+c.N+c.ell)
    x=[r.randrange(c.f.q) for i in c.info];w=c.encode(x)
    n=c.N;N=1<<n;f=c.f;H=c.global_rows
    def project(z):return len(z)-rank(f,[[row[i] for i in z] for row in H])
    ok=pr=lookups=0;P=set(c.priority)
    for b in range(N):
        z={i for i in range(n) if b>>i&1}
        u=c.nu(z);v=c.nu(z-P)
        assert project(z)==u and project(z-P)==v
        ok+=not u;pr+=u==v
        if b%(N//32)==b.bit_count()%5:
            obs=[None if i in z else y for i,y in enumerate(w)]
            res=c.recover(obs)
            assert c.recover(obs,True)==res[:len(P)]
            for i,t in zip(c.info,res):
                assert (t is None)==(c.nu(z-{i})<u)
                if t is not None:assert t==w[i]
                lookups+=1
    print(L,B,c.m,N,ok,pr,flush=True)
    return dict(left=L,right=B,base_bits=c.e,degree=c.ell,bits=c.m,polynomial=f.mod,labels=c.labels,
                  widths=c.widths,patterns=N,full=ok,priority=pr,lookups=lookups,
                  checks=H,information=c.info,payload=x,word=w)

def main():
    t=local_checks();print(t,flush=True)
    rows=[check(*p) for p in [
        ([(4,3,1)],[(4,3,1,2)]),
        ([(4,3,1)],[(4,3,1,2),(4,3,0,2)]),
        ([(7,4,1)],[(7,4,1,3)]),
        ([(6,4,1)],[(6,4,1,2),(4,3,0,2)]),
        ([(4,3,2)],[(4,3,1,2)]),
        ([(4,3,1)],[(4,3,2,1)]),
        ([(5,4,1)],[(5,4,1,2),(5,4,0,3)])]]
    out=dict(local=t,cases=rows)
    print([sum(x[k] for x in rows) for k in ('patterns','lookups')])
    Path('data/masks.json').write_text(json.dumps(out,indent=1))
if __name__=='__main__':main()
