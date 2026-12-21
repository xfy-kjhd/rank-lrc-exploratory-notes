"""Heterogeneous polynomial construction over GF(2^m).
left: [(length,local dimension), ...]
right: [(length,local dimension,number of active positions), ...].
Last d slots are independent locally. Their first slot in the first group of each
region holds a reserved symbol. A single active site is always the last slot.
"""
from packing import field
from itertools import product,combinations
from pathlib import Path
from functools import reduce
from operator import xor
import random,json

def total(v):return reduce(xor,v,0)

def width(left,right):
    assert left and right and right[0][2] in (0,1)
    a=[(n,d,d) for n,d in left]+right
    assert all(2<=d<n and k in (0,1,d) for n,d,k in a)
    lo=sum(max(d,n-d+2-(k==1)) for n,d,k in a if k)
    cost=sum(1<<(n-1-(k==1)).bit_length() for n,d,k in a if k)
    return (lo-1).bit_length(),(max(cost,max(n for n,d,k in a))-1).bit_length()

class Code:
    def __init__(self,left,right,m=None):
        lower,upper=width(left,right)
        self.m=upper if m is None else m
        if self.m<upper:raise ValueError('width below sufficient bound')
        self.f=f=field(self.m)
        self.bounds=(lower,upper);self.cut=sum(n for n,d in left)
        self.groups=g=[(n,d,d) for n,d in left]+right
        self.N=sum(d for n,d,k in g);n0=self.N
        self.rows=[];self.info=[];self.mask=[];self.global_rows=[[0]*n0 for _ in range(2)]
        costs=sorted([((n-1-(k==1)).bit_length(),i) for i,(n,d,k) in enumerate(g) if k],reverse=True)
        self.blocks={};p=0
        for b,i in costs:
            assert p%(1<<b)==0
            self.blocks[i]=(p,1<<b);p+=1<<b
        assert p<=f.q
        u=0
        for i,(n,d,k) in enumerate(g):
            r=len(self.rows)
            for x in range(n-(k==1)):
                self.rows.append([0]*u+[1]+[f.pw(x,j) for j in range(1,d)]+[0]*(n0-u-d))
            j=u+d-1
            if not k:self.global_rows[1][j]=1
            else:
                self.global_rows[0][j]=1
                self.global_rows[1][j-1]=1
                self.global_rows[1][j]=self.blocks[i][0]
                if k==1:self.rows.append([0]*j+[1]+[0]*(n0-j-1))
            self.info.extend(range(r+n-d+int(i in (0,len(left))),r+n))
            self.mask.extend(range(r+n-k,r+n))
            u+=d
        self.priority=[i for i in self.info if i<self.cut]
        self.enc=self.plan(self.info,range(len(self.rows)))
        assert len(self.info)==self.N-2 and all(p is not None for p in self.enc)
        for j,i in enumerate(self.info):
            if i>=self.cut:assert any(r[j] for r in self.enc[:self.cut])==(i in self.mask)
    def plan(self,live,targets):
        """Return one coefficient row per recoverable target, None otherwise."""
        f=self.f;s=len(live);piv={}
        def reduce_row(x):
            for j,v in sorted(piv.items()):
                if x[j]:x=[a^f.mul(x[j],b) for a,b in zip(x,v)]
            return x
        for i,row in enumerate(self.global_rows+[self.rows[j] for j in live]):
            x=reduce_row(row+[int(k+len(self.global_rows)==i) for k in range(s)])
            j=next((a for a in range(self.N) if x[a]),None)
            if j is not None:piv[j]=[f.div(v,x[j]) for v in x]
        result=[]
        for i in targets:
            x=reduce_row(self.rows[i]+[0]*s)
            result.append(None if any(x[:self.N]) else x[self.N:])
        return result
    def apply(self,P,x):
        assert all(0<=v<self.f.q for v in x)
        return [None if row is None else total(self.f.mul(a,b) for a,b in zip(row,x)) for row in P]
    def encode(self,data):
        assert len(data)==len(self.info)
        return self.apply(self.enc,data)
    def recover(self,received,priority=False):
        assert len(received)==len(self.rows)
        I=[i for i,y in enumerate(received) if y is not None]
        P=self.plan(I,self.priority if priority else self.info)
        return self.apply(P,[received[i] for i in I])
    def nu(self,z):
        t=v=b=0
        for n,d,k in self.groups:
            t+=max(0,sum(x in z for x in range(b,b+n))-n+d)
            if b>=self.cut:v+=max(0,sum(x in z for x in range(b,b+n-k))-n+d)
            b+=n
        return max(0,t-2,v-1)

def verify(A,B,reps):
    c=Code(A,B);r=random.Random(718+len(c.rows))
    x=[r.randrange(c.f.q) for _ in c.info];w=c.encode(x)
    assert [w[i] for i in c.info]==x
    ok=partial=plans=0
    for l in range(reps):
        z=set();u=0
        for n,d,k in c.groups:
            count=r.randint(0,n-d) if l%3==0 else min(n,max(0,n-d+r.randint(-2,2)))
            z.update(r.sample(range(u,u+n),count));u+=n
        y=[None if i in z else v for i,v in enumerate(w)]
        ans=c.recover(y)
        for i,j in enumerate(c.info):
            assert (ans[i] is not None)==(c.nu(z)==c.nu(z-{j}))
            if ans[i] is not None:assert ans[i]==x[i]
        assert c.recover(y,True)==ans[:len(c.priority)]
        ok+=None not in ans;partial+=None not in ans[:len(c.priority)];plans+=len(ans)
    return dict(left=A,right=B,bounds=c.bounds,poly=c.f.mod,blocks=c.blocks,
                trials=reps,full=ok,priority=partial,symbols=plans,source=x,codeword=w)

if __name__=='__main__':
    rows=[verify([(8,d)],[(8,d,1)],16) for d in range(2,8)]
    rows.extend([verify([(32,7),(16,6)],[(8,4,1),(8,5,5),(10,4,0)],32),
                 verify([(9,5)],[(9,4,1),(5,4,0)],24),
                 verify([(8,5)],[(8,4,0),(8,5,5),(8,6,1)],24)])
    print(len(rows),[sum(x[s] for x in rows) for s in ('trials','full','priority','symbols')])
    Path('data/width.json').write_text(json.dumps(rows,indent=1))
