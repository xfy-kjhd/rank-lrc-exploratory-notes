"""Construct and test simultaneous masks at non-power-of-two lengths.
An exhausted search below the proven bound is not an impossibility result.
"""
from itertools import combinations,product
from math import comb
from pathlib import Path
import json, random
from switch import Switch,linear,axpy,total,moments,field
from check_switch import directions

class Flexible(Switch):
    def __init__(self,R,d,left,right,m,labels=None):
        assert left>=1 and right>=1 and 2<=d<R and 2<=m<=16 and R<=1<<m
        self.N=right;self.L=left;self.g=g=left+right
        self.R=R;self.m=m;self.D=[d]*g
        self.f=f=field(m);X=list(range(R));self.X=X if labels is None else labels;a=R-d
        self.first=[0,left];self.local={d:moments(f,self.X,a+2)}
        self.positions=[list(range(a+int(i in self.first),R)) for i in range(g)]
        self.info=sum(map(len,self.positions));self.important=sum(map(len,self.positions[:left]))
        u=self.kernel(d,tuple(range(a)),a)
        self.units=[u,u]
        F,G=self.local[d][-2:]
        self.right_scale=linear(f,F,u)
        z=f.div(linear(f,G,u),self.right_scale)
        self.H2=[axpy(f,G,z,F)]+[F]*(g-1)
        self.left=[];self.coef=[];self.stats=[]
        A=comb(R,a+1)*2**min(a+1,d);B=comb(R,a+2)*2**min(a+2,d)
        self.theory=max(R,A+B+(g-1)*A*A+1)
        used={0}
        for i in range(g):
            constraints=[[] for _ in X];lines=[]
            def forbid(L,t):constraints[L[-1][0]].append((L,t))
            def parts(v,E):
                if i<left:
                    yield [(j,v[j]) for j in E if v[j]]
                else:
                    V=[j for j in E if j in self.positions[i]]
                    for r in range(1,len(V)+1):
                        for S in combinations(V,r):yield [(j,v[j]) for j in S]
            for E in combinations(X,a+1):
                v=self.kernel(d,E[:-1],E[-1])
                y=linear(f,self.H2[i],v)
                for L in parts(v,E):
                    lines.append((L,y))
                    if not y:forbid(L,0)
                    else:
                        for z in used:forbid(L,f.mul(z,y))
            for E in combinations(X,a+2):
                v=self.kernel(d,E[:a],E[-2]);w=self.kernel(d,E[:a],E[-1])
                x=linear(f,self.H2[i],v);y=linear(f,self.H2[i],w)
                p=axpy(f,[f.mul(y,b) for b in v],x,w)
                assert any(p)
                for L in parts(p,E):forbid(L,0)
            co=[];peak=0
            for j,tests in enumerate(constraints):
                bad=set()
                for L,b in tests:
                    b^=total(f.mul(co[k],v) for k,v in L[:-1])
                    bad.add(f.div(b,L[-1][1]))
                peak=max(peak,len(bad))
                c=next((v for v in range(f.q) if v not in bad),None)
                if c is None:raise ArithmeticError((i,j,len(bad)))
                co.append(c)
            for L,b in lines:
                x=total(f.mul(co[k],v) for k,v in L)
                assert x
                if b:used.add(f.div(x,b))
            self.stats.append([sum(map(len,constraints)),peak,len(used)-1])
            if i<left:self.left.append(co)
            self.coef.append(co)
        self.left_scale=linear(f,self.left[0],u)
        assert self.left_scale and self.right_scale and not linear(f,self.H2[0],u)
    def allowed(self,i,mask):
        assert self.L<=i<self.g and 0<=mask<1<<len(self.positions[i])
        r=[0]*self.R
        for j,x in enumerate(self.positions[i]):
            if mask>>j&1:r[x]=self.coef[i][x]
        return r

def bits(X):
    V={}
    for x in X:
        while x:
            p=x.bit_length()
            if p not in V:V[p]=x;break
            x^=V[p]
    return len(V)

def verify(R,d,left,right,m):
    c=Flexible(R,d,left,right,m)
    gate=directions(c)
    a=R-d;columns=[];r=random.Random(548+R)
    for i in range(left,c.g):
        J=(c.positions[i]+list(range(a+int(i==left))))[:a+1]
        x=c.kernel(d,tuple(J[:a]),J[-1])
        assert linear(c.f,c.H2[i],x)
        y=linear(c.f,c.H2[i],x)
        v=[c.f.div(c.f.mul(c.coef[i][j],x[j]),y) for j in J if j in c.positions[i]]
        assert bits(v)==len(v);columns.append(v)
    for X,Y in combinations(columns,2):assert bits(X+Y)==len(X)+len(Y)
    assert sum(2**len(x)-1 for x in columns)<=c.f.q-1
    payload=[r.randrange(c.f.q) for i in range(c.info)]
    limits=[1<<len(x) for x in c.positions[left:]]
    old=[0]*right;word=c.encode(payload,old);tests=0
    for new in product(*(range(lim) for lim in limits)):
        z=c.switch(word,old,new)
        assert z==c.encode(payload,new) and z[1:]==word[1:]
        obs=[row[:] for row in z]
        for i in [0,left]:
            for j in range(a+1):obs[i][j]=None
        assert c.recover(obs,new)==payload
        old,word=new,z;tests+=1
    return dict(R=R,d=d,left=left,right=right,bits=m,sufficient_Q=c.theory,gate=gate,
                tests=tests,checks=c.coef,unrestricted=c.H2,charges=c.stats,spaces=columns)
if __name__=='__main__':
    rows=[]
    for R,d,l,g in [(5,3,1,2),(6,4,2,1),(7,5,1,1),(8,5,1,1)]:
        failures=[]
        for m in range(8,17):
            try:u=verify(R,d,l,g,m)
            except ArithmeticError as error:
                failures.append([m,*error.args[0]]);continue
            print(R,d,l,g,m,u['tests'],u['sufficient_Q'],failures,flush=True)
            u['exhausted']=failures;rows.append(u);break
        else:raise AssertionError(R)
    Path('data/greedy_switch.json').write_text(json.dumps(rows,indent=1))
