"""Changing ordinary write permissions while keeping the ordinary code fixed.
Each group has local parities first, then the reserved symbol if applicable,
then data. Each mask entry is a bitset on the right group's data in that order.
Binary log tables, reference implementation limited to <=16 bits.
"""
from itertools import combinations,product
from functools import lru_cache
from pathlib import Path
import json,random
from masks import power,basislabels,moments,field,total

def linear(f,c,v):
    assert len(c)==len(v)
    return total(f.mul(a,b) for a,b in zip(c,v))
def axpy(f,u,a,v):
    return [x^f.mul(a,y) for x,y in zip(u,v)]
def space(X):
    S=[0]
    for v in X:S+=[x^v for x in S]
    return S

def graphs(f,e,t,w,N):
    # Coordinates of D in K and D' are aligned by the minimal polynomial.
    R=1<<e;L=basislabels(f,e);d=t-w
    g=field(e*d);J=basislabels(g,e)
    low=L.index(f.pw(L[2],e))
    root=next(y for y in J if y and g.pw(y,e)==total(power(g,y,i) for i in range(e) if low>>i&1))
    T=space([power(g,root,i) for i in range(e)])
    assert len(set(T))==R
    def fold(k,z):return linear(k,z,[power(k,2,i) for i in range(len(z))])
    # Map the second summand D' into the high t-w coordinates of U.
    embed={fold(g,[T[i] for i in I]):fold(f,[0]*w+[L[i] for i in I])
           for I in product(range(R),repeat=d)}
    assert len(embed)==g.q
    for c in range(N):
        yield [power(f,2,i)^embed[g.mul(c,power(g,2,i))] for i in range(w)]

class Switch:
    def __init__(self,R,t,left,right,variable=None):
        assert R>=4 and R&(R-1)==0 and left and right
        self.L=len(left);self.R=R;self.t=t
        self.D=list(left)+list(right);self.g=len(self.D)
        assert all(2<=d<R for d in self.D)
        N=self.N=len(right) if variable is None else variable
        assert 1<=N<=len(right)
        e=R.bit_length()-1;self.m=e*(t+1)
        if self.m>16:raise ValueError('small-field reference')
        w=self.w=max([2]+[min(d-int(i==0),1+(R-d+1)//2) for i,d in enumerate(right[:N])])
        f=self.f=field(self.m);X=self.X=basislabels(f,e)
        if t>=2*w:
            assert N<=R**(t-w)
            self.embedding=list(graphs(f,e,t,w,N))
            rho=power(f,2,w)
            deny=set()
        else:
            assert t>=w and N==1
            self.embedding=[[power(f,2,i) for i in range(w)]]
            rho=power(f,2,t)
            deny={f.mul(rho,x) for x in X}
        # Representatives with zero constant coefficient.
        C=(linear(f,B,[2**j for j in range(1,t+1)])
           for B in product(X,repeat=t) if B[-1])
        tags=[b for b in C if b not in deny]
        assert self.L<=len(tags)+1
        self.positions=[];self.local={};self.left=[];self.H2=[]
        self.first=[0,self.L]
        for i,d in enumerate(self.D):
            a=R-d
            if d not in self.local:self.local[d]=moments(f,X,a+2)
            H=self.local[d];F,G=H[a:a+2]
            self.positions.append(list(range(a+int(i in self.first),R)))
            if not i:
                v=self.kernel(d,tuple(range(a)),a)
                c=f.div(linear(f,G,v),linear(f,F,v))
                self.left.append([f.mul(rho,x) for x in F])
                self.H2.append(axpy(f,G,c,F))
            else:
                self.H2.append(F)
                if i<self.L:self.left.append(axpy(f,G,tags[i-1],F))
        self.info=sum(map(len,self.positions))
        self.important=sum(map(len,self.positions[:self.L]))
        self.units=[self.kernel(self.D[i],tuple(range(R-self.D[i])),R-self.D[i]) for i in self.first]
        self.left_scale=linear(f,self.left[0],self.units[0])
        self.right_scale=linear(f,self.H2[self.L],self.units[1])
        assert self.left_scale and self.right_scale and not linear(f,self.H2[0],self.units[0])
    @lru_cache(None)
    def kernel(self,d,J,k):
        # Unit at k, other support in the a-element tuple J.
        f=self.f;X=self.X;S=J+(k,);v=[0]*self.R
        for i in S:
            z=1
            for j in S:
                if i!=j:z=f.mul(z,X[i]^X[j])
            v[i]=f.div(1,z)
        return [f.div(x,v[k]) for x in v]
    @lru_cache(None)
    def allowed(self,i,mask):
        assert self.L<=i<self.g and 0<=mask<1<<len(self.positions[i])
        if not mask:return [0]*self.R
        f=self.f;d=self.D[i];a=self.R-d
        W=self.embedding[i-self.L]
        u=1+(a+1)//2;r=[0]*self.R
        for j,x in enumerate(self.positions[i]):
            if not (mask>>j&1):continue
            if len(self.positions[i])<=u:r[x]=W[j]
            else:r[x]=linear(f,W[:u],[f.div(power(f,self.X[x],b),self.X[x]) for b in range(u)])
        return r
    def rows(self,mask):
        assert len(mask)==self.g-self.L and not any(mask[self.N:])
        return self.left+[self.allowed(self.L+j,k) for j,k in enumerate(mask)]
    def syndrome(self,row,Y):return total(linear(self.f,a,x) for a,x in zip(row,Y))
    def encode(self,message,mask):
        assert len(message)==self.info and all(0<=v<self.f.q for v in message)
        Y=[];source=iter(message);R=self.R;f=self.f
        for i,d in enumerate(self.D):
            B=[0]*R
            for x in self.positions[i]:
                B=axpy(f,B,next(source),self.kernel(d,tuple(range(R-d)),x))
            Y.append(B)
        e=f.div(self.syndrome(self.H2,Y),self.right_scale)
        Y[self.L]=axpy(f,Y[self.L],e,self.units[1])
        e=f.div(self.syndrome(self.rows(mask),Y),self.left_scale)
        Y[0]=axpy(f,Y[0],e,self.units[0])
        return Y
    def switch(self,Y,old,new):
        # Copy-on-write. Unchanged groups can be shared.
        assert len(old)==len(new)==self.g-self.L and not any(new[self.N:])
        delta=0
        for i,(x,y) in enumerate(zip(old,new),self.L):
            if x==y:continue
            A=self.allowed(i,x);B=self.allowed(i,y)
            delta^=total(self.f.mul(A[j]^B[j],Y[i][j]) for j in self.positions[i] if A[j]!=B[j])
        Z=Y[:];Z[0]=axpy(self.f,Y[0],self.f.div(delta,self.left_scale),self.units[0])
        return Z
    def recover(self,observed,mask,priority=False):
        # Fill a local particular solution and keep a basis for each remaining freedom.
        R=self.R;f=self.f;Y=[];cols=[];changes=[];row=self.rows(mask)
        for i,(d,block) in enumerate(zip(self.D,observed)):
            a=R-d;E=[j for j,v in enumerate(block) if v is None]
            if not E:Y.append(block);continue
            V=[j for j,v in enumerate(block) if v is not None]
            J=tuple((E+V)[:a]);B=[0]*R
            for j in V:
                if j not in J:B=axpy(f,B,block[j],self.kernel(d,J,j))
            Y.append(B)
            for j in E[a:]:
                v=self.kernel(d,J,j)
                cols.append((linear(f,row[i],v),linear(f,self.H2[i],v)))
                changes.append((i,v))
        rhs=[self.syndrome(r,Y) for r in [row,self.H2]]
        m=len(cols);M=[[v[i] for v in cols]+[rhs[i]] for i in range(2)]
        piv={}
        for x in M:
            for j,y in sorted(piv.items()):
                if x[j]:x=axpy(f,x,x[j],y)
            j=next((j for j,v in enumerate(x[:-1]) if v),None)
            if j is None:
                if x[-1]:raise ValueError('inconsistent observation')
            else:piv[j]=[f.div(v,x[j]) for v in x]
        active={}
        for j,(i,v) in enumerate(changes):active.setdefault(i,[]).append((j,v))
        ans=[]
        for i,sites in enumerate(self.positions):
            if priority and i>=self.L:break
            for j in sites:
                if i not in active or observed[i][j] is not None:
                    ans.append(Y[i][j]);continue
                x=[0]*m+[Y[i][j]]
                for b,z in active[i]:x[b]=z[j]
                for b,y in sorted(piv.items()):
                    if x[b]:x=axpy(f,x,x[b],y)
                ans.append(None if any(x[:-1]) else x[-1])
        return ans
    def nu(self,z,mask):
        t=v=0;R=self.R
        for i,E in z.items():
            a=R-self.D[i];t+=max(0,len(E)-a)
            if i>=self.L:
                k=mask[i-self.L]
                v+=max(0,len(E)-a-sum(x in E and (k>>j)&1 for j,x in enumerate(self.positions[i])))
        return max(0,t-2,v-1)
