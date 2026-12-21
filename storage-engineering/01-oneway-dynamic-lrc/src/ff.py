"""Binary tower arithmetic. Least significant byte = constant coefficient."""
from functools import reduce
from operator import xor
def add(xs):return reduce(xor,xs,0)
def carry(x,y,poly=285):
    v=0
    while y:
        if y&1:v^=x
        x<<=1
        if x>=256:x^=poly
        y>>=1
    return v
T=[bytes(carry(i,j) for j in range(256)) for i in range(256)]
assert all(len(set(t))==256 for t in T[1:])
def prod(a,b):
    if not a or not b:return 0
    if a==1:return b
    if b==1:return a
    d=max(a,b).bit_length()
    if d<=8:return T[a][b]
    m=1<<(d-1).bit_length()-1
    a1,b1=a>>m,b>>m
    a0,b0=a^(a1<<m),b^(b1<<m)
    p=prod(a0,b0)
    return p^prod(32<<(m-8),prod(a1,b1))^((prod(a0^a1,b0^b1)^p)<<m)
def power(a,i):
    v=1
    while i:
        if i&1:v=prod(a,v)
        a=prod(a,a)
        i>>=1
    return v
def fr(a,i,m):
    for _ in range(i%m):a=prod(a,a)
    return a
def inv(a):
    assert a
    if a<256:return T[a].index(1)
    m=1<<(a.bit_length()-1).bit_length()-1
    x=a^(a>>m)
    return prod(x,inv(prod(a,x)))
def transpose(X):return list(map(list,zip(*X)))
def dot(x,y):
    assert len(x)==len(y)
    return add(prod(a,b) for a,b in zip(x,y))
def mv(M,x):return [dot(r,x) for r in M]
def mm(M,N):
    L=transpose(N)
    return [mv(L,x) for x in M]
def eye(n):return [[int(i==j) for i in range(n)] for j in range(n)]
def elim(M,n):
    A=[list(x) for x in M];p=[]
    for j in range(n):
        r=len(p)
        i=next((i for i in range(r,len(A)) if A[i][j]),None)
        if i is None:continue
        p.append(j);A[r],A[i]=A[i],A[r]
        u=inv(A[r][j])
        A[r]=[prod(x,u) for x in A[r]]
        for i,row in enumerate(A):
            if i!=r and row[j]:
                v=row[j]
                A[i]=[x^prod(v,y) for x,y in zip(row,A[r])]
    return A,p
def solve(M,b,n):
    A,p=elim([row+[v] for row,v in zip(M,b)],n)
    if any(r[-1] for r in A[len(p):]):return None
    v=[0]*n
    for i,j in enumerate(p):v[j]=A[i][-1]
    return v
def ker(M,n):
    X,p=elim(M,n);res=[]
    for j in range(n):
        if j in p:continue
        v=[0]*n;v[j]=1
        for i,k in enumerate(p):v[k]=X[i][j]
        res.append(v)
    return res
def rank(M):return len(elim(M,len(M[0]))[1]) if M else 0
def restrict(M,I):return [[x[i] for i in I] for x in M]
def systematic(H,I):
    N=len(H[0]);P=[i for i in range(N) if i not in I]
    A,p=elim(restrict(H,P+I),len(P))
    assert len(p)==len(P)==len(H)
    G=transpose(eye(len(I)))
    for j in P:G.insert(j,A[P.index(j)][len(P):])
    G=transpose(G)
    assert not any(map(any,mm(G,transpose(H))))
    return G
def pack(x,e):return sum(a<<(e*i) for i,a in enumerate(x))
def digits(x,m,e):return [(x>>i)&((1<<e)-1) for i in range(0,m,e)]
def basis(xs,m,e):
    A,p=elim([digits(x,m,e) for x in xs],m//e)
    return [pack(r,e) for r in A[:len(p)]]
def moore(x,n,m,e=1):return [[fr(v,e*i,m) for v in x] for i in range(n)]
def plus(x,y):
    assert len(x)==len(y)
    return [a^b for a,b in zip(x,y)]
def embed_solve(M,b,m,e):
    rows=[];rhs=[]
    for row,v in zip(M,b):
        rows+=transpose([digits(a,m,e) for a in row])
        rhs+=digits(v,m,e)
    return solve(rows,rhs,len(M[0]))
