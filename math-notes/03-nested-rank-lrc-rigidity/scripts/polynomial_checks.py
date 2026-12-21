"""Cross-check ordinary polynomial identities separately from the encoder."""
from flint import fq_default_ctx,fq_default_poly_ctx
from math import gcd
from itertools import combinations,product
import json
def factors(n):
 for j in range(2,n+1):
  if n%j==0:
   yield j
   while n%j==0:n//=j
def order(q,p):
 t,b=1,q%p
 while b!=1:t,b=t+1,b*q%p
 return t
def run(p,f):
 q=p**f;K=fq_default_ctx(p,f);P=fq_default_poly_ctx(K);x=P.gen()
 tests=passed=0
 for R in range(q+3,70):
  ds=[(u.degree(),v) for u,v in P([1]*R).factor()[1]]
  b=R
  while b%p==0:b//=p
  for s in range(q+2,R):
   if gcd(s,R)!=1:continue
   fac=all(v%(s//gcd(s,e))==0 for e,v in ds)
   arith=(R//b-1)%s==0 and all(order(q,a)%s==0 for a in factors(b))
   assert fac==arith
   tests+=1;passed+=fac
 # separate small exhaustive check of the codimension-one obstruction
 # For G(0)=1, G'(0)!=0, the identity determines L one coefficient at a time.
 vals=[K(list(d)) for d in product(range(p),repeat=f) if any(d)]
 seen=0
 if q<=9:
  for c in range(2,q):
   for roots in combinations(vals,c):
    G=P.one()
    for b in roots:G*=P.one()-x*(K.one()/b)
    if G[1].is_zero():continue
    L=P.zero()
    for R in range(1,27):
     L+=x**R*((K.one()-G(L)[R])/G[1])
     if R<3 or c*(R-1)<=q+1 or L.degree()!=R:continue
     assert G(L)!=P([1]*(c*R+1))
     seen+=1
 return dict(q=q,norm_tests=tests,passed=passed,composition_tests=seen)
def outside():
 K=fq_default_ctx(2,6);P=fq_default_poly_ctx(K);x=P.gen()
 L=x*(x-1)**3;G=1+x+x**5
 assert G(L)==P([1]*21) and len(G.roots())==5
 return dict(q=64,c=5,R=4,h=3,groups=15,split=True)
if __name__=='__main__':
 if not __debug__:raise RuntimeError('Enable assertions')
 print(json.dumps(dict(tests=[run(*x) for x in [(2,1),(3,1),(2,2),(5,1),(7,1),(2,3),(3,2),(11,1),(2,4)]],outside=outside()),indent=1))

