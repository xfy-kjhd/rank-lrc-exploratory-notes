"""Compare the base-field criterion with direct divisibility, including repeated roots."""
import json
from math import gcd
from itertools import product
from flint import fq_default_ctx, fq_default_poly_ctx
def check(p,f):
 q=p**f
 K=fq_default_ctx(p,f);P=fq_default_poly_ctx(K);Z=P.gen()
 values=[K(list(t)) for t in product(range(p),repeat=f)]
 count=outside=passed=candidates=0
 for s in range(2,11):
  for R in range(s+1,min(26,4*s+1)):
   if gcd(s,R)!=1:continue
   n=R*s;m=s*(R+1);b=R
   while b%p==0:b//=p
   expected=b==1 and (R-1)%s==0
   good=False
   for h in range(s,m+1):
    if m%h or gcd(h,R)!=1:continue
    powers=list(range(R,0,-h))
    for co in product(values,repeat=len(powers)):
     if co[0].is_zero():continue
     D=sum((Z**i*a for i,a in zip(powers,co)),P.zero())
     candidates+=1
     if ((Z**m-1)%(1-D)).is_zero():
      assert h==s
      good=True
   assert good==expected,(q,s,R)
   count+=1;passed+=good
   if not good:
    H=P([1]*R)
    if all(v%(s//gcd(s,t.degree()))==0 for t,v in H.factor()[1]):outside+=1
 return dict(q=q,pairs=count,divisors_tested=candidates,old_pass=passed,new_only=outside)
if __name__=='__main__':
 if not __debug__:raise RuntimeError("Enable assertions")
 print(json.dumps([check(*p) for p in [(2,1),(3,1),(2,2),(5,1)]],indent=1))

