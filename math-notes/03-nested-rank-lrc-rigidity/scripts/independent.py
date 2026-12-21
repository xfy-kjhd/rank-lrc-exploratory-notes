"""Check the binary family and two further examples using Python integers only."""
from pathlib import Path
import json
from functools import lru_cache
from itertools import chain
def pack(xs):return sum(v<<j for j,v in enumerate(xs))
def flat(A):return list(chain.from_iterable(A))
def brank(vs):
 d={}
 for x in vs:
  while x:
   j=x.bit_length()
   if j in d:x^=d[j]
   else:d[j]=x;break
 return len(d)
def gcd(a,b):
 while b:
  while a and a.bit_length()>=b.bit_length():a^=b<<(a.bit_length()-b.bit_length())
  a,b=b,a
 return a
def audit(o,name,step=1):
 P=pack(o['modulus']);m=P.bit_length()-1
 def mul(a,b):
  y=0
  while b:
   if b&1:y^=a
   a<<=1;b>>=1
   if (a>>m):a^=P
  return y
 @lru_cache(None)
 def sq(x):return mul(x,x)
 def fr(x,n):
  for _ in range(n):x=sq(x)
  return x
 def inv(x):
  assert x
  y=x
  for _ in range(m-2):y=mul(sq(y),x)
  return sq(y)
 assert fr(2,m)==2
 for d in range(1,m):
  if m%d==0:assert gcd(P,fr(2,d)^2)==1
 if name in ('prime','composite'):
  E=list(map(pack,o['E']));W=list(map(pack,o['W']));R=o['R'];s=o['s'];a=[pack(o['alpha']),1] if name=='prime' else list(map(pack,o['A']))
  assert len(E)==brank(E)==s and len(W)==brank(W)==R
  assert all(fr(x,s)==x for x in E+a)
  assert (len(a)-1)*s+1==R and a[-1]!=0
  def T(x):
   y=0
   for i,c in enumerate(a):
    if c:y^=mul(c,fr(x,1+i*s))
   return y
  assert all(T(x)==x for x in W)
  U=[[mul(b,v) for v in W] for b in E]
  X=flat(U)
  assert all(mul(T(z),b)==mul(fr(b,R),z) for b,V in zip(E,U) for z in V)
  if name=='composite':
   assert len(o['G'])==o['k']
   for j,row in enumerate(o['G']):
    i,h=divmod(j,o['r'])
    assert [fr(mul(fr(b,i*R),w),h) for b in E for w in W]==list(map(pack,row))
 else:
  U=[list(map(pack,v)) for v in o[name]];R=len(U[0]);X=flat(U)
  if name=='groups':
   labels=list(map(pack,o['labels']))
   assert len(set(labels))==4 and fr(labels[0],2)!=labels[0]
   assert all(fr(y^labels[0],2)==(y^labels[0]) for y in labels)
   assert all(fr(z,3)^sq(z)==mul(c,z) for c,V in zip(labels,U) for z in V)
  else:
   labels=list(map(pack,o['labels']))
   assert len(labels)==len(U)==6
   assert all(fr(z,8)^fr(z,2)==mul(c,z) for c,V in zip(labels,U) for z in V)
   assert all(fr(c,6)==c for c in labels)
   assert {mul(c,mul(fr(c,2),fr(c,4))) for c in labels}==set(map(pack,o['norms']))
  if step==2:
   omega=next(x for x in map(pack,o['norms']) if x!=1)
   assert sq(omega)^omega==1
   assert brank(X+[mul(x,omega) for x in X])==2*len(X)
 assert brank(X)==len(X)
 # At each row degree iR+h, apply the subspace polynomial for the first i groups.
 # Check scalar restrictions at layer boundaries, and construct distance witnesses.
 Y=X[:];status=[];count=0
 for i,V in enumerate(U):
  good=all(all(mul(Y[j*R+k],Z[0])==mul(Y[j*R],Z[k]) for k in range(R)) for j,Z in enumerate(U))
  status.append(good)
  for h in range(R):
   if h<R-1:
    wt=brank(Y) if step==1 else brank(Y+[mul(x,omega) for x in Y])//2
    assert wt==len(X)-i*R-h
    count+=1
   x=Y[i*R+h]
   assert x
   c=mul(fr(x,step),inv(x))
   Y=[fr(y,step)^mul(c,y) for y in Y]
 assert not any(Y)
 assert status==([True,True,True,False] if name=='groups' else [True]*len(U))
 return dict(q=2**step,m=m//step,R=R,n=len(X),scalar_tests=status,annihilator_image_ranks=count)
def read(name):return json.loads(Path(name+'.json').read_text())
if __name__=='__main__':
 assert __debug__,'Assertions must be enabled'
 data=[audit(read('binary120'),'composite'),audit(read('composite'),'composite'),audit(read('sharp'),'groups')]
 print(json.dumps(data,indent=1))
