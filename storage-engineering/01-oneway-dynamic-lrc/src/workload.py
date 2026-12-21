"""Independent incidence reductions, diminishing returns and saturation tests."""
from collections import Counter
from itertools import combinations
from math import comb as C
from pathlib import Path
import json

def missing(groups,p,hA,hB,a):
    # g ordinary groups with sets of erased labels. Permissions never include anchors.
    d=v=0
    for i,e in enumerate(groups):
        d+=max(0,len(e)-a)
        v+=max(0,sum((i,x) not in p for x in e)-a)
    return max(0,d-hA-hB,v-hB)

def edges():
    E=[(0,1),(0,2),(1,2),(0,3),(1,4),(4,5),(2,5)]
    tests=0
    for hA in range(1,6):
        for hB in range(1,5):
            gates=set(range(6,6+max(0,hA-2)))
            fixed=set(range(6+len(gates),6+len(gates)+hB-(hA==1)))
            for u,v in E:
                pairs=gates|fixed|{u,v}
                Z=[{0,1} if i in pairs else set() for i in range(6+len(gates)+hB)]
                for mask in range(1<<(6+len(gates))):
                    marks={i for i in range(6+len(gates)) if mask>>i&1}
                    ok=missing(Z,{(i,1) for i in marks},hA,hB,1)==0
                    want=bool(marks&{u,v}) if hA==1 else (gates|{u,v})<=marks
                    assert ok==want
                    tests+=1
    return tests

def check_marginal():
    tests=0
    for R,a in [(3,1),(4,2)]:
        for A in [1,2]:
            for B in [1,2]:
                # first a labels local; the last label of the last B groups reserved
                U=[(i,x) for i in range(3) for x in range(a,R-int(i>=3-B))]
                # local count vectors represented by #lost fixed and by lost candidate subset
                from itertools import product
                for lost in range(1<<len(U)):
                    erased={U[j] for j in range(len(U)) if lost>>j&1}
                    free=sorted(erased)
                    for fixed in product(*(range(a+1+int(i>=3-B)) for i in range(3))):
                        e=[sum(x==i for x,y in erased)+fixed[i] for i in range(3)]
                        d=sum(max(0,t-a) for t in e)
                        V=[]
                        for p in range(1<<len(free)):
                            rem=e[:]
                            for j,(i,x) in enumerate(free):
                                if p>>j&1:rem[i]-=1
                            V.append(sum(max(0,t-a) for t in rem))
                        for left in range(A+2):
                            N=[max(0,left+d-A-B,v-B) for v in V]
                            for p in range(len(N)):
                                for j,k in combinations([i for i in range(len(free)) if not p>>i&1],2):
                                    x,y,z,w=[N[t] for t in (p,p|1<<j,p|1<<k,p|1<<j|1<<k)]
                                    assert x>=max(y,z) and min(y,z)>=w and x+w>=y+z
                                    if A==1:
                                        for u in range(w,x):
                                            assert int(x>u)+int(w>u)>=int(y>u)+int(z>u)
                                    tests+=1
    return tests

def concentration():
    # Count b=v only above the specified residual threshold, using direct binomial sums.
    tests=0
    for R in range(3,10):
        for a in range(1,R):
            def pair(x,y):
                F=Counter()
                for s in range(R+1):
                    for t in range(R+1):
                        b=max(0,s-a)+max(0,t-a)
                        F[s+t,b]+=C(R if s<=a else x,s)*C(R if t<=a else y,t)
                return F
            for x in range(a+2,R+1):
                for y in range(a,x-1):
                    U=pair(x,y);V=pair(x-1,y+1)
                    for w in range(2*R+1):
                        d=0
                        for b in reversed(range(2*(R-a)+1)):
                            d+=U[w,b]-V[w,b]
                            assert d>=0
                            tests+=1
    return tests

def family():
    out=[]
    for A in range(2,9):
        for B in range(1,9):
            for a in range(max(A,B)+1,1001):
                def term(s):return sum(C(2*a-1,a+i-1)*C(2*a-1,a+s-i-1) for i in range(1,s))
                delta=C(2*a,a+A-2)*term(B+2)-C(2*a,a+A-1)*term(B+1)
                if delta>0:break
            assert delta>0
            out.append([A,B,a,delta])
    return out

if __name__=='__main__':
    z=dict(graph_tests=edges(),marginal_tests=check_marginal(),concentration_tests=concentration(),positive_second_differences=family())
    print(z['graph_tests'],z['marginal_tests'],len(z['positive_second_differences']))
    Path('data/workload.json').write_text(json.dumps(z,indent=1))
