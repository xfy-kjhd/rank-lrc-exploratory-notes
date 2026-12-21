"""Check the sharp strict read improvement, independently by column ranks."""
from greedy_switch import Flexible
from check_switch import directions
from switch import linear,total
from masks import rank
from itertools import combinations
from pathlib import Path
import json,csv

def bound(d,p,S,T):
    b=(S^T).bit_count()
    s,t,u=S.bit_count(),T.bit_count(),(S|T).bit_count()
    z=min(b,s+1,t+1,(2*u+2)//3)
    C=min(min(p,d)+b,d-1+t)
    return min(C,2*d-1-z),C

def matrix(c,S):
    rows=[sum(c.encode([int(i==j) for j in range(c.info)],[S]),[]) for i in range(c.info)]
    return list(map(list,zip(*rows)))

def example():
    c=Flexible(8,5,1,1,12,[0,1,2,3,4,5,6,8])
    c.coef[1]=[0]*4+[3279,3074,2746,3537]
    tests=directions(c)
    A=matrix(c,3);B=matrix(c,14)
    assert A[4:]==B[4:] and all(x!=y for x,y in zip(A[:4],B[:4]))
    f=c.f
    J=[0,1,2,3,8,9]
    def solves(I):
        X=[A[i] for i in I]
        return rank(f,X)==rank(f,X+B[:4])
    assert solves(J)
    n=0
    for I in combinations(range(16),5):
        assert not solves(I);n+=1
    assert bound(5,4,3,14)==(6,7)
    return dict(checks=c.coef,unrestricted=c.H2,labels=c.X,polynomial=f.mod,gate=tests,
                old=A,new=B,read=J,rejected_five=n,formula=[6,7])
if __name__=='__main__':
    data=example();print(data['polynomial'],data['gate'],data['rejected_five'])
    Path('data/read_witness.json').write_text(json.dumps(data,indent=1))
