"""Independent parity and direction checks and post-transition recovery."""
import json,random
from math import prod
from pathlib import Path
from itertools import combinations
from switch import Switch,linear,total

def directions(c):
    # Check all allowed local masks as a union. No unforced direction can occur
    # in two different groups, including when both masks change at once.
    used=set();n=tests=planes=0;f=c.f
    for i,d in enumerate(c.D):
        a=c.R-d;local=set()
        choices=range(1<<len(c.positions[i])) if c.L<=i<c.L+c.N else range(1)
        H=c.local[d]
        for mask in choices:
            n+=1
            row=c.left[i] if i<c.L else c.allowed(i,mask)
            active=set(range(c.R)) if i<c.L else {x for j,x in enumerate(c.positions[i]) if mask>>j&1}
            if i>=c.L:
                assert {j for j,x in enumerate(row) if x}==active
                assert all(row[j]==c.allowed(i,choices.stop-1)[j] for j in active)
            lines={}
            for E in combinations(range(c.R),a+1):
                v=c.kernel(d,E[:-1],E[-1])
                assert sum(bool(x) for x in v)==a+1 and all(not linear(f,h,v) for h in H[:a])
                x=linear(f,row,v);y=linear(f,c.H2[i],v)
                assert (x or y) and bool(x)==bool(active.intersection(E))
                slope=f.div(x,y) if y else -1
                lines[E]=slope
                if slope:local.add(slope)
                tests+=1
            for E in combinations(range(c.R),a+2):
                I=E[:a];x,y=E[a:]
                assert (lines[I+(x,)]!=lines[I+(y,)])==bool(active.intersection(E))
                planes+=1
        assert not (local&used)
        used|=local
    return dict(local_masks=n,lines=tests,planes=planes,directions=len(used))
def check(R,t,left,right,N,rounds=20):
    c=Switch(R,t,left,right,N);Q=c.f.q
    gate=directions(c)
    bound=sum(max(d,R-d+2) for d in left);assert bound>Q//2
    rng=random.Random(857+Q+len(left));msg=[rng.randrange(Q) for _ in range(c.info)]
    limits=[1<<len(c.positions[c.L+i]) if i<N else 1 for i in range(len(right))]
    mask=[0]*len(right)
    Y=c.encode(msg,mask)
    cases=[];decisions=0
    for j in range(rounds):
        new=[rng.randrange(lim) for lim in limits]
        if new==mask:new[0]^=1
        Z=c.switch(Y,mask,new)
        assert Z==c.encode(msg,new) and Z[1:]==Y[1:]
        assert not c.syndrome(c.H2,Z) and not c.syndrome(c.rows(new),Z)
        assert [Z[i][s] for i,sites in enumerate(c.positions) for s in sites]==msg
        changed=sum(x!=y for x,y in zip(Z[0],Y[0]))
        assert changed in (0,R-left[0]+1)
        assert all(not linear(c.f,h,B) for d,B in zip(c.D,Z) for h in c.local[d][:R-d])
        # Include one residual in each region, all single-group residual sizes,
        # and several ambiguous joint failures.
        one=rng.randrange(c.L);two=c.L+rng.randrange(len(right))
        extra=[(1,1),(2,0),(0,2),(1,2),(0,3),(2,1),(1,0),(0,0)][j%8]
        lost={i:set(rng.sample(range(R),min(R,R-c.D[i]+v))) for i,v in zip([one,two],extra)}
        if j%3==0:
            other=rng.choice([i for i in range(c.L) if i!=one])
            lost[other]=set(rng.sample(range(R),R-c.D[other]))
        O=Z[:]
        for i,E in lost.items():O[i]=[None if k in E else x for k,x in enumerate(O[i])]
        sol=c.recover(O,new)
        assert c.recover(O,new,True)==sol[:c.important]
        cur=c.nu(lost,new);l=0
        for i,sites in enumerate(c.positions):
            for x in sites:
                if i in lost and x in lost[i]:
                    z=dict(lost);z[i]=lost[i]-{x}
                    assert (sol[l] is not None)==(c.nu(z,new)==cur)
                    decisions+=1
                else:assert sol[l] is not None
                if sol[l] is not None:assert sol[l]==msg[l]
                l+=1
        assert (None not in sol)==(cur==0)
        cases.append(dict(new=new,cost=changed,erased=[[i,sorted(E)] for i,E in lost.items()],
                          unknown=sol.count(None),missing_priority=sol[:c.important].count(None)))
        mask,Y=new,Z
    # Vary one data coordinate on which the two masks disagree through the
    # entire alphabet while all other inputs remain fixed.
    hist=[]
    if Q<=512:
        for p,z in combinations(range(limits[0]),2):
            j=next(j for j in range(len(c.positions[c.L])) if (p^z)>>j&1)
            a=c.allowed(c.L,p);b=c.allowed(c.L,z);k=c.positions[c.L][j]
            delta=total(c.f.mul(a[u]^b[u],Y[c.L][u]) for u in c.positions[c.L] if u!=k)
            eq=sum((delta^c.f.mul(a[k]^b[k],v))==0 for v in range(Q))
            assert eq==1
            hist.append([p,z,eq,Q-eq])
    print(R,Q,c.L,N,c.info,bound,gate,decisions,len(hist),flush=True)
    return dict(R=R,t=t,left=left,right=right,variable=N,Q=Q,information=c.info,lower=bound,
                gate=gate,masks=prod(limits),hist=hist,decisions=decisions,trials=cases)
def main():
    rows=[check(4,3,[3]*46,[3,3],1),check(4,4,[3]*193,[3]*16,16),
          check(8,2,[6]*50,[6],1),check(8,3,[2,3,4,5,6,7]*73+[5]*4,[5],1),
          check(8,4,[6]*3585,[6]*64,64,8)]
    print(sum(len(x['trials']) for x in rows),sum(x['decisions'] for x in rows))
    Path('data/switch.json').write_text(json.dumps(rows,indent=1))
if __name__=='__main__':main()
