"""Exact exhaustive byte recovery and traffic accounting. Run from package root."""
import sys, json, csv, math,random
from pathlib import Path
from itertools import combinations
from collections import Counter
from ff import *
U=list(range(16));P=[3,7,11,15,6,14];I=[i for i in U if i not in P]
A=I[:5];B=I[5:];loc=[[int(i//4==j) for i in U] for j in range(4)]
def mask(I):return sum(1<<i for i in I)
def inds(m):return [i for i in U if m>>i&1]
def xorlab(i):return (i%4)<<(2*(i//4))
def matrix(name):
    beta=[xorlab(i) for i in U]
    H=loc+[[v if i<8 or name=='both' else 0 for i,v in enumerate(beta)],
           [prod(v,v) if i>=8 or name=='oneway' or name=='both' else 0 for i,v in enumerate(beta)]]
    if name=='copy':H[-1]=[int(i in (0,14)) for i in U]
    if name=='sparse':H[-1][0]=1
    return H,systematic(H,I)
def ranktab(G):
    V=transpose(G); D=bytearray(65536)
    def rec(start,m,p):
        D[m]=len(p)
        for k in range(start,16):
            v=V[k];q=p
            for j in range(10):
                if not v[j]:continue
                if j not in p:
                    q=dict(p);w=inv(v[j]);q[j]=[T[w][a] for a in v]
                    break
                u=T[v[j]];v=[a^u[b] for a,b in zip(v,p[j])]
            rec(k+1,m|(1<<k),q)
    rec(0,0,{})
    return D
def residual(Z,j):return sum(max(0,((Z>>(4*g))&15).bit_count()-1) for g in range(j,j+2))
def plan(G,S,W,D,remote_first=False):
    best=(100,100,0);m=S
    while True:
        r=m.bit_count();t=(m>>8).bit_count()
        score=(t,r,m) if remote_first else (r,t,m)
        if score<best and D[m|W]==D[m]:best=score
        if m==0:break
        m=(m-1)&S
    assert best[0]!=100
    return best[2]
def transform(G,Q,O):
    return [solve(restrict(G,Q),r,len(Q)) for r in transpose(restrict(G,O))]
def writer(name,rows):
    with open('data/'+name+'.csv','w',newline='') as f:csv.writer(f).writerows(rows)
def main():
    old=json.load(open('reference/storage.json'))
    schemes=['split','oneway','both','sparse','copy']
    stats=[['scheme','erasures','patterns','priority','all','both_yes','A_only_vs_both','both_only_vs_A']]
    faults=[['scheme','model','p_priority','p_all','p_priority_failure','p_all_failure']]
    reads=[['scheme','target','count','mean_inputs','mean_remote_at_min','mean_min_remote','blocks_per_missing']]
    batch=[['scheme','ordinary_share','batch','parity_slots','remote_slots','aggregated_blocks','KB_at_4KiB','count']]
    plans=[];proof={};Gs={}
    for name in schemes:
        H,G=matrix(name);Gs[name]=G
        if name in old:
            assert old[name]['generator']==G and old[name]['checks']==H
        D=ranktab(G);ok=[0]*65536;allok=[0]*65536
        for Z in range(65536):
            S=65535^Z
            ok[Z]=int(D[S|mask(A)]==D[S]);allok[Z]=int(D[S]==10)
            a,b=residual(Z,0),residual(Z,2)
            if name=='oneway':
                assert ok[Z]==(a<=1 or a==2 and not b)
                assert allok[Z]==(a+b<=2 and b<=1)
            if name=='both':assert allok[Z]==(a+b<=2)
            if name=='split':assert ok[Z]==(a<=1) and allok[Z]==(a<=1 and b<=1)
        proof[name]=(ok,allok)
        for model in ['iid01','iid10','Ahot','Bhot','one_group','one_group_plus1','one_zone','Azone','Bzone','one_per_group','aligned_pair','striped_rack']:
            p=[]
            for Z in range(65536):
                a=(Z&255).bit_count();b=Z.bit_count()-a
                g=[(Z>>(4*i)&15).bit_count() for i in range(4)]
                if model in ('iid01','iid10','Ahot','Bhot'):
                    x,y=dict(iid01=(.01,.01),iid10=(.1,.1),Ahot=(.2,.02),Bhot=(.02,.2))[model]
                    v=x**a*(1-x)**(8-a)*y**b*(1-y)**(8-b)
                elif model=='one_group':v=int(max(g)==4 and a+b==4)
                elif model=='one_group_plus1':v=int(max(g)==4 and a+b==5)
                elif model=='one_zone':v=int(Z in (255,65280))
                elif model=='Azone':v=int(Z==255)
                elif model=='Bzone':v=int(Z==65280)
                elif model=='one_per_group':v=int(min(g)==max(g)==1)
                elif model=='aligned_pair':v=int(Z in [0x1111*((1<<i)+(1<<j)) for i,j in combinations(range(4),2)])
                else:v=int(Z in [0x1111<<i for i in range(4)])
                if v:p.append((Z,v))
            d=math.fsum(v for Z,v in p);fn=[math.fsum(v for Z,v in p if not f[Z])/d for f in (ok,allok)]
            faults.append([name,model,1-fn[0],1-fn[1],*fn])
        for target in ['priority','all']:
            R=[]
            for E in combinations(U,5):
                Z=mask(E);W=Z&mask(A if target=='priority' else I)
                if W and (ok if target=='priority' else allok)[Z]:
                    m=plan(G,65535^Z,W,D)
                    n=plan(G,65535^Z,W,D,True)
                    R.append([m.bit_count(),(m>>8).bit_count(),(n>>8).bit_count(),W.bit_count()])
            a,b,c,d=map(sum,zip(*R));reads.append([name,target,len(R),a/len(R),b/len(R),c/len(R),a/d])
        def put(case,Q,O,F,delta=0):
            assert all(f is not None for f in F)
            assert mm(F,transpose(restrict(G,Q)))==transpose(restrict(G,O)) if not delta else True
            plans.append([name,case,delta,len(Q),len(O),*Q,*O,*sum(F,[])])
        put('encode',I,P,transpose(restrict(G,P)))
        for i in I:
            O=[j for j in P if G[I.index(i)][j]]
            put('delta'+str(i),[i],O,[[G[I.index(i)][j]] for j in O],1)
        for case,E,O in [('local',[0],[0]),('A2',[0,1],[0,1]),('A3',[0,1,2],[0,1,2]),('full',[0,1,8,9],[0,1,8,9]),('A2_B3',[0,1,8,9,10],[0,1])]:
            S=65535^mask(E)
            if D[S]!=D[S|mask(O)]:continue
            Q=inds(plan(G,S,mask(O),D))
            put(case,Q,O,transform(G,Q,O))
        for bsz in [1,4,16]:
            for p in [0,.1,.5,.9,1.]:
                # Occupancy DP over distinct data positions. Independent nonzero symbolic deltas.
                states={0:1.}
                for j in range(bsz):
                    nxt=Counter()
                    for z,v in states.items():
                        for i in range(10):nxt[z|1<<i]+=v*(p if i>=5 else 1-p)/5
                    states=nxt
                means=[0.,0.,0.]
                for z,v in states.items():
                    L=[G[i] for i in range(10) if z>>i&1]
                    means[0]+=v*sum(any(g[j] for g in L) for j in P)
                    for u in [0,1]:
                        C=restrict([G[i] for i in range(10) if z>>i&1 and i//5==u],[j for j in P if j//8!=u])
                        means[1]+=v*sum(map(any,transpose(C)))
                        means[2]+=v*rank(C)
                batch.append([name,p,bsz,*means,4*means[2],len(states)])
        print('checked',name,flush=True)
    for name,(o,f) in proof.items():
        for e in range(17):
            Z=[mask(j) for j in combinations(U,e)];b=proof['both'][0]
            r=[e,len(Z),sum(o[i] for i in Z),sum(f[i] for i in Z)]
            if name in old:assert r==old[name]['erasure_total_priority_all'][e]
            stats.append([name,*r,sum(o[i]*b[i] for i in Z),sum(o[i]*(1-b[i]) for i in Z),sum((1-o[i])*b[i] for i in Z)])
    writer('exact',stats);writer('faults',faults);writer('reads',reads);writer('updates',batch)
    Path('data/plans.txt').write_text(''.join(' '.join(map(str,p))+'\n' for p in plans))
    Path('data/generators.json').write_text(json.dumps(Gs,indent=1))
if __name__=='__main__':main()
