"""Reference byte codec. Python integers hold blocks via little endian conversion."""
from storage import *
def apply(F,X):
    n=len(X[0]);out=[]
    for r in F:
        assert len(X)==len(r)
        v=add(int.from_bytes(x.translate(T[a]),'little') for x,a in zip(X,r) if a)
        out.append(v.to_bytes(n,'little'))
    return out
def recover(G,damaged,priority=True):
    """Restore missing message blocks only. Return None if ambiguity remains."""
    Q=[i for i,x in enumerate(damaged) if x is not None]
    O=[i for i in (A if priority else I) if damaged[i] is None]
    if not O:return {}
    if not Q:return None
    F=transform(G,Q,O)
    if any(r is None for r in F):return None
    return dict(zip(O,apply(F,[damaged[i] for i in Q])))
def updates(G,edits,n):
    # XOR deltas by message slot. Coefficients and slot sets known to both ends.
    changed={};traffic=0;raw=0
    for zone in (0,1):
        D=[i for i in edits if i//8==zone];X=[edits[i] for i in D]
        if not D:continue
        for dest in (zone,1-zone):
            O=[j for j in P if j//8==dest]
            F=transpose(restrict([G[I.index(i)] for i in D],O))
            if dest==zone:Y=apply(F,X)
            else:
                E,p=elim(F,len(D));basis_rows=E[:len(p)]
                packets=apply(basis_rows,X)
                payload=b''.join(packets);traffic+=len(payload)
                raw+=n*sum(any(r) for r in F)
                if not packets:continue
                Y=apply(restrict(F,p),[payload[j:j+n] for j in range(0,len(payload),n)])
            for j,b in zip(O,Y):changed[j]=bytes(i^k for i,k in zip(changed.get(j,bytes(n)),b))
    return changed,traffic,raw
def main():
    n=4096;r=random.Random(923)
    g=json.load(open('data/generators.json'))
    for item in json.load(open('data/pareto_matrices.json')):
        if item['priority']==4212:g['reverse3']=item['generator']
    rows=[['scheme','pct_ordinary','batch','trial','payload_bytes','unaggregated_bytes','changed_parities']]
    for name,G in g.items():
        rng=random.Random(111)
        for pct in [0,10,50,90,100]:
            for b in (1,4,16):
                for rep in range(40):
                    D=sorted({rng.choice(B if rng.randrange(100)<pct else A) for _ in range(b)})
                    edits={i:r.randbytes(n) for i in D}
                    v,t,raw=updates(G,edits,n)
                    word=apply(transpose(G),[edits.get(i,bytes(n)) for i in I])
                    assert all(word[j]==v.get(j,bytes(n)) for j in P)
                    rows.append([name,pct,b,rep,t,raw,sum(any(word[j]) for j in P)])
        for _ in range(50):
            message=[r.randbytes(100) for i in I];word=apply(transpose(G),message)
            Z=r.sample(U,r.randrange(1,10))
            for a in (True,False):
                out=recover(G,[None if i in Z else x for i,x in enumerate(word)],a)
                S=[i for i in U if i not in Z]
                assert (out is not None)==(rank(restrict(G,S))==rank(restrict(G,S+(A if a else I))))
                if out is not None:assert all(word[i]==out[i] for i in (A if a else I) if i in Z)
    writer('wire',rows)
    print(len(rows)-1,'simulated 4 KiB batches checked')
if __name__=='__main__':main()
