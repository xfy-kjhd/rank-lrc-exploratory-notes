from storage import *
def test():
    rng=random.Random(5702)
    log=[];rows=[['active_B1','active_B2','weight','all','priority','forced_misses','optimal_all_at_budget']]
    R=[[(a,b) for a in range(4) for b in range(3) if a+b==t] for t in range(6)]
    for t,choices in enumerate(R):
        for p,q in choices:
            inactive=[list(range(p,4)),list(range(4+q,8))]
            # First coordinate of each B column is the cross-zone coupling.
            active=list(range(p))+list(range(4,4+q))
            for trial in range(500):
                u=[rng.randrange(1,256) if i in active else 0 for i in range(8)]
                v=[rng.randrange(256) for i in range(8)]
                H,_=matrix('oneway')
                H[-2][8:]=u;H[-1][8:]=v
                col=transpose(H[-2:]);used=set();ok=True
                for j in range(4):
                    for x,y in combinations(col[4*j:4*j+4],2):
                        a,b=plus(x,y)
                        if a==0:
                            ok &= b!=0 and j>=2
                        else:
                            slope=prod(b,inv(a))
                            ok &= j<2 or slope not in used
                            used.add(slope)
                if ok:break
            assert ok
            G=systematic(H,I)
            assert [i for i,g in enumerate(G[5:]) if any(g[:8])]==[B.index(i+8) for i in active]
            D=ranktab(G)
            out=Counter()
            for Z in range(65536):
                S=65535^Z;w=Z.bit_count()
                a,b=residual(Z,0),residual(Z,2)
                high=D[S|mask(A)]==D[S];allok=D[S]==10
                blocked=sum(max(0,((Z>>8)&mask(L)).bit_count()-1) for L in inactive)
                assert allok==(a+b<=2 and blocked<2)
                assert high==(a==0 or (a==1 and (b<=1 or b==blocked or Z&192==192)) or a==2 and b==0)
                out[w,0]+=allok;out[w,1]+=high;out[w,2]+=int(a+b<=2)-allok
            for w in range(17):
                rows.append([p,q,w,*[out[w,j] for j in range(3)],False])
            log.append(dict(active=active,checks=H,generator=G))
    for r in rows[1:]:
        r[-1]=r[3]==max(z[3] for z in rows[1:] if sum(z[:2])<=sum(r[:2]) and z[2]==r[2])
        if r[2]==5:print(*r)
    writer('frontier',rows)
    Path('data/frontier_matrices.json').write_text(json.dumps(log,indent=1))
if __name__=='__main__':test()
