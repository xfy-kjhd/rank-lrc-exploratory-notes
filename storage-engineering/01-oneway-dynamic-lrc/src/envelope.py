"""Sharp five-erasure envelope. 17 local templates for arbitrary numbers of groups."""
from placement import *
from families import count
from itertools import product
from collections import defaultdict
# Nonzero labels are exponents of r, r^4=r+1, r=152 in the byte field.
# Dots stand for zero. Omit the common anchor (0,0).
raw="""040 .0 .1 .2
110 .5 .b 09
111 .9 .b 09
200 .b 09 90
201 .b 09 8b
202 .9 09 7.
210 .b 09 a4
211 .b 09 2b
213 .9 09 79
300 09 24 8e
301 09 39 e1
302 09 99 7.
310 09 ac b5
311 09 3c ac
313 09 39 79
340 09 b5 c6
346 0. b. c."""
def read(c):return 0 if c=='.' else power(152,int(c,16))
S={read(i) for i in '02369'}
assert len({prod(t,x) for t in [1,read('5'),read('a')] for x in S})==15
def templates():
    for row in raw.splitlines():
        s,*u=row.split();k,t,h=map(int,s);v=C(4-k,2)
        p=sorted([tuple(map(read,c)) for c in u],reverse=True)+[(0,0)]
        assert len(set(p))==4 and dirs(p)<=S and sum(x!=0 for x,y in p)==k,(s,p,dirs(p))
        assert col(p)==t and h==sum(y==w for (x,y),(z,w) in combinations(p,2))
        assert v==sum(x==z for (x,y),(z,w) in combinations(p,2))
        yield (k,t,h,v),p
TEMPLATE=dict(templates());sig=list(TEMPLATE)
def realize(G,labels):
    assert 5*len(labels)+3*G+2<=255 and sig[labels[-1]][0]<=2
    D=set(range(1,256));groups=[]
    for i,j in enumerate([sig.index((3,0,1,0))]+labels):
        c=power(2,5*i)
        assert {prod(c,x) for x in S}<=D
        p=[(x,prod(c,y)) for x,y in TEMPLATE[sig[j]]]
        if not groups:
            a,b=next((a,b) for a,b in combinations(p,2) if a[1]==b[1])
            p=[tuple(plus(u,b)) for u in p if u not in [a,b]]+[tuple(plus(a,b)),(0,0)]
        D.difference_update(prod(c,x) for x in S);groups.append(p)
    groups=[triple(*sorted(D)[i*3:i*3+3]) for i in range(G-1)]+groups
    verify(groups,G,[sig[j][0] for j in labels],False)
    return groups

def reference(G,B0):
    def small(n,forced=False):
        # truncate every multiplication at weight 5
        a=Counter({(0,0):1})
        for j in range(n):
            b=Counter();special=forced and j==0
            for (w,e),r in a.items():
                for i in range(2 if special else 0,min(4,5-w)+1):
                    b[w+i,e+max(0,i-1)]+=r*(C(2,i-2) if special else C(4,i))
            a=b
        return a
    P=small(G,True);f=u=0
    for ((i,a),x),((j,b),y) in product(small(G).items(),small(B0).items()):
        if i+j!=5:continue
        if a+b<=2:f+=x*y
        if a==0 or a==1 and b<=1 or a==2 and b==0:u+=x*y
        elif a==1:u+=P[i,a]*y
    return f,u

def envelope(G,B0):
    assert G>=1 and B0>=1
    f,u=reference(G,B0);g=G+B0
    cur={(0,0,0,0):(0,0)};sizes=[]
    for i in range(B0):
        nxt={}
        for (k,t,h,v),(e,m) in cur.items():
            for j,(x,y,z,w) in enumerate(sig):
                if not i and x==3:continue
                key=k+x,t+y,h+z,v+w
                val=e+h*z+v*w
                if key not in nxt or val<nxt[key][0]:nxt[key]=val,17*m+j
        # Same cumulative k,t,h and smaller v,e is at least as good for every suffix.
        cur={};prev=None
        for key in sorted(nxt):
            if key[:3]!=prev:best=10**30;prev=key[:3]
            if nxt[key][0]<best:cur[key]=nxt[key];best=nxt[key][0]
        sizes.append(len(cur))
    pts={}
    for (k,t,h,v),(e,m) in cur.items():
        pts[k,f-16*C(g-1,2)*t-4*(g-2)*(h+e),u+(6*G-1)*t+2*h]=m
    idx={a:i+1 for i,a in enumerate(sorted({a for k,a,b in pts},reverse=True))}
    tree=[-1]*(len(idx)+1);out=[]
    for k,a,b in sorted(pts,key=lambda x:(x[0],-x[1],-x[2])):
        i=idx[a];r=-1
        while i:r=max(r,tree[i]);i-=i&-i
        if b<=r:continue
        i=idx[a]
        while i<len(tree):tree[i]=max(tree[i],b);i+=i&-i
        m=pts[k,a,b];labels=[]
        for _ in range(B0):m,j=divmod(m,17);labels.append(j)
        out.append((k,a,b,labels))
    return out,sizes

def main():
    rows=[['left','right','active','full','priority','templates_in_order']]
    summary=[]
    for G,B0 in [(1,1),(2,2),(4,4),(8,8),(16,16)]:
        out,sizes=envelope(G,B0)
        if (G,B0)==(2,2):
            old=list(csv.reader(open('data/pareto.csv')))[1:]
            assert sorted([k,a,b] for k,a,b,_ in out)==sorted([int(x) for x in r[:3]] for r in old)
        pick={0,len(out)//2,len(out)-1} if B0>4 else set(range(len(out)))
        for i,(k,a,b,L) in enumerate(out):
            rows.append([G,B0,k,a,b,' '.join(raw.splitlines()[j][:3] for j in L)])
            if i in pick:assert exact(checks(realize(G,L)),4,G)[5]==[a,b]
        f,u=reference(G,B0);g=G+B0
        for j in range(3*B0):
            assert max(b for k,a,b,L in out if k<=j)==u+(6*G-1)*4*B0+12*(j//3)
            assert max(a for k,a,b,L in out if k<=j)==f-(loss(4,g,balanced(4,B0,j))+[0]*6)[5]
        print(G,B0,len(out),sizes[-1],flush=True)
        summary.append(dict(G=G,B=B0,points=len(out),states=sizes,checked=sorted(pick)))
    for t in range(17):
        w=realize(1,[t]*49+[0])
        assert len(w)==51
    writer('envelope',rows)
    Path('data/templates.json').write_text(json.dumps(dict(summary=summary,templates=list(TEMPLATE.values())),indent=1))
if __name__=='__main__':main()
