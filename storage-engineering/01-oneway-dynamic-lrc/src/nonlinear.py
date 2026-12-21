"""Nonadditive XOR example and counting checks for the two-pool alphabet theorem."""
from collections import Counter
from pathlib import Path
from itertools import combinations,product
import json

def gf4x(a):
    return (0,2,3,1)[a&3] | ((0,2,3,1)[a>>2]<<2)
def word(a,b,c,d):
    # Two F4 layers. The low layer determines the offset in the upper layer.
    p=gf4x(a)^gf4x(gf4x(b))^(4 if a&3==3 else 0)
    r=a^b^gf4x(c)^gf4x(gf4x(d))
    return a|b<<4|p<<8|(a^b^p)<<12|c<<16|d<<20|r<<24|(c^d^r)<<28

def nu(m):
    a=max((m&15).bit_count()-1,0)
    b=max((m>>4).bit_count()-1,0)
    return max(0,a+b-2,b-1)
def main():
    words=[word(*x) for x in product(range(16),repeat=4)]
    assert len(set(words))==65536
    assert word(1,0,0,0)^word(2,0,0,0)!=word(3,0,0,0)
    assert word(0,0,0,0)==0
    assert all((x^(x>>4)^(x>>8)^(x>>12))&0x000f000f==0 for x in words)
    rows=[]
    for z in range(256):
        mask=sum(15<<(4*j) for j in range(8) if not z>>j&1)
        c=Counter(x&mask for x in words)
        assert len(c)==16**(4-nu(z)) and set(c.values())=={16**nu(z)}
        pairs={(x&mask,x&255) for x in words}
        counts=Counter(x for x,y in pairs)
        assert len(c)==len(counts) and set(counts.values())=={16**(nu(z)-nu(z&~3))}
        rows.append([z,len(c),next(iter(c.values())),next(iter(counts.values()))])
    # Single XOR equation on four entries. The two cross partitions cannot
    # both be valid unless the active/active and inactive/inactive split works.
    overlap=[]
    for q in [4,8,16,32,64]:
        bins=Counter()
        for a,b,c in product(range(1,q),repeat=3):
            d=a^b^c
            if not d:continue
            k=int(a==c and b==d)+int(a==d and b==c)
            if k==2:assert a==b==c==d
            if a!=b:assert k<=1
            bins[k]+=1
        assert bins[2]==q-1
        overlap.append([q,*[bins[i] for i in range(3)]])
    # Count disjoint neighbor sets in the actual nonadditive code.
    # The first three edges share a left endpoint, the last is a forced right edge.
    C=set(words);seen=set()
    for i,j in [(0,1),(0,2),(0,3),(4,5)]:
        block={x^(d<<(4*i))^(d<<(4*j)) for x in words for d in range(1,16)}
        assert len(block)==len(words)*15 and not block&C and not block&seen
        seen.update(block)
    print(len(words),len(rows),len(seen),overlap[-1])
    Path('data/nonlinear.json').write_text(json.dumps(dict(fibers=rows,overlap=overlap,neighbors=len(seen)),separators=(',',':')))
if __name__=='__main__':main()
