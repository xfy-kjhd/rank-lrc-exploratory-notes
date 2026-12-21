"""Audit transition coverage, directed plan sizes, and timing statistics."""
import csv,statistics as st,sys
from collections import defaultdict
from pathlib import Path
from read_gate import bound
def stats(folder,write=False):
    read=lambda f:list(csv.DictReader((folder/f).open()))
    plans=read('switch_reads.csv')
    assert len(plans)==240
    seen=set();same=0;cert=0
    for row in plans:
        i,j=map(int,[row['old'],row['new']]);seen.add((i,j))
        d=(i^j).bit_count()
        assert i!=j and 0<=i<16 and 0<=j<16 and int(row['distance'])==d
        assert int(row['delta'])==3+d and int(row['rebuild'])==4+j.bit_count()
        low,C=bound(5,3,i,j)
        selected=set(map(int,row['selected'].split()))
        assert selected<=set(range(14)) and len(selected)==int(row['minread'])==C and int(row['choices'])>=1
        cert+=low==C;same+=C==3+d
    assert len(seen)==240
    print('directed',len(seen),'delta optimal',same,'bounds agree',cert)
    samples=read('switch_time.csv');tim=defaultdict(list);seen=set()
    for row in samples:
        n,r,s,t,k,c,v=(int(row[x]) for x in ('bytes','round','first','last','order','cycles','ns'))
        assert n in (4096,1048576) and 0<=r<(15 if n==4096 else 6)
        assert c==(32 if n==4096 else 1) and 0<=k<3 and 0<=min(s,t)<max(s,t)<16
        assert (s>t)==(r%2==1) and row['method']==['delta','rebuild','minread'][(k+r+2+s+t)%3]
        assert v>0 and int(row['table_ns'])>0 and int(row['search_ns'])>0
        seen.add((n,r,s,t,k))
        for d in [0,(s^t).bit_count()]:tim[n,d,row['method']].append(v/(2*c*1000))
    assert len(samples)==len(seen)==7560
    out=[['bytes','distance_or_all','method','windows','median_us','MAD_us','p95_us']]
    for (n,d,method),ts in sorted(tim.items()):
        med=st.median(ts);dev=st.median(abs(x-med) for x in ts)
        out.append([n,d,method,len(ts),med,dev,sorted(ts)[(len(ts)*95-1)//100]])
    if write:
        with (folder/'switch_summary.csv').open('w',newline='') as stream:csv.writer(stream).writerows(out)
    with (folder/'switch_summary.csv').open() as stream:
        assert list(csv.reader(stream))==[list(map(str,row)) for row in out]
if __name__=='__main__':stats(Path('data'),True)
