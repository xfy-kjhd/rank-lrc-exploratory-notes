"""Eight payload symbols, all 16 masks, all 240 directed transitions."""
from greedy_switch import Flexible
from pathlib import Path
from itertools import chain
if __name__=='__main__':
    c=Flexible(7,5,1,1,8)
    assert c.f.mod==285
    with Path('data/switch_plans.txt').open('w') as f:
        print(*c.units[0][:3],file=f)
        for mask in range(16):
            for j in range(c.info):
                print(*chain.from_iterable(c.encode([int(j==i) for i in range(c.info)],[mask])),file=f)
