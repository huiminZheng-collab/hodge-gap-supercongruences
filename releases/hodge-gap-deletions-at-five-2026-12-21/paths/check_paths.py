"""Verify all bottlenecks independently, also after normalizing T_21."""
from pathlib import Path
import re
from itertools import combinations
from math import gcd

if not __debug__:raise RuntimeError("enable assertions")
K=tuple(range(5,30,4))

def e(u):
    return int(u==21)

def threshold(u,v,L,normalized):
    # Every edge with bottleneck <=L has both endpoints at most L+2.
    link=list(range(L+3))
    def root(i):
        while link[i]!=i:i=link[i]
        return i
    for k in [u,v]:
        for y in range(k,L+3):
            if y-1-(0 if normalized else e(k))<=L:
                link[root(y)]=root(y-k)
    return root(0)==root(1)

def verify():
    md=Path(__file__).resolve().with_name('paths.txt')
    text=md.read_text(encoding='utf-8-sig')
    pattern=r'^\| `\((\d+), (\d+)\)` \| `\[([0-9,]+)\]` \| \*\*(\d+)\*\* \| (\d+) \|'
    seen=set()
    for values in re.findall(pattern,text,re.M):
        a,b,t,c,h=values
        u,v,L,crude=map(int,(a,b,c,h))
        walk=list(map(int,t.split(',')))
        assert u<v and gcd(u,v)==1 and u in K and v in K
        assert L<crude==u+v-2
        assert min(walk)==walk[0]==0 and walk[-1]==1
        assert {abs(x-y) for x,y in zip(walk,walk[1:])}=={u,v}
        for normalized in (False,True):
            assert max(max(x,y)-1-(0 if normalized else e(abs(x-y))) for x,y in zip(walk,walk[1:]))==L
            assert threshold(u,v,L,normalized)
            assert not threshold(u,v,L-1,normalized)
        assert (u,v) not in seen
        seen.add((u,v))
        print(u,v,L)
    assert seen=={(u,v) for u,v in combinations(K,2) if gcd(u,v)==1}
    print("PASS",len(seen))

if __name__=="__main__":verify()
