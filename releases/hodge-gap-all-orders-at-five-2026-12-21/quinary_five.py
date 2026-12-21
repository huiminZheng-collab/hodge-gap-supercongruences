"""The remaining cost-five rows from the moment and even-coefficient tests."""
if not __debug__:
    raise RuntimeError("Run without Python optimization or use replay.py")

from pathlib import Path
from collections import Counter
import quinary_lift as ql


def main():
    lines=Path(__file__).with_name('five_lift_rows.txt').read_text().splitlines()
    counts=Counter()
    for line in lines:
        a,typ,*tail=line.split()
        if int(a)!=5:
            continue
        x=tuple(map(int,tail[:3]))
        row=tuple(map(int,tail[3:]))
        counts[typ,row]+=1
        if typ=='large34':
            # Terms after digit one are zero modulo 125 after removing 5^a.
            f=(1,0,0,0,0)
            for m in row:
                f=ql.e.multiply(f,ql.factor(m,5,1),125)
            for m,k in zip((2,3,4),x):
                f=ql.e.multiply(f,ql.free_factor(k,m,5,1),125)
            assert f[3]%5==0 and f[4]%5==0 and f[4]!=0
            continue
        assert len(row)==5 and len(set(row))==1 and x[1:]==(0,0)
        m=row[0]
        C=5*ql.q.orbit(m)[0]
        if typ=='finite':
            assert m==6 and not x[0] and C%625==500
        else:
            assert typ=='large2' and m in (6,12)
            k=-C*pow(ql.q.orbit(2)[0],-1,625)%625
            u=(5*ql.q.orbit(m)[1]+k*ql.q.orbit(2)[1])%125
            assert u!=0
            print('m',m,'k mod 625',k,'L3 mod 125',u)
    assert sum(counts.values())==53
    print('residual branches',sorted(counts.items()))
    print('survivors',0)


if __name__=='__main__':
    main()
