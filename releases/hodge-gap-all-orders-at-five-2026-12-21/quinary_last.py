"""Second centered iterate at the last quinary rows. Uses exact integer tests."""
if not __debug__:
    raise RuntimeError("Run without Python optimization or use replay.py")

from pathlib import Path
from collections import Counter
import quinary_lift as ql


def main():
    lines=Path(__file__).with_name('five_lift_rows.txt').read_text().splitlines()
    counts=Counter()
    rows=set()
    classes=set()
    for line in lines:
        a,typ,*tail=line.split()
        a=int(a)
        if a<6:
            continue
        x=tuple(map(int,tail[:3]))
        row=tuple(map(int,tail[3:]))
        assert a==6 and typ=='large34' and row==(7,8,12,12,12,12)
        rows.add(row)
        classes.add(x)
        r=sum(ql.e.residues(m).count(4) for m in row)+x[1]+x[2]
        assert r>=4
        f=(1,)+(0,)*(a-1)
        for m in row:
            f=ql.e.multiply(f,ql.factor(m,a,1),625)
        for m,k in zip((2,3,4),x):
            f=ql.e.multiply(f,ql.free_factor(k,m,a,1),625)
        assert f[3]%5==0 and f[4]%125==0 and f[4]%625!=0
        counts[f[4]//125]+=1
    assert len(classes)==25 and len(rows)==1
    print('nonhalf orbit rows',sorted(rows))
    print('free exponent classes modulo 125',len(classes))
    print('representative fourth coefficient / 125 mod 5',sorted(counts.items()))
    print('survivors',0)


if __name__=='__main__':
    main()
