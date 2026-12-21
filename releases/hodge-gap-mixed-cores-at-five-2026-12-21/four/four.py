"""Mixed cores of deletion weight four."""
from collections import Counter
from fractions import Fraction
from itertools import product
import numpy as np
from census import data,mixed,units,check,inventory
from scan import short,filter_large


def quadratic(m):
    """Recover the coefficients through degree two from eight exact samples."""
    a = [Fraction(1)]
    for i in range(35):
        v = a[-1]
        for j in units(m):
            v *= Fraction(i*m+j,(i+1)*m)
        a.append(v)
    c = [Fraction(0)]*3
    for b in range(8):
        p = [a[5*b]/a[b],0,0]
        for l in range(8):
            if l!=b:
                p = [(v-l*u)*Fraction(1,b-l) for v,u in zip([0]+p,p)]
        c = [x+y for x,y in zip(c,p)]
    e,r,s = [x.numerator*pow(x.denominator,-1,5**6)%5**6 for x in c]
    assert e==1 and (2*s-r*r)%5**6==0
    return r,s


def phase(a,cut):
    sample = (6,)*(a-1)+(12,)
    t,s,h,q = data(sample)
    assert t==2 and s==0
    def survives(x,n,b,k):
        u = (x-t)%b
        w = 4*b+(n-t-u)%(4*b)
        return not check(5,k,sample,u,0,w)
    first = [(x,n) for x,n in product(range(5),range(20)) if survives(x,n,5,5)]
    print("a",a,"first",first)
    keep = [(x,n) for u,v in first for x in range(u,25,5) for n in range(v,100,20)]
    for k in cut:
        keep = [(x,n) for x,n in keep if survives(x,n,25,k)]
        print("size",k,len(keep),sorted(set((x%5,n%20) for x,n in keep)))
    assert set((x%5,n%20) for x,n in keep)=={(0,10)}
    return keep


def boundary(C,s):
    assert s<2 and all(m%11 for m in C)
    trials = [(x,y,w-y) for w in range(2-s) for y in range(w+1) for x in range(230)]
    left = [t for t in trials if not check(5,5,C,*t) and not check(11,10,C,*t)]
    return len(trials),left


def large(C,p):
    t,s,h,Q = data(C)
    a,u = -t%5,(10-t-s)%20
    if p==11:
        pool = np.array([(x,y+110*(z<10),z)
                         for x in range(a,110,5) for z in range(120)
                         for y in range((u-x-z)%10,110,10)],dtype=np.int64)
        counts,left = filter_large(11,C,pool,220,3)
        assert counts[0]==29040
    else:
        assert p==13 and C==(7,9,11)
        counts,left = np.zeros(5,dtype=np.int64),[]
        for base in range(0,156,6):
            pool = np.array([(x,y+156*(z<10),z)
                             for x in range(base,base+6) for z in range(166)
                             for y in range((u-x-z)%4,156,4)],dtype=np.int64)
            nums,rest = filter_large(13,C,pool,312,4)
            counts[:len(nums)] += nums
            left.extend(rest)
        counts = counts.tolist()
        assert counts[0]==156*166*39
    return a,u,counts,left


def main():
    ms = [m for m,b in inventory() if b<=3]
    print("inventory",[(m,b) for m,b in inventory() if b<=3])
    print("quadratic coefficients",[(m,*quadratic(m)) for m in [2,3,4]+ms])
    assert len(phase(4,[6,9]))==25
    count = Counter()
    need = []
    for C in mixed(4):
        t,s,h,Q = data(C)
        count['all'] += 1
        if s<2:
            n,left = boundary(C,s)
            count['boundary'] += n
            count['small core'] += 1
            assert not left,(C,left)
        if h<0:
            continue
        count[h]+=1
        assert h==3 or Q[1]%5==0
        if (Q[2]-20*Q[1])%25:
            continue
        count[100+h]+=1
        need.append(C)
    print("counts",sorted(count.items(),key=lambda kv:str(kv[0])),flush=True)
    assert count=={'all':592,'boundary':5520,'small core':18,3:52,0:35,103:10,100:6}
    assert all(data(c)[1]>=2 for c in need)
    assert [c for c in need if any(m%11==0 for m in c)]==[(7,9,11)]
    totals = {11:np.zeros(6,dtype=np.int64),13:np.zeros(6,dtype=np.int64)}
    for C in sorted(need,key=lambda c:any(m%11==0 for m in c)):
        p = 11 if all(m%11 for m in C) else 13
        small,tail = short(C,p)
        a,n,counts,left = large(C,p)
        print(C,p,(a,n),small,tail,counts,left,flush=True)
        assert not tail and not left and not counts[-1]
        totals[p] += np.array([small]+counts)
    for p in totals:
        print("totals",p,totals[p].tolist())
    print("PASS")


if __name__=="__main__":
    main()
