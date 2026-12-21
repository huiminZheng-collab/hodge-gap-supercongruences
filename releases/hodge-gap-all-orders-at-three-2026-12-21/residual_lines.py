"""Remaining ternary residue checks using normalized sums, Python 3.10+."""
if not __debug__:
    raise RuntimeError("Run without Python optimization or use replay.py")

from collections import Counter
from math import prod
from multi_sieve import make, probe, MOD, nums, extend, vals, units, lists

def norm(row,s,k,z):
    def F(x):
        return sum(c*pow(h,k,MOD) for c,h in make(row,s,x,MOD))%MOD
    return F(z)*pow(F(0),-1,MOD)%MOD


def differences(row,k):
    f=[norm(row,s,k,1) for s in range(1,7)]
    return [(b-a)%MOD for a,b in zip(f,f[1:])]  # s=2,...,6


def check_values(samples,R):
    # On a single-deletion progression these are degree <=3 modulo 3^17.
    # For two deletions use one sample representing the full congruence class.
    assert len(samples) in (1,7)
    B=[]
    for s,ds in enumerate(zip(*samples),2):
        W=R*s-3
        if ds[0]%3**W:
            v=0
            while ds[0]%3**(v+1)==0:
                v+=1
            assert all((d-ds[0])%3**(v+1)==0 for d in ds)
            return "order at s="+str(s)
        assert all(d%3**W==0 for d in ds)
        b=[d//3**W%9 for d in ds]
        assert all((y-b[0])%3==0 for y in b)
        B.append(b)
    if not any(all((B[i][0]-rho*B[i-1][0])%3==0 for i in (2,3,4))
               for rho in (0,1,2)):
        return "recurrence mod 3"
    det=[(x*z-y*y)%9 for x,y,z in zip(B[2],B[3],B[4])]
    # Integer-valued polynomial of degree <=6, constant nonzero modulo 9.
    assert det[0] and len(set(det))==1
    return "minor mod 9"


def small_orders(a):
    # For h<51 use all digits.
    cnt=Counter()
    for row in lists(a):
        for k in range(1,51+2*a-sum(len(nums(m)) for m in row),2):
            if row==(4,) and k==1:
                continue  # d=3, hence r<=2
            def total(s,z):
                n=3**s
                for m in row+(2,):
                    extend(m,n*(z+1)-1)
                def power(i):
                    return sum(vals[m][i] for m in row)+k*vals[2][i]
                def unit(i):
                    return prod(units[m][i] for m in row)*pow(units[2][i],k,MOD)%MOD
                d=power(z)
                result=0
                for i in range(n*z,n*(z+1)):
                    assert power(i)>=d
                    result+=unit(i)*3**(power(i)-d)
                return result*pow(unit(z),-1,MOD)%MOD
            def value(s):
                return total(s,1)*pow(total(s,0),-1,MOD)%MOD
            prev=value(1)
            ds=[]
            for s in range(2,7):
                cur=value(s)
                ds.append((cur-prev)%MOD)
                prev=cur
                if ds[-1]%3**((a+2)*s-3):
                    break
            cnt[check_values([ds],a+2)]+=1
    print("h<51, a =",a,"cases =",sum(cnt.values()),dict(cnt))


def single():
    for m in (4,5,8):
        c=Counter()
        for k in range(1,162,2):
            ds=[differences((m,),k+162*i) for i in range(7)]
            reason=check_values(ds,3)
            c[reason]+=1
            if reason=="minor mod 9":
                assert (m,k)==(8,25)
                for j,sample in enumerate(ds):
                    triple=tuple(sample[s-2]//3**(3*s-3)%9 for s in (4,5,6))
                    assert triple==((5+3*j)%9,(2+6*j)%9,5)
                x,y,z=(ds[0][s-2]//3**(3*s-3)%9 for s in (4,5,6))
                print("minor needed for m,k =",m,k,"value =",(x*z-y*y)%9)
        print("a=1 m =",m,"odd progressions =",sum(c.values()),dict(c),flush=True)


def double():
    rows=probe(2,7)
    assert len(rows)==2
    for row,k,i in rows:
        assert i>=16   # s+i>=4s-2 throughout s<=6
        ds=differences(row,k)
        reason=check_values([ds],4)
        seq=[d//3**(4*s-3)%3 for s,d in enumerate(ds,2)]
        print("a=2 m =",row[0],"k =",k,"mod",2*3**i,"b_3..b_6",seq[1:],reason)
        assert reason=="recurrence mod 3"


if __name__=='__main__':
    small_orders(1)
    small_orders(2)
    single()
    double()
    print("No surviving family at a=1,2.")
