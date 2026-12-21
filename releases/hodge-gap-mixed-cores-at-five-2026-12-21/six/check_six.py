"""Independent checks for the small tables in the six-deletion proof."""
from fractions import Fraction
from collections import Counter
from math import gcd


def check(ok,*details):
    if not ok:
        raise ArithmeticError(details)


def residue(x,m):
    return x.numerator*pow(x.denominator,-1,m)%m


def roots(denominator,p):
    return [Fraction(i,denominator) for i in range(1,denominator//p+1)
            if gcd(i,denominator)==1]


def polynomial(factors):
    f=[Fraction(1)]
    for r in factors:
        f=[x+r*y for x,y in zip([0]+f,f+[0])]
    return f


def main():
    good={m:[residue(r,5) for r in roots(m,5)] for m in range(6,125) if m%5}
    big=[m for m,rs in good.items() if rs.count(0)==1 and len(set(rs))==2]
    small=[m for m,rs in good.items() if rs==[3]]
    check(big==[42] and small==[7,12])
    print("eligible",big,small)
    rows=[]
    for k in range(5):
        core=[7]*k+[12]*(4-k)+[42]
        Q=polynomial([t for m in core for t in roots(m,5)])
        full=[Fraction(i,m) for m in core for i in range(1,m) if gcd(i,m)==1]
        n=Counter(residue(x,5) for x in full)
        check(n=={0:6,1:6,2:2+k,3:12,4:2+k})
        check([residue(x,5) for x in Q]==[0,3,0,0,0,0,1])
        r=tuple(residue(x,25) for x in Q[2:5])
        rows.append(r)
        print("k",k,"Q2,Q3,Q4 mod 25",r)
        if k==2:
            check(residue(Q[3],125)==75)
            print("Q3 mod 125",residue(Q[3],125))
            f11=polynomial([t for m in core for t in roots(m,11)])
            g=[residue(x,11) for x in f11]
            check(len(g)==4 and g[2]==7 and any(residue(x,11)==10 for x in full))
            print("at eleven",g)
    check(rows==[(20,15,0),(5,20,15),(15,0,5),(0,5,20),(10,10,10)])
    print("PASS")


if __name__=='__main__':
    main()
