"""Local quadratic identity for all individual orbits of the mixed proof."""

from fractions import Fraction
from math import gcd


def coefficients(m):
    numer = [j for j in range(1,m) if gcd(j,m)==1]
    a = [Fraction(1)]
    for t in range(25):
        v = a[-1]
        for j in numer:
            v *= Fraction(m*t+j,m*(t+1))
        a.append(v)
    coeff = [Fraction(0)]*3
    for t in range(6):
        poly = [a[5*t]/a[t],0,0]
        for s in range(6):
            if s!=t:
                poly = [(y-s*x)*Fraction(1,t-s) for y,x in zip([0]+poly,poly)]
        coeff = [x+y for x,y in zip(coeff,poly)]
    return tuple(x.numerator*pow(x.denominator,-1,625)%625 for x in coeff)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for m in (2,3,4,6,7,8,9,11,12,13,14,16,18,22,24,42):
        c,u,v = coefficients(m)
        print(m,u,v)
        assert c==1 and (u*u-2*v)%625==0
    print("PASS")
