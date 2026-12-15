"""Check the ray-character congruence using integers and binary forms.

No other script is needed. For exponents 3 modulo 4 the common factor
b = -2 sqrt(-2) is removed before reducing coefficients modulo 5.
"""
from collections import Counter
from math import isqrt


def need(ok, detail):
    if not ok:
        raise ArithmeticError(detail)


def coefficients(n):
    # Logarithmic differentiation in q^8 after the initial monomial.
    m = n//8
    sigma = [0]*(m+1)
    for d in range(1, m+1):
        for j in range(d, m+1, d):
            sigma[j] += d
    out = [0]*(n+1)
    for start, mult, exponents in [(1, 1, (-1,12,-5)), (3, 1, (5,0,1)),
                                    (5, 4, (-5,12,-1)), (7, -4, (1,0,5))]:
        a = [mult]
        w = [sum(-e*d*sigma[j//d] for d, e in zip((1,2,4), exponents)
                 if j%d == 0) for j in range(m+1)]
        for r in range(1, m+1):
            v, z = divmod(sum(w[j]*a[r-j] for j in range(1, r+1)), r)
            need(z == 0, ("integrality", start, r))
            a.append(v)
        for j, v in enumerate(a):
            if start+8*j <= n:
                out[start+8*j] = v
    return out


def delta(x):
    return (0, 1, -1, -1, 1)[x % 5]


def exponent(a, d):
    need((a-d)%2 == 1, "unit at two")
    if a % 2:
        return (d//2 * pow(a, -1, 4)) % 4
    return (2 - a//2 * pow(5*d, -1, 4)) % 4


def theta(n):
    # Pick the representative with x>0 modulo the two global units.
    a = [0]*(n+1)
    for x in range(1, isqrt(2*n)+1):
        if x % 5 == 0:
            continue
        upper = isqrt((2*n-x*x)//5)
        for y in range(-upper, upper+1):
            m = x*x+5*y*y
            if m%2 and m <= n:
                a[m] += delta(x) * 2**exponent(x, y)
            if x%2 and y%2:
                u, v = (x+5*y)//2, (y-x)//2
                a[m//2] -= delta(x) * 2**exponent(u,v)
    return a


def main(n=8192):
    c = coefficients(n)
    g = theta(n)
    need((c[3],c[5],c[61],c[241])==(1,4,-28,-10), "reference values")
    for j in range(1, n+1):
        left = c[j] - (4*c[j//5] if j%5==0 else 0)
        need((left - j*g[j])%5==0, ("series",j,left,g[j]))
    counts = Counter()
    for p in range(3, n+1, 2):
        if p==5 or any(p%d==0 for d in range(3, isqrt(p)+1, 2)):
            continue
        if p%4 == 1:
            signs = []
            for z in range(1, isqrt(p//16)+1):
                rest = p-16*z*z
                y = isqrt(rest//5)
                if y*y*5 == rest:
                    signs.append((-1)**(z+1)*delta(z))
                if 80*z*z <= p:
                    x = isqrt(p-80*z*z)
                    if x*x+80*z*z == p:
                        signs.append((-1)**z*delta(x))
            expected = 2*p*sum(signs)
            modulus = 25 if signs else 5
            need(len(signs)<=1 and (c[p]-expected)%modulus==0,
                 ("split",p,c[p],signs))
            counts[p%8,bool(signs)] += 1
        elif delta(p) == 1:
            need(c[p]%5==0, ("inert",p))
            counts[p%8,False] += 1
        else:
            pairs = []
            for y in range(1, isqrt(2*p//5)+1, 2):
                x = isqrt(2*p-5*y*y)
                if x*x+5*y*y==2*p:
                    pairs.append((x,y))
            need(len(pairs)==1, ("nonprincipal",p,pairs))
            x,y = pairs[0]
            e = exponent((x+5*y)//2,(y-x)//2)
            sign = delta(x)*(-1)**(e//2)
            need((3*c[p]-p*sign)%5==0, ("sign",p,c[p],x,y,e))
            counts[p%8,True] += 1
    print("RAY_THETA_OK", "series_bound",n,"primes",sum(counts.values()))
    print("CASES",sorted(counts.items()))


if __name__ == "__main__":
    main()
