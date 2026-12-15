"""Supplementary finite checks. Python 3.10+ with the standard library.

These tests exercise the numerical steps of the arguments. The transfer
and two binary systems of the degree-sixteen proof are in signed_pairs.py.
"""
from collections import defaultdict
from fractions import Fraction
from math import gcd, isqrt
from itertools import product


def need(ok, detail):
    if not ok:
        raise ArithmeticError(detail)


def val(x, p):
    if x == 0:
        raise ValueError("finite valuations only")
    n = 0
    while x % p == 0:
        n += 1
        x //= p
    return n


def breaks():
    count = 0
    for p in range(5, 101):
        if any(p % j == 0 for j in range(2, isqrt(p)+1)):
            continue
        e = p + 1
        for h in range(2, p-1):
            A, lower = h, 0
            for n in range(2, 26):
                q = p**(n-1)
                old = lower
                lower += e * (q//p)
                i0 = p*A
                a = lower + h*q
                need(A < lower < i0 and a == i0+e, (p,h,n))
                need(A == old+h*(q//p), "inductive depth")
                need((p-1)*A < e*q < (p-1)**2*A, "two strict inequalities")
                upper = (n-1)*e + Fraction(i0-lower, q)
                need(-(-upper // 1) == (n-1)*e+h-int(n == 2), "norm grade")
                need(Fraction(h+2,e) > Fraction(h,p-1), "upper bound")
                count += 1
                A = a
    print("BREAK_STEPS", count)


def equal_fields():
    # Evaluate the separate scalar coefficient maps in the Cayley
    # transform. Mod p^4 only 1, X^2 and X, X^3 can contribute.
    count = 0
    for p in (5, 7):
        for n in range(1, 5):
            q = p**n
            def depth(x):
                return val(gcd(x, q), p)
            def key(t):
                # Even scalar evaluation row, then the primitive part
                # of the odd row and the exact power of p factored out.
                even = (p, t*t)
                odd = (t, t**3)
                def norm(pair, e):
                    # Normalize the first nonzero coefficient to 1 in
                    # the quotient of order p^(n-e).
                    if e == n:
                        return (e,)
                    ring = p**(n-e)
                    a,b = (x//(p**e) for x in pair)
                    return e, (b * pow(a, -1, ring)) % ring
                return norm(even, 1), norm(odd, depth(t))
            vals = list(range(0, q, p))
            keys = {t:key(t) for t in vals}
            for t,u in product(vals, repeat=2):
                expect = depth(t) == depth(u) and (t*t-u*u) % q == 0
                need((keys[t]==keys[u]) == expect, ("kernel",p,n,t,u))
                count += 1
    print("FINITE_EVALUATION_PAIRS", count)


def smith_sizes(r, a, p, n):
    # Number of kernel elements modulo p^n of the stacked maps
    # p(sigma-1)^2 and (optionally) the relative trace in a normal basis.
    q = p**n
    rows = []
    for i in range(r):
        b = [0]*r
        for j,c in enumerate((p,-2*p,p)):
            b[(i+j)%r] += c
        rows.append([v % q for v in b])
    for i in range(a):
        rows.append([int(j%a == i) for j in range(r)])
    free = r
    size = 1
    while True:
        v, i, j = min(((val(x,p),i,j) for i,row in enumerate(rows)
                       for j,x in enumerate(row) if x), default=(n,0,0))
        if v == n:
            return size * q**free
        top = rows.pop(i)
        scale = pow(top[j]//(p**v), -1, q)
        top = [(scale*x) % q for x in top]
        for k,row in enumerate(rows):
            c = row[j] // (p**v)
            rows[k] = [(x-c*y) % q for x,y in zip(row,top)]
        free -= 1
        size *= p**v


def characteristic():
    count = 0
    for p,r in [(17,r) for r in (1,2,3,4,6,8,17,34,51)]+[(97,97)]:
        for n in range(1,5):
            k = n if r == 1 else n+r-2+min(n,1+val(r,p))
            need(smith_sizes(r,0,p,n)==p**k, ("group",p,r,n))
            count += 1
            for a in range(1,r+1):
                if r%a:
                    continue
                t = val(r//a,p)
                k = r-a + 2*min(n-1,t)
                need(smith_sizes(r,a,p,n)==p**k, ("trace",p,r,a,n))
                count += 1
    print("CHARACTERISTIC_KERNELS", count)


def dyadic():
    runs = 0
    for p,c in ((17,-10),(1425867329,1259996290),
                (2349970433,-3904673790),(2623845377,-3029768190)):
        left, right = 2, c
        for r in range(1,129):
            d = 2*p**r-right
            m = val(2*p-c,2)
            if r%2 == 0:
                m += val(2*p+c,2)+2*(val(r,2)-1)
            need(d>0 and val(d,2)==m, ("dyadic",p,r))
            need(2*m-2==val((d//2)**2,2), "order")
            left, right = right, c*right-p*p*left
            runs += 1
    print("DYADIC_RECURRENCES", runs)


def high_commutators():
    # Compute the higher commutators modulo 8192 independently of
    # signed_pairs.py. Use the two-coordinate complex model of H.
    M = 8192
    one = 1+0j, 0j

    def red(z):
        return complex(int(z.real)%M, int(z.imag)%M)

    def mul(q, r):
        # All binary64 operations are exact on these small integers.
        a,b = q
        c,d = r
        return red(a*c-b*d.conjugate()), red(a*d+b*c.conjugate())

    def inv(q):
        a,b = q
        return a.conjugate(), -b

    def s(q):
        a,b = q
        return complex(a.real,b.real), complex(a.imag,-b.imag)

    def power(q, n):
        out = one
        for _ in range(n):
            out = mul(out,q)
        return out

    def comm(q,r):
        return mul(mul(q,r),inv(mul(r,q)))

    def vec(q):
        a,b = q
        return (int(a.imag),int(b.real),int(b.imag))

    def leading(q, j):
        step = 1 << j
        need(int(q[0].real) == 1 and all(x%step==0 for x in vec(q)), ("depth",q,j))
        return "".join(str((x//step)&1) for x in vec(q))

    squares = defaultdict(list)
    for w in range(1,M,2):
        squares[w*w%(2*M)].append(w)
    t = 2*pow(5,-1,M)%M
    expected = {(1,1024*i,1024*i,2048*k) for i in range(4) for k in range(2)}
    count = 0
    for d in range(1,M,2):
        target = (21*pow(25,-1,2*M)-2*d*d-2)%(2*M)
        for w in squares[target]:
            x = complex(t,d+1),complex(d-1,w)
            need(mul(x,inv(x))==one, "norm")
            y = s(x)
            h = mul(x,y)
            z = mul(power(h,3),inv(mul(y,x)))
            a,b,c = power(h,8),power(x,16),power(z,4)
            w1 = comm(b,a)
            w2 = comm(power(h,4),mul(s(a),inv(a)))
            need(leading(w1,10)=="110" and leading(w2,11)=="111", "laws")
            need(leading(comm(a,c),11)=="111", "second commutator")
            need(leading(comm(b,c),12) in ("010","100"), "third commutator")
            block = set()
            for i,j in product(range(4),range(2)):
                z1 = mul(power(w1,i),power(w2,j))
                block.add(tuple(b%4096 for b in (int(z1[0].real),)+vec(z1)))
            need(block==expected, ("subgroup",d,w))
            count += 1
    need(count==M, count)
    print("HIGH_COMMUTATORS", count, "parameter pairs, 8 cosets each")


if __name__ == "__main__":
    breaks()
    equal_fields()
    characteristic()
    dyadic()
    high_commutators()
    print("LAYER_CHECKS_OK")
