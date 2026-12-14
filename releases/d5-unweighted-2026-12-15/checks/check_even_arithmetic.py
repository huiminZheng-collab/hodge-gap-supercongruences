"""Alternating fifth powers.  Python >=3.9, standard library only.

No files are read or written.  No trace tables or modular forms are needed.
"""
from math import comb, isqrt, factorial


def check(ok, where):
    if not ok:
        raise ArithmeticError(where)


def strip(x, p):
    check(x != 0, (p, "zero"))
    v = 0
    while x % p == 0:
        v += 1
        x //= p
    return v, x


def eta(p):
    return 1 if p % 8 in (1, 3) else -1


def franel(p):
    # Sum binom(n,k)^5 modulo p, using symmetry.
    n = (p-1)//2
    inv = [1]*(1+n//2)
    c, s = 1, 1
    for k in range(1, 1+n//2):
        if k > 1:
            inv[k] = -(p//k)*inv[p % k] % p
        c = c*(n-k+1)*inv[k] % p
        s += pow(c, 5, p)
    return (2*s-(pow(c, 5, p) if n % 2 == 0 else 0)) % p


def trace(p):
    # Cyclic convolution of phi(1-g^i). Shift by a vector of ones
    # before packing nonnegative coefficients into a single integer.
    n = p-1
    factors = {q for q in range(2, isqrt(n)+1) if n % q == 0}
    factors |= {n//q for q in factors} | {n}
    g = next(a for a in range(2, p) if all(pow(a, n//q, p) != 1 for q in factors))
    bits = (32*n**4).bit_length()
    poly, x = 0, 1
    for j in range(n):
        digit = (1+pow(1-x, n//2, p)) % p
        poly |= digit << (bits*j)
        x = x*g % p
    fifth = poly**5
    H = sum((fifth >> (bits*(n//2+j*n))) & ((1 << bits)-1) for j in range(5))
    H -= ((n-1)**5+1)//n
    if p % 4 == 3:
        return H
    a = next(a for a in range(1, isqrt(p)+1, 2) if isqrt(p-a*a)**2 == p-a*a)
    return H-p*(4*a*a-2*p)


def direct(p, stops, M):
    # Integer binomial coefficients followed by Horner reduction.
    # S_n uses denominator 1024^(n-1).
    c, h, sums = 1, 0, {}
    for k in range(max(stops)):
        h = (1024*h+(-1 if k % 2 else 1)*pow(c, 5, M)) % M
        if k+1 in stops:
            sums[k+1] = h*pow(1024, -k, M) % M
        c = c*(4*k+2)//(k+1)
    return sums


def blocks(p, count, M):
    # Blocks of a_(pj+i)/a_j, forming p-adic units before every division.
    v, u = 0, 1
    for j in range(count):
        # At p=3,j=2 the common denominator has positive valuation.
        loss, choose = strip(comb(2*j, j), p)
        block = []
        for i in range(p):
            k = p*j+i
            if k:
                r, a = strip(2*k-1, p)
                s, b = strip(2*k, p)
                v += r-s
                u = -u*a*pow(b, -1, M) % M
            check(v >= loss, (p, j, i, "digit valuation"))
            block.append(pow(u*p**(v-loss), 5, M))
        denominator = pow(-1024, j, M)*pow(choose, -5, M) % M
        yield [a*denominator % M for a in block]


def ordinary(p):
    E, theta, M = trace(p), eta(p)*p*p, p**32
    check(E % p == franel(p) != 0, (p, "ordinary"))
    gamma = E-theta
    for _ in range(9):
        gamma = (E-theta-p**4*pow(gamma, -1, M)) % M
    check((gamma**2-(E-theta)*gamma+p**4) % M == 0, (p, "root"))
    R = list(blocks(p, 3, p**3))
    y0, y1, y2 = [sum(b) % p**3 for b in R]
    a = y0 % p
    check((y2-2*y1+y0) % p**2 == 0, (p, "second difference"))
    k = (y2-2*y1+y0)//p**2*pow(2, -1, p) % p
    t = sum(b*(4*i+1)**2 for i, b in enumerate(R[0]))*pow(16*a, -1, p) % p
    u0, v0 = pow(16, -1, p), 11*pow(512, -1, p) % p
    lead = k*(u0-t) % p
    filtered = -eta(p)*k*k*pow(2*a, -1, p)*(v0+t*u0-t*t*pow(2, -1, p)) % p
    depth = 3 if p <= 23 else 2
    ix = lambda j, h: (p**j+1)//2 if h else p**j
    sums = direct(p, {ix(j, h) for h in (0, 1) for j in range(depth+1)}, M)
    if p in (3, 7):
        ap_squared = {3: -8, 7: -128}[p]
        printed = eta(p)*(ap_squared-2*p*p) % (p*p)
        observed = sums[p] % (p*p)
        check(observed != printed and observed == (E-theta) % (p*p), (p, "BD sign"))
        print("BD_SIGN", p, printed, observed, sep=",")
    for half in (0, 1):
        W = [sums[ix(j, half)] for j in range(depth+1)]
        for r in range(1, depth+1):
            a1 = (W[r]-gamma*W[r-1]) % M
            check(a1 % p**(2*r+1) == p**(2*r)*(lead*eta(p)**(r-1) % p),
                  (p, half, r, "raw"))
            if r < depth:
                b1 = (W[r+1]-(gamma+theta)*W[r]+theta*gamma*W[r-1]) % M
                check(b1 % p**(4*r+3) == p**(4*r+2)*(filtered*pow(gamma, 1-r, p) % p),
                      (p, half, r, "filter"))
        if depth == 3:
            check((W[3]-E*W[2]+theta*E*W[1]-eta(p)*p**6) % p**11 == 0,
                  (p, half, "cubic"))
    print("ORD", p, E, a, t, k, lead, filtered, sep=",")


def exceptional(p):
    # E=-theta. Recover B=(Le)/p^4 mod p from five sample values and
    # D/p^9 mod p from the fifth difference of U B. Here p>5.
    E, M = trace(p), p**6
    check(p > 5 and E == -eta(p)*p*p, (p, E))
    R = list(blocks(p, 6, M))
    y = [sum(row) % M for row in R]
    check(all(x % p**4 == 0 for x in y), (p, "Le"))
    diff, poly, basis = [x//p**4 % p for x in y[:5]], [0]*5, [1]
    for j in range(5):
        c = diff[0]*pow(factorial(j), -1, p) % p
        for i, b in enumerate(basis):
            poly[i] = (poly[i]+c*b) % p
        diff = [(b-a) % p for a, b in zip(diff, diff[1:])]
        basis = [a-j*b for a, b in zip([0]+basis, basis+[0])]
    def B(z):
        return sum(c*z**i for i, c in enumerate(poly)) % M
    check(B(5) % p == y[5]//p**4 % p, (p, "extrapolation"))
    values = [sum(r*B(p*j+i) for i, r in enumerate(row)) % M for j, row in enumerate(R)]
    fifth = sum((-1)**(5-j)*comb(5, j)*a for j, a in enumerate(values)) % M
    check(fifth % p**5 == 0, (p, "fifth difference"))
    lead = fifth//p**5*pow(240, -1, p) % p
    check(lead and poly[0], (p, "nonzero initial and boundary"))
    if p == 31:
        sums = direct(p, {p, (p+1)//2, p*p, (p*p+1)//2, p**3, (p**3+1)//2}, p**24)
        for half in (0, 1):
            A, B1, C = [sums[(p**r+1)//2 if half else p**r] for r in (1, 2, 3)]
            check(A % p**5 == poly[0]*p**4, (p, half, "first"))
            coeff = (-pow(32, -1, p) if half else pow(32, -1, p)) % p
            check((B1-p**4) % p**10 == p**9*(lead*coeff % p), (p, half, "second"))
            check((C-p**4*A) % p**15 == p**14*(lead*coeff % p), (p, half, "third"))
            check((C-E*B1+eta(p)*p**2*E*A-eta(p)*p**6) % p**11 == 0, (p, "cubic"))
    print("SWAP", p, E, poly[0], lead, sep=",")


if __name__ == "__main__":
    primes = [p for p in range(3, 20000, 2) if all(p % j for j in range(3, isqrt(p)+1, 2))]
    nonordinary = [p for p in primes if not franel(p)]
    check(nonordinary == [31, 2111, 14591], nonordinary)
    for p in (3, 5, 7, 11, 13, 17, 19, 23, 47):
        ordinary(p)
    for p in nonordinary:
        exceptional(p)
    print("EVEN_ARITHMETIC_OK", len(primes), len(nonordinary), sep=",")
