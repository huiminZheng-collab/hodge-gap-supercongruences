"""Two independent finite checks for the three exceptional primes. Python 3.9+."""
from math import isqrt


def check(ok, reason):
    if not ok:
        raise ArithmeticError(reason)


def quarter_blocks(p):
    # Group the units up to (p^2-1)/4 by complete blocks of length p.
    n = (p-1)//4
    mod = p*p
    first = whole = 0
    for j in range(1, p):
        t = pow(j, -1, mod)
        s = t*t % mod
        whole += s
        if j <= n:
            first += s*(1-2*p*n*t)
    return (first+n*whole) % mod


def alternating(p):
    # Batch inversion on each of several disjoint ranges. Construct
    # the half-length alternating sum without using quarter_blocks.
    h = (p-1)//2
    mod = p*p
    a = 0
    for left in range(1, h+1, 1024):
        right = min(h, left+1023)
        product = [1]
        for j in range(left, right+1):
            product.append(product[-1]*j % mod)
        t = pow(product.pop(), -1, mod)
        for j in range(right, left-1, -1):
            v = t*product.pop() % mod
            a += (-1 if j % 2 else 1)*v*v
            t = (t*j) % mod
        check(t == 1 and not product, ('batch', p, left))
    return 2*a % mod


def layer_one(p):
    mod = p**4
    den = f = h = 1
    delta = 0
    for k in range(1, (p+1)//2):
        j = 2*k-1
        u = (2*k)**3
        den = den*u % mod
        f = f*j**3 % mod
        h = h*(j-p)*j**2 % mod
        delta = (u*delta+h-f) % mod
    value = delta*pow(den, -1, mod) % mod
    check(value % (p**3) == 0 and value, ('first digit', p))
    return value//(p**3)


def short_table(p):
    n = (p-1)//4
    mod = p*p
    # mu mod p from the small Dixon factorial quotient.
    z = 1
    for k in range(1, 3*n+1):
        z = (z*k) % p
        if k == n:
            b = z
    mu = (-1)**n*z*pow(b, -3, p) % p
    g = quarter_blocks(p)
    check(g == alternating(p), ('two reductions', p))
    check(g % p == 0 and g, ('simple zero', p))
    print('p', p, 'mu mod p', mu, 'G mod p^2', g,
          'G/p mod p', g//p, 'ratio digit r=1', layer_one(p), 'ratio digit r>=2', g//p*mu*pow(12, -1, p) % p)


if __name__ == '__main__':
    for p in (5, 13, 17, 29, 37, 41, 53, 61, 73, 97, 149, 241):
        g = sum(pow(i, -2, p*p) for i in range(1, (p*p-1)//4+1) if i % p) % (p*p)
        check(g == quarter_blocks(p) == alternating(p), ('literal sum', p))
    print('BLOCK_AND_ALTERNATING_FORMULAS_OK 12 literal checks')
    for p in (149, 241, 2946901):
        check(p % 4 == 1 and all(p % j for j in range(2, isqrt(p)+1)), ('prime', p))
        short_table(p)
    print('EXCEPTIONAL_PRIMES_OK')
