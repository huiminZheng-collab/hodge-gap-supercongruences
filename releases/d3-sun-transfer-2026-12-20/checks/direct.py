"""Independent checks of the deformed recurrences in d3_transfer.tex.

Python 3.9+. No use of the digit operator, telescoping division or p-adic
gamma functions. The split multiplier comes from a quadratic equation.
"""
from fractions import Fraction
from math import comb, isqrt, prod


def require(ok, what):
    if not ok:
        raise ArithmeticError(what)


def vp(x, p):
    if not x:
        raise ArithmeticError('unexpected zero in a sharpness test')
    j = 0
    while not x % p:
        x //= p
        j += 1
    return j


def direct(n, lam, p, mod, full=False):
    # Keep a common unit denominator throughout the running sum.
    # Negative displacements, exact zeros and carries are permitted.
    m = n-1 if full else (n-1)//2
    a = b = total = 1
    v = 0
    for j in range(1, m+1):
        w = 2*j-1
        top = (w-lam[0]*n)*(w-lam[1]*n)*(w-lam[2]*n)
        low = 8*j**3
        if top == 0:
            break
        while top % p == 0:
            top //= p
            v += 1
        while low % p == 0:
            low //= p
            v -= 1
        require(v >= 0, 'nonintegral term')
        a = a*top % mod
        b = b*low % mod
        total = (total*low + a*pow(p, v, mod)) % mod
    return total * pow(b, -1, mod) % mod


def integer_G(n):
    return sum(4**j*comb(2*j, j)*comb(2*n-2*j, n-j)**2 for j in range(n+1))


def cm(p, mod):
    x = next(a for a in range(1, isqrt(p)+1, 2) if isqrt(p-a*a)**2 == p-a*a)
    trace = 4*x*x-2*p
    u = trace
    for _ in range(mod.bit_length().bit_length()+2):
        u = (u-(u*u-trace*u+p*p)*pow(2*u-trace, -1, mod)) % mod
    require(u % p and (u*u-trace*u+p*p) % mod == 0, 'Hensel')
    return u


def digit(p, lam):
    # Direct pairs in the 3*d factors, with no harmonic simplification.
    answer = 0
    for d in range(1, (p+1)//2):
        values = [t*pow(j, -1, p) % p for j in range(1, 2*d, 2) for t in lam]
        pair = (sum(values)**2-sum(j*j for j in values))//2
        answer += pair*pow(comb(2*d, d)*pow(4, -d, p), 3, p)
    return answer % p


zero = (0, 0, 0)
sun = (1, 0, 0)
choices = (zero, sun, (1, 1, 1), (-1, 0, 0), (1, -1, 0), (2, 4, -3),
           (3, -5, 7), (0, 2, 2), (-3, 6, 0), (-1, -1, -1))


def check(p, m, depth):
    split = p % 4 == 1
    mod = p**(3*depth+9)
    u = cm(p, mod) if split else None
    prev = {}
    for lam in choices:
        c = digit(p, lam) if split else 0
        vals = []
        full = []
        for r in range(depth+1):
            n = m*p**r
            v = direct(n, lam, p, mod)
            vals.append(v)
            if lam == zero:
                full.append(direct(n, lam, p, mod, True))
            if lam == sun and n <= 151:
                require((v*pow(4, n-1, mod)-integer_G((n-1)//2)) % mod == 0, 'convolution')
            if r == 0:
                continue
            arg = (p, m, r, lam)
            if split:
                require((v-(u+n*n*c)*vals[-2]) % (p**(2*r+1)) == 0, ('split', arg))
                if lam == zero:
                    for row in (vals, full):
                        require((row[-1]-u*row[-2]) % p**(3*r) == 0, ('pure', arg))
            else:
                require(v % p**(r if p == 3 else r+r%2) == 0, ('slope', arg))
                if r == 1:
                    continue
                bound = 3*r-2 if p >= 7 else max(2*r-1, 3*r-4)
                require((v-p*p*vals[-3]) % p**bound == 0, ('inert', arg))
                if lam == zero:
                    for row in (vals, full):
                        require((row[-1]-p*p*row[-3]) % p**(3*r-1-(p == 3)) == 0, ('pure', arg))
                if lam == sun:
                    err = v*pow(4, n-1, mod)-p*p*vals[-3]*pow(4, n//(p*p)-1, mod)
                    require(err % p**(2*r-1) == 0, ('Sun 2.6', arg))
                    if p == 7 and m == 1 and r % 2 == 0:
                        require(vp(err, p) == 2*r-1, ('sharp at 7', arg))
        prev[lam] = vals
    F, H = prev[zero], prev[sun]
    det = [H[j]*F[j-1]-F[j]*H[j-1] for j in range(1, depth+1)]
    for j, d in enumerate(det, 1):
        require(d % p**(2*j-(p == 3)) == 0, 'determinant')
        if p == 5 and m == 1:
            require(d//p**(2*j)*pow(H[j-1]*F[j-1], -1, p) % p == 2, 'first digit')
            require(vp(H[j]-F[j], p) == 2, 'naive comparison')
    if not split:
        for lam, X in prev.items():
            for nu, Y in prev.items():
                first = (X[1]*Y[0]-X[0]*Y[1])//p**(2-(p == 3))
                for j in range(1, depth+1):
                    z = X[j]*Y[j-1]-Y[j]*X[j-1]
                    b = 2*j-(p == 3)
                    require(z % p**b == 0 and (z//p**b-(-1)**(j-1)*first) % p == 0,
                            ('inert determinant digit', p, m, j, lam, nu))
        if m == 1 and p in (3, 7):
            require(det[0]//p**(2-(p == 3)) % p == {3: 1, 7: 3}[p], 'sharp digit')
    print('p', p, 'm', m, 'depth', depth, 'determinant valuations',
          [vp(x, p) if x % mod else '>=precision' for x in det])


if __name__ == '__main__':
    bad = sum(Fraction(comb(2*k, k), 4**k)**3 for k in range(5))-9
    require(vp(bad.numerator, 3) == 4, 'small prime boundary')
    print('U9(0)-9 =', bad, 'valuation at 3 = 4')
    ntests = 0
    for p, depth in ((3, 8), (5, 6), (7, 5), (11, 4), (13, 3), (17, 3),
                     (19, 3), (23, 3), (29, 2), (31, 2), (37, 2), (41, 2)):
        for m in (1, 3, 5, 7):
            if m % p:
                r = depth if m == 1 else max(2, depth-2)
                check(p, m, r)
                ntests += len(choices)*r
    print('DIRECT_CHECKS_OK', ntests, 'positive layer and parameter cases')
