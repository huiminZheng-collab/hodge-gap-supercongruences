"""Exact rational checks independent of direct.py. Python 3.9+."""
from fractions import Fraction as F
from math import comb, factorial, prod


def check(ok, case):
    if not ok:
        raise ArithmeticError(case)


def divisible(x, p, e):
    x = F(x)
    return x.denominator % p != 0 and x.numerator % p**e == 0


def alpha(k):
    return F(comb(2*k, k), 4**k)


def terms(n, t):
    b = F(1)
    for k in range((n+1)//2):
        yield b
        b *= prod(F(2*k+1-n*u, 2*k+2) for u in t)


def pure(n):
    return sum(alpha(k)**3 for k in range((n+1)//2))


def quadratic(p, t):
    out = 0
    for d in range((p+1)//2):
        hs = [F(1, 2*j+1) for j in range(d)]
        ed = sum(a*b for i, a in enumerate(hs) for b in hs[:i])
        out += alpha(d)**3*(ed*sum(a*a for a in t) +
                            sum(hs)**2*sum(a*b for i, a in enumerate(t) for b in t[:i]))
    return out


def rational_checks():
    count = 0
    for p, ee in [(3, 3), (5, 3), (7, 1), (11, 0), (13, 1), (17, 1)]:
        for e in range(ee+1):
            for m in (1, 5 if p == 3 else 3):
                a = m*p**e
                b = a*(p if p % 4 == 1 else p*p)
                for t in [(F(1, 2), F(-5, 4), F(1, 8)), (1, F(-1, 2), F(3, 4)),
                          (0, F(1, 2), F(-1, 2)), (0, F(2, 5*p+1), F(-p, p+1))]:
                    x, y = sum(terms(a, t)), sum(terms(b, t))
                    if p % 4 == 1:
                        det = y*pure(a)-pure(b)*x
                        check(divisible(det-b*b*quadratic(p, t)*x*pure(a), p, 2*e+3),
                              ('split determinant', p, a, t))
                    else:
                        bound = 3*e+4 if p > 3 else max(2*e+3, 3*e+2)
                        check(divisible(y-p*p*x, p, bound), ('inert', p, a, t))
                    count += 1
    return count


def row(q, y, a):
    # Cancel a whole q-block at once, also for q=p^2. The factors
    # removed in the denominator occur at j divisible by q.
    h = (q-1)//2
    low = high = c = 0
    b = F(1)
    for k in range(q*a+q):
        if k >= q*a:
            if k-q*a <= h:
                low += b**3
            else:
                c += b**3
                high += (b*(a-F(y-1, 2)))**3
        j = k+1
        top, bot = 2*j-1-q*y, 2*j
        if j % q == h+1:
            top = 1 if j < q*a else 2*q
        if j % q == 0:
            bot = 1
        b *= F(top, bot)
    return low, high, c


def reflection():
    count = 0
    for q in (5, 9, 13, 17, 49, 121):
        for y in (1, 3, 5, 9, 11):
            r = (y-1)//2
            rows = [row(q, y, a) for a in range(r+1)]
            z = 0
            for a, (low, high, c) in enumerate(rows):
                check(low == rows[r-a][0], ('low', q, y, a))
                check(rows[r-a][1] == (a**3*rows[a-1][2] if a else 0),
                      ('high', q, y, a))
                check(high == (a-r)**3*c, ('factor', q, y, a))
                z += (-1)**a*comb(r, a)**3*(low+high)
                count += 1
            n = (q*y-1)//4
            want = 0 if r % 2 else (-1)**n*F(factorial(3*n), factorial(n)**3)
            check(z == want, ('Dixon', q, y))
    return count


def pivots():
    count = 0
    for p in (3, 5, 7, 11, 13, 17, 19, 23, 29, 31):
        b = 0
        for i in range(2, 201):
            x = 2*i-1
            while x % p == 0:
                x //= p
                b += 1
            j, power = 0, 1
            while p*power <= 2*i-1:
                power *= p
                j += 1
            t = i-b-j
            if p == 3:
                ok = (i in (2, 5) or t >= 1) and (i == 2 or i-b >= 2)
            elif p == 5:
                ok = i < 5 or (t >= 3 and i-b >= 4)
            else:
                ok = i == 2 or (p, i) == (7, 4) or t >= 3
            check(ok, ('division loss', p, i))
            count += 1
    return count


if __name__ == '__main__':
    print('PIVOT_BOUNDS_OK', pivots())
    print('EXACT_ROW_REFLECTION_OK', reflection())
    print('RATIONAL_PARAMETER_CHECKS_OK', rational_checks())
