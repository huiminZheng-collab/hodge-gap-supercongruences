"""Independent finite checks of the quadratic identity and the first two layers.

Python 3.9 or newer. All calculations use integers and modular inverses.
Here u = h/d, v ranges over u, 1/2, 1-u, and B_s is the unweighted
truncation of the 3F2 at 1 through index p**s - 1.
"""

from math import comb, gcd, isqrt


def check_equal(actual, expected, label, case):
    if actual != expected:
        raise ArithmeticError(label, case, actual, expected)


def prime(p):
    return p >= 2 and all(p % n for n in range(2, isqrt(p) + 1))


# Four ordinary Taylor coefficients, computed modulo (p**3, X**4).
ZERO = (0, 0, 0, 0)
ONE = (1, 0, 0, 0)


def add(f, g, mod):
    return tuple((x + y) % mod for x, y in zip(f, g))


def multiply(f, g, mod):
    a, b, c, d = f
    e, h, i, j = g
    return (a*e % mod, (a*h+b*e) % mod,
            (a*i+b*h+c*e) % mod, (a*j+b*i+c*h+d*e) % mod)


def linear(f, a, b, mod):
    """Multiply f by a + b X."""
    return tuple((a*x + b*y) % mod for x, y in zip(f, (0,) + f))


def coefficients(p, u, mod):
    """Compute c_n(X), n < p, and the final boundary polynomial P(X)."""
    upper = (u, pow(2, -1, mod), 1-u)
    terms = [ONE]
    f = ONE
    for n in range(1, p+1):
        for v in upper:
            f = linear(f, n-1+v, 1, mod)
        if n != p:
            inv = pow(n, -1, mod)
            recip = tuple(inv*pow(-inv, j, mod) % mod for j in range(4))
            for _ in upper:
                f = multiply(f, recip, mod)
            terms.append(f)
    return terms, f


def quadratic(case):
    """Test every z coefficient of (theta + 2X) Q = 2F(X**3 - P z**p)."""
    p, h, d = case
    mod = p**3
    u = h*pow(d, -1, mod) % mod
    a = u*(1-u) % mod
    c, boundary = coefficients(p, u, mod)
    delta = [linear(x, j, 1, mod) for j, x in enumerate(c)]
    delta2 = [linear(x, j, 1, mod) for j, x in enumerate(delta)]
    # Q = (1-z)(2 F delta^2 F - (delta F)^2) - z F (delta F + a F).
    q = [[0]*4 for _ in range(2*p)]
    for j, x in enumerate(c):
        for k, y in enumerate(c):
            first = multiply(x, delta2[k], mod)
            square = multiply(delta[j], delta[k], mod)
            mixed = multiply(x, delta[k], mod)
            pair = multiply(x, y, mod)
            for r in range(4):
                diff = 2*first[r] - square[r]
                q[j+k][r] += diff
                q[j+k+1][r] -= diff + mixed[r] + a*pair[r]
    at_one = ZERO
    for j, row in enumerate(q):
        left = linear(tuple(row), j, 2, mod)
        if j < p:
            right = (0, 0, 0, 2*c[j][0] % mod)
        else:
            right = tuple(-2*x % mod for x in multiply(c[j-p], boundary, mod))
        check_equal(left, right, 'quadratic identity', (case, j))
        at_one = add(at_one, row, mod)
    f = tuple(sum(x[i] for x in c) % mod for i in range(4))
    theta = sum(n*x[0] for n, x in enumerate(c)) % mod
    return at_one, f, theta


def direct_sums(case):
    """Sum both layers directly, keeping the valuation separate from the unit."""
    p, h, d = case
    mod = p**3
    b1, theta, b2 = 1, 0, 1
    unit, valuation = 1, 0
    for n in range(1, p*p):
        num = (2*n-1)*((n-1)*d+h)*(n*d-h)
        den = 2*d*d*n**3
        while num % p == 0:
            num //= p
            valuation += 1
        while den % p == 0:
            den //= p
            valuation -= 1
        if valuation < 0:
            raise ArithmeticError('negative valuation', case, n)
        unit = unit*num*pow(den, -1, mod) % mod
        term = unit*pow(p, valuation, mod) % mod
        if n < p:
            b1 = (b1 + term) % mod
            theta = (theta + n*term) % mod
        b2 = (b2 + term) % mod
    return b1, theta, b2


def degree(residue, p):
    return min((-residue) % p, (residue-1) % p)


def slope_square(t, p):
    """Square of the derivative at zero of the odd Legendre polynomial P_t."""
    return pow(t*comb(t-1, t//2)*pow(4, -(t//2), p), 2, p)


def test(case, t, dashed):
    p, h, d = case
    mod = p**3
    u_next = dashed*pow(d, -1, p) % p
    a_next = u_next*(1-u_next) % p
    t_next = degree(u_next, p)
    q, f, theta = quadratic(case)
    b1, first_moment, b2 = direct_sums(case)
    check_equal((f[0], theta), (b1, first_moment), 'direct sums', case)
    check_equal(theta % p, -slope_square(t, p) % p, 'Legendre derivative', case)
    check_equal(q[0], -p*p*a_next % mod, 'Q constant', case)
    check_equal(q[1] % (p*p), -p % (p*p), 'Q linear', case)
    check_equal(tuple(x % p for x in q), ZERO, 'Q reduction', case)
    check_equal(tuple(x % p for x in f), ZERO, 'F reduction', case)
    check_equal(b1 % (p*p), 0, 'B1 divisibility', case)
    check_equal(b1*theta % mod, p*p*a_next % mod, 'B1 product', case)
    check_equal(f[1]*theta % (p*p), p, 'linear product', case)
    expected = 0
    if t_next % 2:
        expected = slope_square(t_next, p)*pow(slope_square(t, p), -1, p) % p
    check_equal(b2, p*p*expected, 'B2', case)
    if dashed in (h, d-h):
        check_equal(b2, p*p, 'stable B2', case)
    return t_next, b1, b2


def main():
    cases = stable = next_odd = 0
    examples = []
    for p in range(3, 74, 2):
        if not prime(p):
            continue
        for d in range(2, 18):
            if d % p == 0:
                continue
            for h in range(1, d//2+1):
                if gcd(h, d) != 1:
                    continue
                residue = h*pow(d, -1, p) % p
                t = degree(residue, p)
                if t % 2 == 0:
                    continue
                # u' = (u + [-u]_p)/p, still written with denominator d.
                dashed, rem = divmod(h + d*((-residue) % p), p)
                case = (p, h, d)
                check_equal(rem, 0, 'dash', case)
                t_next, b1, b2 = test(case, t, dashed)
                cases += 1
                stable += int(dashed in (h, d-h))
                next_odd += t_next % 2
                if p == 13 and h == 1 and d in (5, 10):
                    examples.append((p, h, d, b1, b2))
    check_equal((cases, stable, next_odd), (451, 128, 265), 'coverage', ())
    print('quadratic and two-layer checks', cases)
    print('dash-stable', stable, 'next degree odd', next_odd,
          'next degree even', cases-next_odd)
    for p, h, d, b1, b2 in examples:
        print(f'nonstable p={p} u={h}/{d} B1={b1} B2={b2} mod {p**3}')


if __name__ == '__main__':
    main()
