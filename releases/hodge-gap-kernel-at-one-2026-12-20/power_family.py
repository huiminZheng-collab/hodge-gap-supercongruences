"""Odd prime powers with one non-half orbit. Standard library only.
Run python -B power_family.py in Python 3.10 or later.
"""
from math import comb
from fractions import Fraction as F


def require(test, *data):
    if not test:
        raise ArithmeticError(data)


def reduce(x, mod):
    return x.numerator*pow(x.denominator, -1, mod) % mod


def phi_rows(p, k, m, n):
    """Coefficients of H_1 below X^n modulo p^4 via unit products."""
    d, mod = p**k, p**4
    require(n < p**(k+1), 'power exponent precision')

    def multiply(a, b):
        r = [0]*min(n, len(a)+len(b)-1)
        for i, v in enumerate(a):
            if v:
                for j, x in enumerate(b[:n-i]):
                    r[i+j] += v*x
        return [x % mod for x in r]

    def power(a, s):
        y = [1]
        while s:
            if s % 2:
                y = multiply(y, a)
            s //= 2
            if s:
                a = multiply(a, a)
        return y

    params = [(1, 2, d-2), (1, m, 1), (m-1, m, 1)]
    # Include a complete block of length p^4 with exponent -d/2.
    modulus = mod*p**k
    full_power = (-d*pow(2, -1, modulus)) % modulus
    W = [1]
    for a, b, t in params+[(0, 1, full_power)]:
        f = [1]
        for j in range(1, (a*pow(b, -1, mod)-1) % mod+1):
            if j % p:
                u = pow(j, -1, mod)
                f = [(x+y*u) % mod for x, y in zip(f+[0], [0]+f)][:n]
        W = multiply(W, power(f, t))

    # Pass from digit b to b+1 via (X+b+a)/(X+b+1).
    H = [0]*n
    for b in range(p):
        for i, v in enumerate(W):
            H[i] = (H[i]+v) % mod
        if b == p-1:
            break
        for a, denom, t in params:
            u = pow(b+1, -1, mod)
            v = (a*pow(denom, -1, mod)+b) % mod
            q = [v*u % mod]
            for i in range(1, n):
                q.append(u*((i == 1)-q[-1]) % mod)
            W = multiply(W, power(q, t))
    return H


def lambda_z(p, k, m, r):
    """lambda(z) modulo p^r by direct sums at length p^r."""
    a = F(1, m)
    d = p**k
    mod = p**r
    x = y = F(1)
    den = num = 0
    for i in range(mod):
        t = pow(reduce(x, mod), d-2, mod)*reduce(y, mod) % mod
        num += i*t
        den += t
        x *= F(2*i+1, 2*i+2)
        y *= (a+i)*(1-a+i)/(1+i)**2
    return num*pow(den, -1, mod) % mod


def check(p, k, m):
    d = p**k
    w = d-1
    n = w+4
    H = phi_rows(p, k, m, n)
    z = lambda_z(p, k, m, 3)
    sigma2 = (F(1, m)-F(1, 2))**2

    def Q(i):
        # Coefficient at degree d-i.
        return (F(comb(d, i), 2**i)
                - (F(comb(d-2, i-2), 2**(i-2))*sigma2 if i >= 2 else 0))

    # Reduce the high terms of U1 after dividing through by p^(w-2).
    Y = {i: F(H[i]*p**(i-w+2)) for i in range(w-2, n)}
    for i in range(n-1, w-1, -1):
        t = Y[i]/(i-w+F(d, 2))
        for s in range(w-2, i+1):
            Y[s] -= t*sum(Q(i+1-s-j)*comb(i-w, j)
                          for j in range(min(i-w, i+1-s)+1))
        require(not Y[i], 'division', i)
    require(Y[w-1].denominator % p, 'top row valuation')
    obs = ((1-F(d, 2))*Y[w-2]
           -(F(d, 2)-1-Q(2)+(F(d, 2)-2)*z)*Y[w-1])
    v = reduce(obs, p**3)
    require(v, 'zero obstruction', p, k, m)
    h = p//2
    u = (-1)**(h-1)*pow(h, -1, p) % p
    b = u*sum(pow(j, -1, p) for j in range(1, h)) % p
    require(u == H[0] % p and b == H[1] % p and b, 'first rows')
    s = reduce(sigma2, p*p)
    diff = (s-2*z) % (p*p)
    require(diff and not diff % p, 'tail scalar')
    print(p, k, m, u, b, s, z % (p*p), diff, v)


if __name__ == '__main__':
    print('p k m q00 q10 sigma2_mod_p2 lambda_z_mod_p2 difference_mod_p2 E_scaled_mod_p3')
    for p, m in [(5, 3), (5, 4), (7, 3)]:
        for k in [2, 3]:
            check(p, k, m)
