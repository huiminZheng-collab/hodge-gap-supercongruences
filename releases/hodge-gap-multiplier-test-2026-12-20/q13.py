"""p=13, four half parameters plus 1/4 and 3/4, and 156k extra halves.

Run with python -B q13.py. Standard library only. Compute q by translation
in F_13[X]/(X^3), independently compute the sums via central binomials.
"""
from math import comb


p = 13
modulus = p**4
one = (1, 0, 0)
zero = (0, 0, 0)


def check(test, label):
    if not test:
        raise ArithmeticError(label)


def multiply(f, g):
    return tuple(sum(f[i]*g[j-i] for i in range(j+1)) % p for j in range(3))


def power(f, n):
    h = one
    while n:
        if n & 1:
            h = multiply(f, h)
        f = multiply(f, f)
        n //= 2
    return h


def binomial(t, upper):
    # binom(X+t+u, u), u=[upper-1]_p
    u = (upper-1) % p
    h = one
    for j in range(1, u+1):
        inv = pow(j, -1, p)
        h = multiply(h, ((t+j)*inv % p, inv, 0))
    return h


def translation(k):
    q = [[0]*3 for _ in range(3)]
    # The common prefactor (1-X^12)^(-d/2) is 1 in this ring.
    for t in range(p):
        half = binomial(t, pow(2, -1, p))
        check(power(half, 156) == (one if half[0] else zero), 'half power')
        if not half[0]:
            check(power(half, 4) == zero, 'half vanishing')
        h = power(half, 4+156*k)
        for a in (1, 3):
            h = multiply(h, binomial(t, a*pow(4, -1, p)))
        for j in range(3):
            for i in range(3):
                q[i][j] = (q[i][j]+h[i]) % p
            h = multiply(h, (t, 1, 0))
    return q


def central_binomials():
    # C(n)=binom(2n,n), C(n+1)/C(n)=2(2n+1)/(n+1).
    # Keep the unit separately even while C(n) vanishes modulo p^4.
    v, u = 0, 1
    values = [1]
    for n in range(2*(modulus-1)):
        num, den = 2*(2*n+1), n+1
        while num % p == 0:
            num //= p
            v += 1
        while den % p == 0:
            den //= p
            v -= 1
        check(v >= 0, 'binomial valuation')
        u = u*num*pow(den, -1, modulus) % modulus
        values.append(u*p**v % modulus)
    return values


def direct_sums(k, values):
    # A_n=C(n)^(5+156k) C(2n) / 2^((14+312k)n).
    exp, scale = 5+156*k, 14+312*k
    step = pow(2, -scale, modulus)
    factor, total = 1, 0
    sums = {}
    for n in range(modulus):
        term = pow(values[n], exp, modulus)*values[2*n]*factor % modulus
        if n < p**2:
            direct = (pow(comb(2*n, n), exp, modulus)*comb(4*n, 2*n)
                      *pow(2, -scale*n, modulus)) % modulus
            check(term == direct, ('direct binomial', n))
        total = (total+term) % modulus
        factor = factor*step % modulus
        if n+1 in (1, 2, p, 2*p, p**2, p**3, p**4):
            sums[n+1] = total
    return sums


def main():
    values = central_binomials()
    for k in (0, 1, 2):
        q = translation(k)
        check(q == [[11, 0, 10], [8, 0, 3], [0, 0, 12]], 'q')
        sums = direct_sums(k, values)
        check(sums[p] % p == q[0][0] != 0, 'ordinary')
        # Only the ordinary slope-one precision is used to recover gamma.
        gamma = sums[p**4]*pow(sums[p**3], -1, modulus) % modulus
        err1 = (sums[p]-gamma*sums[1]) % (p**2)
        err2 = (sums[p**2]-gamma*sums[p]) % (p**4)
        errN = (sums[2*p]-gamma*sums[2]) % (p**2)
        check((err1, err2, errN) == (0, 0, 91), 'errors')
        check(errN == p*((sums[2]-1)*q[1][0] % p), 'first minor sign')
        print('k', k, 'd', 6+156*k, 'q', q)
        print('F(N) mod 13^4', sums)
        print('gamma mod 13^4', gamma)
        print('N=1 errors mod 13^2,13^4', err1, err2)
        print('N=2 error mod 13^2', errN, 'divided by 13 mod 13', errN//p)


if __name__ == '__main__':
    main()
