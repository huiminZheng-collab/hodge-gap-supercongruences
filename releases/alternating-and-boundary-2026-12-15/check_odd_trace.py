"""Independent exact check of the fifth-power odd trace, Python 3.9+.

Compute T by cyclic convolution on F_p^* and C by a different convolution
on the norm-one group of F_(p^2). Compare (T-C)/2 with a quartic Jacobi
sum or zero. No input, stored tables, p-adic arithmetic, or third-party code.
"""
from math import isqrt


def check(ok, context):
    if not ok:
        raise ArithmeticError(context)


def ordinary(p, powers, phi):
    """Sum product phi(1-x_i) over ordered five-tuples of product -1."""
    row = [phi[(1-x) % p] for x in powers]
    acc = row
    for _ in range(4):
        acc = [sum(w*acc[k-i] for i, w in enumerate(row)) for k in range(p-1)]
    return acc[(p-1)//2]


def reflected(p, d, phi):
    """Sum phi(product (1-z_i)) over norm-one z_i of product -1.

    With u generating the group and product z_i = u^k, the partial product
    A = product (1-z_i) satisfies A^p = (-1)^n u^(-k) A after n factors.
    Store only the character of its coordinate on the resulting F_p-line.
    This gives O(p^2) line transitions with no enumeration of five-tuples.
    """
    # Elements (a,b) stand for a+b*sqrt(d) with d a primitive root mod p.
    def mul(x, y):
        a, b = x
        c, e = y
        return (a*c+d*b*e) % p, (a*e+b*c) % p

    def power(x, m):
        y = (1, 0)
        while m:
            if m & 1:
                y = mul(y, x)
            x = mul(x, x)
            m //= 2
        return y

    size = p+1
    for a in range(p):
        u = power((a, 1), p-1)
        roots = [(1, 0)]
        for _ in range(p):
            roots.append(mul(roots[-1], u))
        if len(set(roots)) == size:
            break
    check(len(set(roots)) == size and mul(roots[-1], u) == (1, 0)
          and roots[size//2] == (p-1, 0), (p, "norm-one generator"))

    def basis(n, k):
        # v = (-1)^n u^(-k). Choose h with h^p = v*h.
        a, b = roots[-k]
        if n % 2:
            a, b = -a % p, -b % p
        if (a, b) == (p-1, 0):
            return (0, 1)
        return (1+a) % p, -b % p  # h = 1 + conjugate(v)

    # The empty product 1 has coordinate 1/2 in the initial basis h=2.
    acc = [phi[2]]+[0]*p
    for n in range(1, 6):
        inv = [power(basis(n, k), p*p-2) for k in range(size)]
        out = [0]*size
        for i, weight in enumerate(acc):
            if not weight:
                continue
            h = basis(n-1, i)
            for j in range(1, size):  # z=1 contributes zero
                k = (i+j) % size
                a, b = roots[j]
                x, y = mul(mul(h, (1-a, -b)), inv[k])
                check(y == 0 and x != 0, (p, n, i, j, "line transition"))
                out[k] += weight*phi[x]
        acc = out
    check(basis(5, size//2) == (2, 0), (p, "final basis"))
    return phi[2]*acc[size//2]


def predicted(p, powers):
    if p % 4 == 3:
        return 0
    # chi(g^j)=i^j. Compute J(chi,chi) by counts of fourth roots of unity.
    logs = {x: i for i, x in enumerate(powers)}
    counts = [0]*4
    for x in range(2, p):
        counts[(logs[x]+logs[(1-x) % p]) % 4] += 1
    a, b = counts[0]-counts[2], counts[1]-counts[3]
    check(a*a+b*b == p, (p, "Jacobi norm"))
    return 2*p*(a*a-b*b)


def main():
    primes = [p for p in range(3, 258, 2)
              if all(p % k for k in range(3, isqrt(p)+1, 2))]
    check(len(primes) == 54 and primes[-1] == 257, "prime range")
    print("p,T,C,tau,expected")
    for p in primes:
        phi = [(pow(x, (p-1)//2, p)+1) % p-1 for x in range(p)]
        for d in range(2, p):
            powers = [pow(d, i, p) for i in range(p-1)]
            if len(set(powers)) == p-1:
                break
        check(len(set(powers)) == p-1 and phi[d] == -1, (p, "primitive root"))
        T = ordinary(p, powers, phi)
        C = reflected(p, d, phi)
        check(T % 2 == C % 2 == 1, (p, "parity"))
        tau = (T-C)//2
        expected = predicted(p, powers)
        check(max(T*T, C*C, tau*tau) <= p**5, (p, "trace bounds"))
        check(tau == expected, (p, T, C, tau, expected))
        print(p, T, C, tau, expected, sep=",")
    print("ODD_TRACE_OK primes=54 p_min=3 p_max=257")


if __name__ == "__main__":
    main()
