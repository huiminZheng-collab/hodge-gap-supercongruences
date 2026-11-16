"""Exact checks for the centered-tail / telescoping candidate, 2026-11-16.

No conjectured congruence is used to compute a sum.  Polynomial identities and
finite endpoint sums are checked over Q; towers use direct p-unit recurrence.
Run from project root: python work/brainstorm_20261116_telescoping.py
"""

if not __debug__:
    raise SystemExit("Refusing optimized Python: mathematical assertions are required.")

from fractions import Fraction as F
from math import comb


def trim(a):
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    return a


def add(a, b, factor=F(1)):
    c = [F(0)] * max(len(a), len(b))
    for i, x in enumerate(a):
        c[i] += x
    for i, x in enumerate(b):
        c[i] += factor * x
    return trim(c)


def mul(a, b):
    c = [F(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            c[i+j] += x*y
    return trim(c)


def power(a, n):
    b = [F(1)]
    for _ in range(n):
        b = mul(b, a)
    return b


def compose(a, b):
    c = [F(0)]
    for v in reversed(a):
        c = add(mul(c, b), [v])
    return trim(c)


def ev(a, x):
    ans = 0
    for v in reversed(a):
        ans = ans*x + v
    return ans


def centered_polys(d, m, eps):
    assert (-1)**m == (-1)**d * eps
    P = mul(power([1, 2], d), power([F(3,4), 1], m))
    R = power([F(-1,4), 1], m)
    T = add(mul([F(0)]*d + [F(1)], R),
            mul(power([F(1,2), 1], d), compose(R, [1, 1])), -eps)
    PJ = compose(P, [F(-1,2), -1])
    assert add(add(PJ, P, -1), T, -eps*2**d) == [0]
    avg = [a/2 for a in add(P, PJ)]
    residue = avg[:]
    Q = [F(0)] * ((len(avg)-1)//2 + 1)
    w = [F(0), F(1), F(2)]
    for k in range(len(Q)-1, -1, -1):
        if 2*k < len(residue):
            Q[k] = residue[2*k] / F(2**k)
            residue = add(residue, power(w, k), -Q[k])
    assert residue == [0]
    assert add(add(P, compose(Q, w), -1), T, eps*2**(d-1)) == [0]
    assert all(v.denominator & (v.denominator-1) == 0 for v in Q)
    return P, R, T, Q


def exact_kernel_checks():
    identities = endpoints = 0
    for d in range(2, 13):
        for eps in (-1, 1):
            for m in range(9):
                if (-1)**m != (-1)**d * eps:
                    continue
                P, R, T, Q = centered_polys(d, m, eps)
                identities += 1
                alpha = F(1)
                total = F(0)
                for k in range(31):
                    total += ev(T, k) * alpha**d * eps**k
                    alpha *= F(2*k+1, 2*k+2)
                    L = k+1
                    if L in (1, 2, 3, 5, 9, 17, 31):
                        boundary = -eps**L * L**d * alpha**d * ev(R, L)
                        assert total == boundary, (d, eps, m, L)
                        endpoints += 1
    print(f'RATIONAL_POLYNOMIAL_IDENTITIES={identities} EXACT_ENDPOINT_IDENTITIES={endpoints} FAILURES=0', flush=True)


def exact_tail_reflection_checks():
    """Rational consequences of the previously proved carry-free reflection.

    At X = -3p/2-pr, carry-free reflection gives f0(X)=(-1)^n*f_n(p(r+1)).
    The remaining tail products can then be compared exactly over Q.
    This does not independently certify the previously proved f0 identity.
    """
    alpha = lambda k: F(comb(2*k,k), 4**k)
    checks = 0
    for p in (3,5,7,11,13,17):
        n = (p-1)//2
        for r in range(5):
            X = -F(3*p,2)-p*r
            f0 = (-1)**n * alpha(p*(r+1)+n)/alpha(r+1)
            for t in range(n+1,p):
                it = p+n-t
                lhs = alpha(it)/p*f0
                for i in range(1,it+1):
                    if i != n+1:
                        lhs *= 1+F(2,2*i-1)*X
                    lhs /= 1+X/i
                rhs = (-1)**(n+1)*alpha(p*r+t)/alpha(r)/(p*(1+2*r))
                assert lhs == rhs, (p,r,t)
                checks += 1
    print(f'EXACT_TAIL_RATIONAL_REFLECTION_CHECKS={checks} FAILURES=0', flush=True)


def tower(p, d, eps, height, max_m, precision):
    modulus = p**precision
    S = [[0]*(max_m+1) for _ in range(height+1)]
    S[0][0] = 1
    acc = [0]*(max_m+1)
    unit, val = 1, 0
    layer, target = 1, p
    for k in range(p**height):
        if k:
            a, b = 2*k-1, 2*k
            while a % p == 0:
                a //= p
                val += 1
            while b % p == 0:
                b //= p
                val -= 1
            unit = unit*a*pow(b, -1, modulus) % modulus
        assert val >= 0
        if d*val < precision:
            term = pow(unit, d, modulus)*p**(d*val) % modulus
            if eps == -1 and k % 2:
                term = -term % modulus
            for m in range(max_m+1):
                acc[m] = (acc[m] + term) % modulus
                term = term*k % modulus
        if k+1 == target:
            S[layer] = acc[:]
            layer += 1
            target *= p
    return S


def modpoly_sum(poly, moments, modulus):
    return sum(v.numerator*pow(v.denominator, -1, modulus)*moments[i]
               for i, v in enumerate(poly)) % modulus


def full_tower_checks():
    cases = e_checks = w_checks = p_checks = beyond = rd_checks = 0
    tight = []
    for p, height in ((3,8), (5,6), (7,5), (11,4), (13,4)):
        for d in range(2, 9):
            for eps in (-1,1):
                ordinary = sum(pow(comb(2*t,t)*pow(4,-t,p)%p,d,p)*eps**t
                               for t in range((p-1)//2+1)) % p
                if not ordinary:
                    continue
                precision = 2*height+2
                modulus = p**precision
                max_m = d+4
                S = tower(p,d,eps,height,max_m,precision)
                cases += 1
                for j in range(1,height):
                    E = (S[j+1][0]*S[j-1][0]-S[j][0]**2) % modulus
                    assert E % p**(2*j) == 0, ('E',p,d,eps,j,E)
                    e_checks += 1
                    if j > d:
                        beyond += 1
                    if eps == (-1)**d:
                        Drd = (S[j][0]*S[j+1][d]-S[j+1][0]*S[j][d]) % modulus
                        baseline_target = min(2*j,j+d-1)
                        assert Drd % p**baseline_target == 0, ('old-base-rd',p,d,eps,j+1,Drd)
                        rd_checks += 1
                    if (p,d,eps,j) in ((5,2,-1,3),(5,2,-1,5),(3,3,-1,6)):
                        v = precision if not E else 0
                        v_arg = E
                        while v_arg and v_arg % p == 0:
                            v += 1
                            v_arg //= p
                        tight.append((p,d,eps,j,v))
                    for k in (1,2,3):
                        poly = power([F(0),F(1),F(2)],k)
                        value = (S[j][0]*modpoly_sum(poly,S[j+1],modulus)
                                 - S[j+1][0]*modpoly_sum(poly,S[j],modulus)) % modulus
                        assert value % p**(2*j) == 0, ('w',p,d,eps,j,k,value)
                        w_checks += 1
                    for m in range(5):
                        if (-1)**m != (-1)**d*eps:
                            continue
                        P, _, _, _ = centered_polys(d,m,eps)
                        value = (S[j][0]*modpoly_sum(P,S[j+1],modulus)
                                 - S[j+1][0]*modpoly_sum(P,S[j],modulus)) % modulus
                        assert value % p**(2*j) == 0, ('P',p,d,eps,j,m,value)
                        p_checks += 1
    print(f'ORDINARY_TOWERS={cases} E_CHECKS={e_checks} W_CHECKS={w_checks} CENTERED_TAIL_MOMENT_CHECKS={p_checks} SUPERCRITICAL_E_CHECKS={beyond} OLD_BASE_HIGHEST_MOMENT_CHECKS={rd_checks} FAILURES=0', flush=True)
    print('REPRESENTATIVE_VALUATIONS_(p,d,eps,s,vE)='+repr(tight), flush=True)


def boundary_counterexample():
    """The restriction d>=2 is essential, checked by direct integer binomials."""
    f5 = sum(comb(2*k,k)*pow(4,-k,25)*(-1)**k for k in range(5)) % 25
    f25 = sum(comb(2*k,k)*pow(4,-k,25)*(-1)**k for k in range(25)) % 25
    E2 = (f25-f5*f5) % 25
    assert f5 % 5 == 4 and E2 == 20
    print('D1_BOUNDARY_COUNTEREXAMPLE p=5 d=1 eps=-1 F1mod5=4 E2mod25=20', flush=True)


if __name__ == '__main__':
    exact_tail_reflection_checks()
    exact_kernel_checks()
    full_tower_checks()
    boundary_counterexample()
