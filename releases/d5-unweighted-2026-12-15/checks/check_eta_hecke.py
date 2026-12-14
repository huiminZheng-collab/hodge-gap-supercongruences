"""Exact finite Hecke certificate for the level 256, weight 3 eta forms.

Python >= 3.9, standard library only. No newform database, PARI or input files.
A=eta(8z), B=eta(16z), C=eta(32z), beta^2=-8. The sign s is +1 or -1.
f_s = B^12/(A*C^5) + beta*A^5*C + s*(4*B^12/(A^5*C) - 4*beta*A*C^5).
Only odd powers occur. At n = 3 mod 4 the stored coefficient omits beta.
"""
from math import gcd


def check(ok, context):
    if not ok:
        raise ArithmeticError(context)


LEVEL = 256
WEIGHT = 3
BOUND = WEIGHT*(LEVEL+LEVEL//2)//12
PRIMES = [p for p in range(2, BOUND+1) if all(p % j for j in range(2, p))]
LIMIT = BOUND*max(PRIMES)
SIZE = LIMIT//8 + 1
TEST = (5, 7, 11, 13, 17, 19, 23, 31, 73, 137, 257, 337)
SIX = (5, 7, 11, 17, 23, 31)


def eta_checks():
    """Newman congruences, character and every cusp denominator."""
    rows = ((-1, 12, -5), (5, 0, 1), (-5, 12, -1), (1, 0, 5))
    scale = (8, 16, 32)
    for shift, exponents in zip((1, 3, 5, 7), rows):
        factors = list(zip(scale, exponents))
        check(sum(exponents) == 2*WEIGHT, "weight")
        check(sum(d*r for d, r in factors) == 24*shift, "shift")
        check(sum((LEVEL//d)*r for d, r in factors) % 24 == 0, "reciprocal")
        check(sum((d.bit_length()-1)*r for d, r in factors) % 2 == 0, "character")
        orders = []
        for j in range(9):
            c = 2**j
            num = sum(gcd(c, d)**2*(LEVEL//d)*r for d, r in factors)
            den = 24*c*gcd(c, LEVEL//c)
            check(num > 0 and num % den == 0, ("order", c, exponents))
            orders.append(num//den)
        print("CUSP", shift, *orders, sep=",")


def euler(step):
    """Euler pentagonal expansion of prod_{n>0}(1-Q^(step*n)), Q=q^8."""
    coeffs = [1] + [0]*(SIZE-1)
    k = 1
    while step*k*(3*k-1)//2 < SIZE:
        for u in (3*k-1, 3*k+1):
            j = step*k*u//2
            if j < SIZE:
                coeffs[j] = (-1)**k
        k += 1
    return coeffs


def mul(x, y):
    sparse = [(i, a) for i, a in enumerate(y) if a]
    result = [0]*SIZE
    for j, b in enumerate(x):
        if b:
            for i, a in sparse:
                if i+j >= SIZE:
                    break
                result[i+j] += a*b
    return result


def power(x, k):
    out = [1]+[0]*(SIZE-1)
    for _ in range(k):
        out = mul(out, x)
    return out


def divide(x, y):
    check(y[0] == 1, "nonunit denominator")
    out = x.copy()
    for j in range(1, SIZE):
        out[j] -= sum(out[j-i]*y[i] for i in range(1, j+1))
    check(mul(out, y) == x, "division check")
    return out


def coefficients():
    A, B, C = (euler(i) for i in (1, 2, 4))
    B12 = power(B, 12)
    d3 = mul(power(A, 5), C)
    d7 = mul(A, power(C, 5))
    d1 = divide(B12, d7)
    d5 = divide(B12, d3)
    forms = []
    for s in (1, -1):
        f = [0]*(LIMIT+1)
        for i, series, factor in ((1, d1, 1), (3, d3, 1), (5, d5, 4*s), (7, d7, -4*s)):
            for j, value in enumerate(series):
                if i+8*j <= LIMIT:
                    f[i+8*j] = factor*value
        check(f[1] == 1 and f[3] == 1 and f[5] == 4*s, "normalization")
        forms.append(f)
    return forms


def verify_hecke(f):
    # T_ell includes U_2 when ell = 2. Products of two omitted beta's give -8.
    for ell in PRIMES:
        for n in range(1, BOUND+1):
            lhs = f[n*ell]
            if ell != 2 and n % ell == 0:
                lhs += (-1)**((ell-1)//2)*ell**2*f[n//ell]
            rhs = f[n]*f[ell]*(-8 if n % 4 == ell % 4 == 3 else 1)
            check(lhs == rhs, ("Hecke", f[5], ell, n, lhs, rhs))


def main():
    check((BOUND, len(PRIMES), LIMIT) == (96, 24, 8544), "Sturm range")
    eta_checks()
    f, g = coefficients()
    # Coefficients at n=3 mod 4 have the factor b=-2*sqrt(-2) removed.
    # At n=25 the Hecke value -9 differs from the printed +9.
    check(f[1:30:2] == [1,1,4,-4,1,-5,20,4,-10,5,32,4,-9,10,20], "expansion")
    check(f[25]==f[5]**2-25, "Hecke at 25")
    verify_hecke(f)
    verify_hecke(g)
    for n in range(1, LIMIT+1, 2):
        check(g[n] == (1 if n % 8 in (1, 3) else -1)*f[n], ("twist", n))
    print("p,a_p_squared,even_trace,det_over_p6,charpoly_X_coefficient")
    for p in TEST:
        epsilon = (-1)**((p-1)//2)
        delta = (-1)**((p*p-1)//8)
        a2 = f[p]**2*(-8 if p % 4 == 3 else 1)
        E = delta*(a2-epsilon*p*p)
        eta = epsilon*delta
        print(p, a2, E, eta, eta*p*p*E, sep=",")
    check(set(SIX) <= set(TEST), "missing comparison prime")
    print("ETA_HECKE_OK forms=2 bound=96 primes=24 coefficients=8544 comparisons=4608")


if __name__ == "__main__":
    main()
