"""Independent check of the 49 residual top-row obstructions.

Run python -B rows_independent.py with screen.txt and last_rows.txt beside
this script. Optionally supply the directory containing those two files.
Only the standard library is used. No other verification code is imported.
"""
from ast import literal_eval
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from math import comb, factorial, gcd, prod
from pathlib import Path
import sys


def require(condition, *data):
    if not condition:
        raise ArithmeticError(data)


def split_unit(value, p):
    require(value != 0, 'unexpected zero')
    e = 0
    while value % p == 0:
        value //= p
        e += 1
    return e, value


@lru_cache(None)
def lagrange_numerators(n):
    # Coefficients of (n-1)! times the Lagrange basis at 0,...,n-1.
    columns = []
    for i in range(n):
        row = [(-1)**(n-1-i)*comb(n-1, i)]
        for j in range(n):
            if i != j:
                row = [x-j*y for x, y in zip([0]+row, row+[0])]
        columns.append(row)
    return list(zip(*columns))


def interpolate(values, p, modulus):
    # The input values include v_p((n-1)!) guard digits.
    n = len(values)
    e, unit = split_unit(factorial(n-1), p)
    inv = pow(unit, -1, modulus)
    out = []
    for row in lagrange_numerators(n):
        a = sum(x*y for x, y in zip(row, values))
        require(a % p**e == 0, 'interpolation guard')
        out.append((a//p**e)*inv % modulus)
    return out


def digit_weights(params, p, n, guard):
    # Store A_k as its valuation and its unit modulo guard, then take
    # A_(pi+b)/A_i. The digit ratios are integral by the digit formula.
    values = [(0, 1)]
    den = prod(m for a, m in params)
    for k in range(p*n-1):
        ta, ua = split_unit(prod(a+k*m for a, m in params), p)
        tb, ub = split_unit(den*(k+1)**len(params), p)
        t, u = values[-1]
        values.append((t+ta-tb, (u*ua*pow(ub, -1, guard)) % guard))
    weights = []
    for i in range(n):
        t, u = values[i]
        inv = pow(u, -1, guard)
        block = values[p*i:p*i+p]
        require(all(a >= t for a, b in block), 'digit valuation')
        weights.append([p**(a-t)*b*inv % guard for a, b in block])
    return weights


def verify_row(p, d, D):
    require(p in (5, 7, 11) and 7 <= d <= 24, 'range', p, d)
    require(all(2 <= m < p for m in D), 'denominators', D)
    params = [(a, m) for m in D for a in range(1, m) if gcd(a, m) == 1]
    require(d == len(params), 'dimension', D)
    Q = [Fraction(1)]
    for a, m in params:
        Q = [y+Fraction(a, m)*z for y, z in zip([0]+Q, Q+[0])]

    w, L = d-1, 11
    n = w+12
    modulus = p**n
    guard = modulus*p**split_unit(factorial(n-1), p)[0]
    weights = digit_weights(params, p, n, guard)
    y = interpolate([sum(row) % guard for row in weights], p, modulus)
    require(y[0] % p and all(u % p**i == 0 for i, u in enumerate(y)),
            'ordinary and row valuations')

    # Interpolation gives the remainder modulo the monic node polynomial.
    # The omitted terms have all coefficients in p^n. For reduction of
    # z^(w+j) the falling-factorial bound is floor(log_p(d+2j)).
    # It is <= 2 for j <= 12 and grows by at most one at each further step.
    # Thus the two highest rows are known modulo p^(w+10).
    y = [Fraction(z) for z in y]
    for i in range(n-1, w-1, -1):
        k = i-w
        v = y[i]/(k+Fraction(d, 2))
        # Add v times z^(d+k)-Q(z)(z+1)^k. Degree d+k cancels.
        for j in range(i+1):
            y[j] -= v*sum(Q[r]*comb(k, j-r)
                          for r in range(max(0, j-k), min(d, j)+1))
        require(y[i] == 0, 'difference reduction')

    # Monomial matrix modulo p^L. Its powers recover the constant
    # terms of U^L applied to 1 and z. The normalized dual iteration
    # contracts by 1/p, so the ratio gives lambda(z) modulo p^L.
    small = p**L
    columns = []
    for j in range(L):
        vals = [sum(u*(i*p+b)**j for b, u in enumerate(row)) % guard
                for i, row in enumerate(weights[:L])]
        columns.append(interpolate(vals, p, small))
    ell = [1]+[0]*(L-1)
    for _ in range(L):
        ell = [sum(u*v for u, v in zip(ell, col)) % small for col in columns]
    lam_z = ell[1]*pow(ell[0], -1, small) % small

    a, b = y[w-2:w]
    require(b.denominator % p and b.numerator % p**(w-2) == 0,
            'insufficient top row valuation')
    c0 = 1-Fraction(d, 2)
    lam_h1 = (Fraction(d, 2)-2)*lam_z-c0-Q[-3]
    obstruction = c0*a-lam_h1*b
    require(obstruction.denominator % p, 'nonintegral obstruction')
    t, u = split_unit(obstruction.numerator, p)
    require(t < w-2+L, 'insufficient precision', p, d, t)
    return t, u*pow(obstruction.denominator, -1, p) % p


def main(folder):
    def records(name):
        lines = (folder/name).read_text(encoding='utf-8-sig').splitlines()
        return [line for line in lines if line.startswith('residual ')]

    residual = records('screen.txt')
    expected = records('last_rows.txt')
    require(len(residual) == len(set(residual)) == len(expected) == 49,
            'residual inventory')
    counts = Counter()
    for case, reference in zip(residual, expected):
        _, p, d, data = case.split(' ', 3)
        p, d, D = int(p), int(d), literal_eval(data)
        result = verify_row(p, d, D)
        require(reference.startswith(case+' '), 'case or order', case)
        require(result == literal_eval(reference[len(case)+1:]), 'mismatch', case)
        counts[p, d, result[0]] += 1
    print('p d valuation multiplicity')
    for (p, d, t), count in sorted(counts.items()):
        print(p, d, t, count)
    print('matched cases, valuations and leading digits', len(residual))


if __name__ == '__main__':
    main(Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parent)
