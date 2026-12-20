"""Slope-one-half witnesses for odd all-half data at 3 and 31.
Run python -B odd_half.py in Python 3.10+ with no external packages.
"""
from math import comb


def require(condition, *data):
    if not condition:
        raise ArithmeticError(data)


def harmonic_rows(p, r):
    # r is an exponent residue on units, not the actual multiplicity.
    h = p//2
    m = s = harmonic = 0
    for b in range(1, h+1):
        harmonic = (harmonic+pow(b, -1, p)) % p
        wt = pow((-1)**b*comb(h, b), r, p)
        m = (m+b*wt) % p
        s = (s-2*wt*harmonic) % p
    return m, s


def translated_rows(p, d):
    # Differentiate the single binomial at each translate in F_p.
    # Use the actual d >= 5 also when d = 1 mod p-1.
    total = m = s = 0
    for b in range(p):
        value, deriv = 1, 0
        for j in range(1, p//2+1):
            inv = pow(j, -1, p)
            factor = (b+j)*inv % p
            value, deriv = value*factor % p, (deriv*factor+value*inv) % p
        wt = pow(value, d, p)
        total += wt
        m += b*wt
        s += pow(value, d-1, p)*deriv
    require(total % p == 0, p, d, 'first block')
    return m % p, s % p


def direct(p, d):
    # Exact central binomial coefficients followed by modular powers.
    mod = p*p
    terms = [pow(comb(2*k, k)*pow(4, -k, mod), d, mod) for k in range(mod)]
    Fp, F2p, Fpp = (sum(terms[:a]) % mod for a in (p, 2*p, mod))
    require(Fp % p == 0 and Fpp % p == 0, p, d, 'truncations')
    q01 = sum(j*terms[j] for j in range(p)) % p
    delta = ((F2p-Fp)*pow(terms[1], -1, mod)-Fp) % mod
    require(delta % p == 0, p, d, 'first difference')
    return q01, delta//p, Fpp//p


def check(p, d):
    require(p in (3, 31) and d >= 5 and d % 2, p, d)
    m, s = harmonic_rows(p, d % (p-1))
    require(translated_rows(p, d) == (m, s), p, d, 'translation')
    q10 = d*s % p
    product = m*q10 % p
    require(direct(p, d) == (m, q10, product), p, d, 'direct')
    return m, s, q10, product


def main():
    for p in (3, 31):
        print('p residue M S M*S')
        allowed = []
        for r in range(1, p, 2):
            # Positive representatives with at least five parameters.
            for d in (r+2*(p-1), r+3*(p-1)):
                m, s, _, _ = check(p, d)
            print(p, r, m, s, m*s % p)
            if m*s % p:
                allowed.append(r)
        expected = ([1] if p == 3 else
                    [r for r in range(1, 31, 2) if r not in (1, 3, 11)])
        require(allowed == expected, p, 'eligible residues')
    print('d p q01 q10 F(p^2)/p mod p')
    for d in range(13, 30, 2):
        m, s, q10, product = check(31, d)
        require(product, d, 'missing slope witness')
        print(d, 31, m, q10, product)


if __name__ == '__main__':
    main()
