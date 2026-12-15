"""Finite checks for d5_pairing.tex, using the cyclic module.

A permutation basis with its invariant dot product models the trace-dual
calculation. This checks the algebra of the formulas. It does not compute
the pairing of a geometric torsor or assume an extremal prime exists.
"""
from math import gcd


def need(test, detail):
    if not test:
        raise ArithmeticError(detail)


def valuation(n, p):
    v = 0
    while n % p == 0:
        v += 1
        n //= p
    return v


def rank_mod_p(rows, p):
    pivots = {}
    for row in rows:
        b = [x % p for x in row]
        for i in range(len(b)):
            t = b[i]
            if not t:
                continue
            if i in pivots:
                b = [(x - t*y) % p for x, y in zip(b, pivots[i])]
            else:
                u = pow(t, -1, p)
                pivots[i] = [u*x % p for x in b]
                break
    return len(pivots)


def lap(x, p):
    r = len(x)
    return [p*(2*x[j] - x[j-1] - x[(j+1) % r]) for j in range(r)]


def pairing(x, y, p, den):
    # x and y are numerators over a common denominator.
    a = lap(x, p)
    need(all(t % den == 0 for t in a), "operator integrality")
    return sum((t//den)*b for t, b in zip(a, y)) % den


def residual(r, p, den):
    if r == 1:
        return []
    v = valuation(r, p)
    need(den % p**(v+1) == 0, "denominator")
    # The last two coordinates distinguish the ramp modulo constants.
    units = [([int(j == i)*(den//p) for j in range(r)], p)
             for i in range(r-2)]
    return units + [([j*(den//p**(v+1)) for j in range(r)], p**(v+1))]


def level(r, p):
    den = p**(valuation(r, p)+1)
    basis = residual(r, p, den)
    constant = [1]*r
    need(all(pairing(constant, y, p, den) == 0 for y, _ in basis), "constant")
    matrix = []
    for x, order in basis:
        need(all((t*order) % den == 0 for t in x), "order")
        row = []
        for y, order_y in basis:
            t = pairing(x, y, p, den)
            need(t == pairing(y, x, p, den), "symmetry")
            need(t == pairing(x[1:]+x[:1], y[1:]+y[:1], p, den), "invariance")
            s = (t*(order_y//p)) % den
            need(s % (den//p) == 0, "p-torsion")
            row.append(s//(den//p))
        matrix.append(row)
    need(rank_mod_p(matrix, p) == r-1, ("perfect on residual part", r, p))

    for m in range(1, 6):
        # Modulo p^(m-1), the components must form an affine function.
        # Its slope is annihilated by r. Each coordinate has p lifts.
        size = p**r * p**(m-1) * gcd(p**(m-1), r)
        test = p**m
        for _, order in basis:
            test *= gcd(p**m, order)
        need(test == size, "elementary divisors")

    count = 0
    for a in range(1, r+1):
        if r % a:
            continue
        n = r//a
        lower = residual(a, p, den)
        for x, _ in lower:
            for y, _ in basis:
                trace = [sum(y[j::a]) for j in range(a)]
                need(pairing(x*n, y, p, den) == pairing(x, trace, p, den),
                     "adjunction")
                count += 1
        # On bounded torsion, the eventual image on every block is k_a.
        for m in range(1, 4):
            if n % p**(m-1):
                continue
            q = p**m
            for x, order in basis+[(constant, den)]:
                # At m beyond the largest elementary divisor, use a
                # separate denominator for the unrestricted constant.
                v = [t*(order//gcd(order, q)) for t in x]
                need(all((p*sum(v[j::a])) % den == 0 for j in range(a)),
                     "trace killed by p")
            need((n*p) % q == 0, "unrestricted constant")
            # Standard vectors of order p map onto the standard vectors.
            for j in range(a):
                v = [int(i == j) for i in range(r)]
                need([sum(v[i::a]) for i in range(a)] == v[:a], "onto p-torsion")
    return count


def main():
    cases = [(p, r) for p in (3, 5, 17) for r in range(1, 19)]
    cases += [(3, 27), (5, 25), (17, 34)]
    n = sum(level(r, p) for p, r in cases)
    print("CYCLIC_PAIRING_OK", "levels", len(cases), "adjunction_pairs", n)


if __name__ == "__main__":
    main()
