"""Finite checks of Hasse-Witt, invariant weights and the Cech power law."""
from math import comb


def require(cond, where):
    if not cond:
        raise ValueError(where)


def check(p):
    d = 5 if p == 2 else p+1
    triples = [(i, j, d-i-j) for i in range(1, d) for j in range(1, d-i)]
    require(len(triples) == (d-1)*(d-2)//2, "basis")
    matrix = {}
    for x in triples:
        # In f^(p-1) x^(-pa) y^(-pb) z^(-pc) keep only negative powers.
        col = {}
        for i in range(min((p*x[0]-1)//d, p-1)+1):
            for j in range(min((p*x[1]-1)//d, p-1-i)+1):
                h = p-1-i-j
                y = (p*x[0]-d*i, p*x[1]-d*j, p*x[2]-d*h)
                if y[2] > 0:
                    col[y] = (comb(p-1, i)*comb(p-1-i, j)) % p
        matrix[x] = col
    count = sum(bool(c) for c in matrix.values())
    require(count == (3 if p == 2 else 0), "first power")
    require(all(not matrix[y] for c in matrix.values() for y in c), "square")
    weights = [(a, b) for a in range(2*d-5) for b in range(2*d-5-a)
               if (a+2) % d == 0 and (b+2) % d == 0]
    require(not weights, "bicanonical")
    for t in range(1, 9):
        # Compare universal polynomial coefficients, including the term at 2.
        modulus = p**(t+2)
        for i in range(1, min(p**t, t+1)+1):
            lhs = comb(p**t, i)*p**i % modulus
            rhs = p**(t+1) if i == 1 or (p == 2 and i == 2) else 0
            require(lhs == rhs, ("transition", p, t, i))
    return count


if __name__ == "__main__":
    primes = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41)
    print("FERMAT primes", primes)
    print("NONZERO_COLUMNS", [check(p) for p in primes])
    print("F^2 columns 0   bicanonical invariants 0   powers t 1..8")
