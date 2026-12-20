"""Finite consistency checks for quotient.md and low-primes.md.
Standard library only. Run python -B endpoint_check.py in this directory.
"""
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, product
from math import comb


def check(condition, *details):
    if not condition:
        raise ArithmeticError(details)


@lru_cache(None)
def trace_coeff(p, n, i):
    # [X^i] sum_{t in F_p} (X+t)^n
    return -comb(n, i) % p if n > i and (n-i) % (p-1) == 0 else 0


def matrix(p, thresholds, length):
    # Complementarity makes the [a-1]_p and [-a]_p multisets equal.
    D = [1]
    for upper in thresholds:
        for j in range(1, upper+1):
            inv = pow(j, -1, p)
            D = [(x+inv*y) % p for x, y in zip(D+[0], [0]+D)]
    delta = len(thresholds)*pow(2, -1, p) % p
    check(length <= 2*(p-1), 'only one prefactor correction')
    q = [[0]*length for _ in range(length)]
    for i in range(length):
        for n in range(i+p-1, len(D)+length-1, p-1):
            term = trace_coeff(p, n, i)
            for j in range(max(0, n-len(D)+1), min(n+1, length)):
                q[i][j] = (q[i][j]+term*D[n-j]) % p
        if i >= p-1:
            q[i] = [(x+delta*y) % p for x, y in zip(q[i], q[i-p+1])]
    return q


def low_primes():
    total = ordinary = det_pass = success = 0
    # For a fixed linear factor, powers in F_5[X]/X^3 are periodic
    # modulo 20 after exponent 2. Extra representatives cover d>=3.
    for a, b in product(range(23), range(1, 23)):
        if a+2*b < 3:
            continue
        total += 1
        q = matrix(5, [2]*a+[1, 3]*b, 3)
        (u, v, w), (x, y, z), (f, g, h) = q
        ok = (a % 5 == 1 and b % 5 == 4 and (a+b) % 4 == 0)
        if not u:
            check(not ok, a, b)
            continue
        ordinary += 1
        if (u*y-v*x) % 5 or (u*(y*h-z*g)-v*(x*h-z*f)+w*(x*g-y*f)) % 5:
            check(not ok, a, b)
            continue
        det_pass += 1
        check((y == 0) == ok == (x == y == 0 and (z*f) % 5 == (z*g) % 5 == 0),
              a, b, q)
        success += int(ok)
    print('p=5 representatives, ordinary, two determinants, all layers',
          total, ordinary, det_pass, success)
    q = matrix(7, [3]*13+[2, 4]*5+[1, 5]*3, 3)
    check(q == [[4, 3, 3], [0, 0, 2], [4, 3, 6]], 'p=7 example')
    print('p=7 first-layer example', q)


def row_tests(p, d):
    w, e = d-1, d//2
    delta = d*pow(2, -1, p) % p
    count = 0
    for pair in combinations_with_replacement(range((p+1)//2), e):
        thresholds = list(pair)+[p-1-x for x in pair]+[p//2]*(d % 2)
        q = matrix(p, thresholds, w)
        for i in range(e, w):
            shift = i-p+1
            predicted = ([(delta-shift)*x % p for x in q[shift]]
                         if shift >= 0 else [0]*w)
            last = w
            if i == e and d % 2:
                last = p if d == p+2 else p+1
            check(q[i][:last] == predicted[:last], 'row', p, d, pair, i)
        if d == p+4:
            check(not q[e-1][0] and q[e-1][1], 'special row', p, d, pair)
        count += 1
    return count


def index_tests(p, d):
    w, e = d-1, d//2
    h = [i+int(i >= e) for i in range(w)]
    count = special = 0
    # The extra line is mandatory for even d.
    for flags in product((0, 1), repeat=w//2-3):
        low = [1]+[j+3 for j, flag in enumerate(flags) if flag]
        J = sorted(low+[w-1-i for i in low]+([e-1] if d % 2 == 0 else []))
        for I in combinations(range(1, w), len(J)):
            if any(i < j for i, j in zip(I, J)):
                continue
            gain = sum(h[i]-h[j] for i, j in zip(I, J))+int(1 in I)
            if d == p+2:
                # If a top column is needed for a quotient basis,
                # a minor avoiding this column has another extra digit.
                gain += int(p not in I)-int(e in I)
            elif d == p+3:
                gain -= int(p in I and 1 not in I)+int(p+1 in I and 2 not in I)
                if gain == 0:
                    check(set(I) == (set(J)-{1}) | {2}, 'exception', I, J)
                    special += 1
                    gain += 1
            elif d == p+4:
                gain -= int(p in I and 1 not in I)+int(p+2 in I and 3 not in I)
                gain -= int(e in I and e-1 not in I)
            check(gain >= 1, 'index gain', p, d, J, I)
            count += 1
    return count, special


if __name__ == '__main__':
    low_primes()
    for prime in (5, 7, 11):
        for dimension in range(prime+2, prime+5):
            n = row_tests(prime, dimension)
            m, k = index_tests(prime, dimension)
            print('p d', prime, dimension, 'threshold multisets', n,
                  'index pairs', m, 'exceptional pairs', k)
