"""The low digit shift with half parameters, retaining all coefficients modulo 9."""
from math import comb


def power(a, n, g):
    return [comb(n, i)*pow(a, n-i, 9) % 9 if i <= n else 0 for i in range(g)]


def mul(u, v):
    return [sum(u[j]*v[i-j] for j in range(i+1)) % 9 for i in range(len(u))]


def combine(weights, vectors):
    return [sum(a*b for a, b in zip(weights, row)) % 9 for row in zip(*vectors)]


def matrix(h):
    g = (h-1)//2
    rows = []
    one = power(1, 0, g)
    den_inv = [5*pow(-5, i, 9) % 9 for i in range(g)]
    assert mul(den_inv, power(2, 1, g)) == one
    terms = [power(1, h, g), power(5, h, g)]
    c = mul(mul(terms[1], power(6, h, g)), one)
    for _ in range(h):
        c = mul(c, den_inv)
    assert c == [0]*g
    for j in range(g):
        a = mul(terms[0], power(1, j, g))
        b = mul(terms[1], power(2, j, g))
        rows.append(combine([1, 1], [a, b]))
    return rows


def check():
    odd = matrix(25)
    even = matrix(24)
    f = [0, 0, 1, 0, 1, 0, 1, 0, 1]
    t = [0, 1, 0, -1, 1, 0, 1, 1, 0, 0, -1]
    lift = [a+3*b for a, b in zip(f+[0, 0], t)]
    first = combine(f, odd)
    second = combine(t, odd)
    assert first == [3, 3, 6, 6, 0, 3, 3, 3, 3, 0, 3, 0]
    assert [x % 3 for x in second] == [2, 2, 1, 1, 0, 2, 2, 2, 2, 0, 2, 0]
    assert combine(lift, odd) == [0]*12
    print("25, lifted", combine(lift, odd))
    out = combine([0]+f, even)
    assert out == [0]*5+[3, 0, 0, 0, 6, 0]
    assert all(col[5] % 3 == 0 for col in even)
    print("24, shifted", out, "row 5 vanishes mod 3")
    low = matrix(8)
    high = matrix(9)
    assert all(col[1] % 3 == 0 for col in low)
    assert high[0] == [0, 0, 0, 6]
    assert low[1] == [6, 6, 6]
    print("9 and 8", high[0], low[1], "row 1 vanishes mod 3")


if __name__ == "__main__":
    check()
