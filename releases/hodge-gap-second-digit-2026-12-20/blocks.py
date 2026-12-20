"""Fixed polynomial identities and direct Bockstein tests, Python 3.9+."""

from math import comb


def require(test):
    if not test:
        raise ArithmeticError("identity failed")


def lin(k, i, j, a):
    """Coefficient of U^i V^j in (a-U-V)^k over Z."""
    if i + j > k or min(i, j) < 0:
        return 0
    return comb(k, i) * comb(k-i, j) * (-1)**(i+j) * a**(k-i-j)


def rho(a, m, n):
    """Coefficient of the degree-five polynomial in the carry calculation."""
    r = sum(lin(2, i, j, a) * lin(3, m-i, n-j, a)
            for i in range(3) for j in range(3)
            if max(m-i, n-j) < 3 and (m-i, n-j) != (0, 0))
    require(r % 3 == 0)
    return (r // 3) % 3


def mu(a, m, n):
    if m < 0 or n < 0:
        return 0
    return (m+n+1) * comb(m+n, m) * a**(m+n+2)


def finite_check():
    # Modular lifts suffice since only addition and multiplication are left.
    h = pow(2, -1, 9)
    v0 = {1: (h, h, h, 0, 0), -1: (-h, h, -h, 0, 0), 0: (0, 0, 0, 1, 0)}
    v1 = {1: (0, h, 1, 0, 0), -1: (0, -h, 1, 0, 0), 0: (0, 0, 0, 0, 1)}
    check_pair("00", v0, v0, [7, 0, -4, -13, -9, -2], [0, 1, 1])
    check_pair("01", v0, v1, [2, 6, 2, -2, -6, -2], [0, -1, 1])
    check_pair("11", v1, v1, [5, 7, 7, -2, -2, -4], [1, 0, 0])


def check_pair(label, v, other, target, carry):
    main = [0] * 6
    polys = {c: [[0]*3 for _ in range(3)] for c in range(3)}
    for a in (1, -1):
        d = 1 if a == 1 else 2
        for s, u in v.items():
            for t, w in other.items():
                main[d-s-t+1] += a * sum(
                    x*y*comb(i+j, i)*a**(i+j+1)
                    for i, x in enumerate(u) for j, y in enumerate(w))
                mat = polys[(a-s-t) % 3]
                for m in range(6):
                    for n in range(6-m):
                        coeff = -a * rho(a, m, n) * sum(
                            x*y*mu(a, i-m//3, j-n//3)
                            for i, x in enumerate(u) for j, y in enumerate(w))
                        m0, n0 = m % 3, n % 3
                        for i in range(m0+1):
                            for j in range(n0+1):
                                z = (coeff * comb(m0, i) * comb(n0, j) *
                                     s**(m0-i) * t**(n0-j))
                                mat[i][j] = (mat[i][j] + z) % 3
    require(all((x-y) % 9 == 0 for x, y in zip(main, target)))
    print(f"block={label} main mod 9={[x % 9 for x in main]}")
    for c in (0, 1, -1):
        mat = polys[c % 3]
        require(mat == [[(carry[c] * (lin(2, i, j, c) if c else int(i == j == 1))) % 3
                         for j in range(3)] for i in range(3)])
        print(f"c={c} carry={mat}")


def direct_check(P):
    b = (P-1) // 2
    e = P + b
    H = [[comb(i, j)*((i-j) % 2) % 9 if i < P else int(i == P+j)
          for i in range(e)] for j in range(b)]
    M = [[comb(i+j, i)*(1-pow(2, -i-j-1, 9)) % 9 for i in range(e)]
         for j in range(e)]
    K3 = [[2, 0, 1], [0, 2, 0], [1, 0, 0]]
    for a, h in enumerate(H):
        row = [sum(x*y for x, y in zip(h, col)) % 9 for col in M]
        require(all(x % 3 == 0 for x in row))
        for c, k in enumerate(H):
            i, j = a // 3, c // 3
            left = sum(x*y for x, y in zip(row, k))
            right = 3*K3[a % 3][c % 3]*comb(i+j, i)*int((i+j) % 2 == 0)
            require((left-right) % 9 == 0)
            require((left-3*(a+c+2)*comb(a+c, a)*int((a+c) % 2 == 0)) % 9 == 0)
    print(f"P={P} b={b} kernel and {b*b} entries verified")


if __name__ == "__main__":
    finite_check()
    for length in (3, 9, 27, 81):
        direct_check(length)
