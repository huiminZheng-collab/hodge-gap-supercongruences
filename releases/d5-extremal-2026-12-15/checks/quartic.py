"""Finite checks for the quartic ray test. Run next to tower.py with Python 3.10+.

The quaternion calculation and the quartic ring calculation use different
multiplications. No global conjugation is used in forming the commutator
subgroup of a quartic subgroup.
"""
from itertools import combinations
from math import isqrt

from tower import ONE, coefficient, inv, pair, prod, require, v2


def derived(gens):
    """Derived subgroup in the Hamilton quotient modulo 256."""
    def mul(a, b):
        return prod(a, b, 256)

    seeds = [mul(mul(g, h), inv(mul(h, g))) for g, h in combinations(gens, 2)]
    subgroup = {ONE}
    generators = []
    for z in seeds:
        if z in subgroup:
            continue
        generators.append(z)
        seeds.extend(mul(mul(g, z), inv(g)) for g in gens)
        queue = list(subgroup)
        for h in queue:
            for g in generators:
                a = mul(h, g)
                if a not in subgroup:
                    subgroup.add(a)
                    queue.append(a)
    return subgroup


def quaternion_checks():
    # One of the two conjugate quartic fields chooses A, the other B.
    expected = {ONE, (1, 32, 32, 64), (1, 64, 64, 0), (1, 96, 96, 64)}
    count = 0

    def mul(a, b):
        return prod(a, b, 256)

    def reduce14(group):
        return {tuple(u % 128 for u in z) for z in group}

    t = 2 * pow(5, -1, 256) % 256
    for d in range(1, 256, 2):
        for w in range(1, 256, 2):
            if (25 * (2*d*d + 2 + w*w) - 21) % 512:
                continue
            count += 1
            x, y = (t, d+1, d-1, w), (t, d-1, d+1, -w)
            xx, xy, yx, yy = mul(x, x), mul(x, y), mul(y, x), mul(y, y)
            a = derived((xx, y, mul(xy, inv(x))))
            b = derived((yy, x, mul(yx, inv(y))))
            f = derived((xx, xy, yx))
            a14, b14, f14 = map(reduce14, (a, b, f))
            require((len(a), len(b), len(f)) == (512, 512, 128), ("depth16", d, w))
            require((len(a14), len(b14), len(f14)) == (64, 64, 16), ("depth14", d, w))
            require(a14 & b14 & f14 == expected, ("intersection", d, w))
    require(count == 256, "quartic parameter coverage")
    print("QUARTIC_PARAMETERS,256")
    print("A_B_F_16,512,512,128")
    print("A_B_F_14,64,64,16")
    for z in sorted(expected):
        depth = min(14, v2((z[0]-1)**2 + sum(u*u for u in z[1:])))
        print("INTERSECTION_14", *z, depth, sep=",")


# Quartic ring coordinates are 1, i, theta, i*theta with theta^2 = 1+i.
I = (0, 1, 0, 0)
UNIT = (-1, 0, 1, 0)


def times(x, y):
    a, b, c, d = x
    e, f, g, h = y
    return (a*e-b*f+c*g-d*h-c*h-d*g, a*f+b*e+c*g-d*h+c*h+d*g,
            a*g-b*h+c*e-d*f, a*h+b*g+c*f+d*e)


def reduce(z, m):
    return tuple(u % m for u in z)


def subgroup_mod(gens, m):
    elements = {ONE}
    queue = [ONE]
    for z in queue:
        for g in gens:
            h = reduce(times(z, g), m)
            if h not in elements:
                elements.add(h)
                queue.append(h)
    return elements


def log_row(b):
    require(reduce(b, 4) == ONE, ("logarithm domain", b))
    z = tuple((u-v)//4 for u, v in zip(b, ONE))
    z2 = times(z, z)
    z3 = times(z2, z)
    z4 = times(z2, z2)
    return tuple((t-2*u+48*v-16*w) % 64 for t,u,v,w in zip(z,z2,z3,z4))


def determinant(rows):
    if len(rows) == 1:
        return rows[0][0]
    return sum((-1)**j * u * determinant([r[:j]+r[j+1:] for r in rows[1:]])
               for j, u in enumerate(rows[0]))


def conjugates(a, b, c, d):
    return [(a, b, -c, -d), (a, b, c, d)]


CALIBRATION = conjugates(12, 3, 4, 17) + conjugates(21, -4, 5, 8)


def ray_kernel():
    a, aa, b, bb = CALIBRATION
    e3 = times(UNIT, times(UNIT, UNIT))
    lifts = [times(UNIT, a), times(times(I, e3), aa), times(e3, b),
             times(times((0, -1, 0, 0), UNIT), bb)]
    rows = [log_row(h) for h in lifts]
    for r in rows:
        print("LOG_ROW", *r, sep=",")
    require(determinant(rows) % 64 == 32, "determinant")
    require(all(r[0] % 2 == r[1] % 2 == 0 for r in rows), "even cofactors")
    require(len(subgroup_mod([I, UNIT], 4)) == 16, "units modulo four")
    kernel = subgroup_mod([I, UNIT] + CALIBRATION, 64)
    require(len(kernel) == 32768, "kernel modulo 64")
    print("RAY_KERNEL_64,32768,256")
    return kernel


def point(kernel, p, cp, n, factors, expected):
    require(p % 8 == 1 and all(p % d for d in range(2, isqrt(p)+1)), ("prime", p))
    require(coefficient(p) == cp and v2(2*p-cp) == n, ("coefficient", p))
    for a in (1, 2):
        x, y = pair(p, a)
        require((x-1) % 16 == 0 and (y-2*(x-1)) % 64 == 0, ("quadratic test", p, a))
    roots = set()
    flags = []
    for a, b, c, d in factors:
        r = a*a-b*b-c*c+d*d+2*c*d
        s = 2*a*b-c*c+d*d-2*c*d
        require(r*r+s*s == p, ("norm", p, a, b, c, d))
        i = -r*pow(s, -1, p) % p
        t = -(a+b*i)*pow(c+d*i, -1, p) % p
        require((i*i+1) % p == (t*t-1-i) % p == 0, ("root", p, i, t))
        roots.add((i, t))
        flags.append(int(reduce((a, b, c, d), 64) in kernel))
    require(len(roots) == 4 and tuple(flags) == expected, ("prime ideals", p, flags))
    print("QUARTIC_POINT", p, cp, n, *flags, sep=",")


def main():
    quaternion_checks()
    kernel = ray_kernel()
    point(kernel, 339617, 580930, 15, CALIBRATION, (1, 1, 1, 1))
    point(kernel, 75553, -34750, 9,
          conjugates(7, 0, 4, 12) + conjugates(12, 11, 0, 3), (1, 1, 0, 0))
    point(kernel, 615137, -987710, 11,
          conjugates(9, -18, 16, 6) + conjugates(15, 0, 3, 20), (1, 1, 1, 1))
    point(kernel, 683681, 1162562, 13,
          conjugates(23, 18, 4, 2) + conjugates(23, -16, 8, 0), (1, 1, 1, 1))
    print("QUARTIC_OK")


if __name__ == "__main__":
    main()
