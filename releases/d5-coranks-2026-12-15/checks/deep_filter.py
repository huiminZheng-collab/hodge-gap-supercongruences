"""Apply the signed test to a previously archived, finite dyadic search.

The check reads the same 50 rows, verifies the input checksum and compares
ten integer recomputations. To recompute the ten rows from source, build
deep.cpp in a scratch directory and pass its executable. Append --all to
compare the full list of 50 deep rows instead.
"""
from collections import Counter
from hashlib import sha256
from math import isqrt
from pathlib import Path
import subprocess
import sys

here = Path(__file__).resolve().parent


def check(ok, details):
    if not ok:
        raise ArithmeticError(details)


def rows(lines, tag):
    return [tuple(map(int, line.split(",")[1:])) for line in lines
            if line.startswith(tag + ",")]


def representation(p):
    pairs = []
    for z in range(1, isqrt(p//80) + 1):
        v = p - 80*z*z
        x = isqrt(v)
        if x*x == v:
            check(x % 5, p)
            sign = (1 if x % 5 in (1, 4) else -1)*(-1)**z
            pairs.append((sign, x, z))
    check(len(pairs) <= 1, (p, pairs))
    return pairs[0] if pairs else (0, 0, 0)


def main():
    data = (here/"recheck-32.csv").read_bytes()
    digest = "a270abad62eda17a55f0a9436a8f04c05868262dbac2f4cc8a2ff98648c12ed3"
    check(sha256(data).hexdigest() == digest, "search log changed")
    lines = data.decode("ascii").splitlines()
    deep = rows(lines, "DEEP")
    check(len(deep) == len({row[0] for row in deep}) == 50, "deep count")
    check(lines[-1] == "OK", "incomplete input")
    counts = Counter()
    direct = []
    plus = []
    for row in deep:
        p, c, gap, depth = row
        check(p < 2**32 and p % 32 == 1 and p > 1, p)
        check(all(p % j for j in range(3, isqrt(p)+1, 2)), p)
        check(gap == 2*p-c > 0 and 18 <= depth <= 21, row)
        check(gap & -gap == 2**depth, row)
        sign, x, z = representation(p)
        counts[depth, sign] += 1
        if sign:
            check((c - sign*2*p) % 25 == 0, row)
        else:
            check(c % 5 == 0, row)
        check((sign == 1) == (gap % 5 == 0), row)
        if sign == 1:
            plus.append(row)
            print("POSITIVE", p, x, z, c, gap)
        if sign == 1 or depth >= 20:
            direct.append(row)
    for bound, level, count in rows(lines, "V"):
        if bound == 32 and level >= 18:
            check(sum(d >= level for _, _, _, d in deep) == count, level)
    summary = [tuple(counts[d, s] for s in (0, -1, 1)) for d in range(18, 22)]
    check(summary == [(16, 3, 3), (19, 2, 3), (1, 0, 0), (3, 0, 0)], summary)
    check(sum(g % 3 == 0 for _, _, g, _ in plus) == 2, "three")
    check([row for row in plus if row[2] % 9 == 0] ==
          [(3919931969, -5962017662, 2**19 * 3**4 * 5**2 * 13, 19)], "nine")
    saved = (here/"direct-10.csv").read_text(encoding="ascii").splitlines()
    check(saved[-1] == "OK" and rows(saved, "DIRECT") == direct, "direct log")
    full = len(sys.argv) == 3 and sys.argv[2] == "--all"
    check(full or len(sys.argv) in (1, 2), "expected [executable [--all]]")
    if len(sys.argv) >= 2:
        exe = str(Path(sys.argv[1]).resolve(strict=True))
        selected = deep if full else direct
        out = subprocess.check_output([exe] + [str(r[0]) for r in selected], text=True)
        expected = ["DIRECT," + ",".join(map(str, r)) for r in selected] + ["OK"]
        check(out.splitlines() == expected, "direct recomputation")
        print("INTEGER_RECOMPUTATION_OK", len(selected))
    print("EXACT_DEPTH_18_TO_21 zero_minus_plus", summary)
    print("DEEP_FILTER_OK", len(deep), "DIRECT_ROWS", len(direct))


if __name__ == "__main__":
    main()
