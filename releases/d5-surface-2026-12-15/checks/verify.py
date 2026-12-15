"""Independent eta products for small indices and reproducible search runs.

Compile extend.cpp twice (the second time with -DSECOND) to make
extend and recheck. Compile deep.cpp to deep.
All executables and logs go next to this file. The verifier writes nothing.
"""
import argparse
from math import isqrt
import os
from pathlib import Path
from subprocess import check_output


HERE = Path(__file__).resolve().parent


def check(ok, what):
    if not ok:
        raise ValueError(what)


def command(name, *args):
    exe = HERE / (name + (".exe" if os.name == "nt" else ""))
    result = check_output([str(exe), *map(str, args)], text=True).splitlines()
    check(result[-1] == "OK", name)
    return result


def direct_eta(e):
    # Logarithmic derivative of P(T^2)^12 / (P(T) P(T^4)^5).
    size = 1 << (e - 3)
    sigma = [0] * size
    for d in range(1, size):
        for j in range(d, size, d):
            sigma[j] += d
    h = [sigma[j] - (24 * sigma[j // 2] if j % 2 == 0 else 0)
         + (20 * sigma[j // 4] if j % 4 == 0 else 0) for j in range(size)]
    a = [1]
    for k in range(1, size):
        c, rem = divmod(sum(h[j] * a[k - j] for j in range(1, k + 1)), k)
        check(rem == 0, k)
        a.append(c)
    return {p: a[p // 8] for p in range(33, 1 << e, 32)
            if all(p % d for d in range(3, isqrt(p) + 1, 2))}


def rows(name, e):
    lines = command(name, e, "rows")
    result = {}
    for line in lines:
        if line.startswith("ROW,"):
            _, p, c = line.split(",")
            check(int(p) not in result, "repeat")
            result[int(p)] = int(c)
    return result


def small():
    exact = direct_eta(15)
    for e in (10, 15, 17, 20):
        result = rows("extend", e)
        check(result == rows("recheck", e), ("modulus", e))
        if e <= 15:
            check(result == {p: c for p, c in exact.items() if p < 1 << e},
                  ("eta", e))
        print("CONTROL", e, len(result), sep=",", flush=True)


def table(lines, tag):
    return [[int(t) for t in line.split(",")[1:]] for line in lines
            if line.startswith(tag + ",")]


def replay(name, e):
    lines = command(name, e)
    path = HERE / f"{name}-{e}.csv"
    check(lines == path.read_text(encoding="ascii").splitlines(), path.name)
    summary = table(lines, "PREFIX")
    check(summary and all(row[-1] == 0 for row in summary), "nonempty raw filter")
    print("REPLAY", name, e, summary[-1], sep=",", flush=True)
    return lines


def direct(lines):
    cases = [row for row in table(lines, "DEEP") if row[-1] >= 20]
    check(cases, "missing deep examples")
    report = command("deep", *(row[0] for row in cases))
    check(table(report, "DIRECT") == cases, "integer check")
    check(report == (HERE / "direct-32.csv").read_text(encoding="ascii").splitlines(),
          "direct log")
    print("DIRECT", len(cases), sep=",", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full32", action="store_true",
                        help="repeat both complete scans through p < 2^32")
    parser.add_argument("--direct", action="store_true",
                        help="recompute the four v >= 20 examples below 2^32")
    args = parser.parse_args()
    small()
    if args.full32:
        lines = replay("extend", 32)
        check(lines[1:] == replay("recheck", 32)[1:], "two primes")
    if args.direct:
        direct((HERE / "extend-32.csv").read_text(encoding="ascii").splitlines())
    print("VERIFIED")


if __name__ == "__main__":
    main()
