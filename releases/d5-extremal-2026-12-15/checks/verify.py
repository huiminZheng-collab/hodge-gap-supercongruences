"""Check the two exact transforms and compare low indices to eta products.

Build both C++17 programs in this directory, then run
  python verify.py                 # exponent 15
  python verify.py 24              # a larger intermediate range
  python verify.py 30              # compare all rows of the published logs
The fifth residue class is capped at exponent 29. No files are written.
"""
from argparse import ArgumentParser
from math import isqrt
from pathlib import Path
from subprocess import check_output
import os


HERE = Path(__file__).resolve().parent
BINARIES = ("extreme", "second")
MODULI = (2013265921, 2281701377)


def require(condition, what):
    if not condition:
        raise ValueError(what)


def prime(p):
    return p >= 2 and all(p % d for d in range(2, isqrt(p) + 1))


def eta_rows(r, exponent):
    """Logarithmic derivative of P(t^2)^12/(P(t)^r P(t^4)^(6-r))."""
    length = 1 << (exponent - 3)
    sigma = [0] * length
    for d in range(1, length):
        for j in range(d, length, d):
            sigma[j] += d
    log = [r * sigma[j]
           - (24 * sigma[j // 2] if j % 2 == 0 else 0)
           + (4 * (6 - r) * sigma[j // 4] if j % 4 == 0 else 0)
           for j in range(length)]
    a = [1]
    for n in range(1, length):
        x, rem = divmod(sum(log[i] * a[n - i] for i in range(1, n + 1)), n)
        require(rem == 0, ("nonintegral product", n))
        a.append(x)
    result = {}
    for n, value in enumerate(a):
        p = 8 * n + r
        if not prime(p):
            continue
        y = 0
        if r == 1:
            candidates = [j for j in range(1, isqrt(p) // 4 + 1)
                          if isqrt(p - 16 * j * j)**2 + 16 * j * j == p]
            require(len(candidates) == 1, ("Gaussian representation", p))
            y = candidates[0]
        result[p] = (value if r == 1 else 4 * value, y)
    return result


def scan(r, e, rows=False):
    reference = None
    for name, modulus in zip(BINARIES, MODULI):
        exe = HERE / (name + (".exe" if os.name == "nt" else ""))
        args = [str(exe), str(r), str(e)] + (["rows"] if rows else [])
        lines = check_output(args, text=True).splitlines()
        size = (1 << e) // (8 if r == 1 else 4)
        require(lines[0] == f"SCAN,{r},{1 << e},{size},{modulus}", "header")
        require(lines[-1] == "OK", "truncated report")
        require(not any(s.startswith(("EQUALITY,", "FIRST_FAIL,")) for s in lines),
                "check for equality or an empirical implication failed")
        if reference is not None:
            require(reference == lines[1:], "inconsistent NTT moduli")
        reference = lines[1:]
        if e == (30 if r == 1 else 29) and not rows:
            gold = HERE / (("" if name == "extreme" else "recheck-")
                           + f"scan{r}-{e}.csv")
            require(lines == gold.read_text(encoding="ascii").splitlines(), gold)
    return reference


def verify_small(r, exponent):
    reference = eta_rows(r, exponent)
    lines = scan(r, exponent, rows=True)
    seen = set()
    for line in lines:
        if line.startswith("ROW,"):
            p, c, y = map(int, line.split(",")[1:])
            require(p not in seen and reference.get(p) == (c, y), ("prime row", p))
            seen.add(p)
    require(seen == reference.keys(), "missed prime")
    print("ETA_OK", r, exponent, len(seen), sep=",", flush=True)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("exponent", type=int, nargs="?", default=15,
                        choices=range(8, 31))
    args = parser.parse_args()
    for r in (1, 5):
        e = min(args.exponent, 30 if r == 1 else 29)
        verify_small(r, min(e, 15))
        if e > 15:
            report = scan(r, e)
            print("NTT_OK", r, e, next(s for s in report if s.startswith("GROUP,")),
                  sep=",", flush=True)
    print("VERIFIED")


if __name__ == "__main__":
    main()
