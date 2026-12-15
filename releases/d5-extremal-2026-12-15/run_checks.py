"""Replay the published certificates in temporary working directories."""
from argparse import ArgumentParser
from pathlib import Path
from shutil import copyfile
from subprocess import run, PIPE
import os
import sys
import tempfile

ROOT = Path(__file__).resolve().parent
CHECK = ROOT / "checks"


def compare(args, expected, label, cwd):
    data = run(args, cwd=cwd, stdout=PIPE, check=True).stdout.decode("ascii")
    if data.splitlines() != expected.read_text(encoding="ascii").splitlines():
        raise ValueError("recorded output differs for " + label)
    print(label, "OK", data.splitlines()[-1], sep=" | ", flush=True)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--compiler", help="C++17 compiler executable such as g++")
    parser.add_argument("--full", action="store_true", help="replay all four large transforms")
    args = parser.parse_args()
    if args.full and not args.compiler:
        parser.error("--full requires --compiler")
    with tempfile.TemporaryDirectory(prefix="d5_extremal_") as path:
        work = Path(path)
        for name, output in (("tower", "tower.csv"), ("quartic", "quartic.csv"),
                             ("check_mod3", "mod3.txt")):
            compare([sys.executable, "-B", "-O", str(CHECK / (name+".py"))],
                    ROOT / "observed" / output, name, work)
        if not args.compiler:
            print("ARITHMETIC_OK | search omitted")
            return
        for path in CHECK.iterdir():
            if path.suffix in (".csv", ".cpp") or path.name == "verify.py":
                copyfile(path, work / path.name)
        suffix = ".exe" if os.name == "nt" else ""
        for name, source, options in (("extreme","extreme",[]),
                                      ("second","extreme",["-DSECOND"]),
                                      ("direct","direct",[])):
            run([args.compiler, "-std=c++17", "-O3", *options, source+".cpp",
                 "-o", name+suffix], cwd=work, check=True)
        compare([str(work / ("direct"+suffix))], CHECK / "direct.csv", "direct", work)
        run([sys.executable, "-B", "-O", "verify.py", "30" if args.full else "15"],
            cwd=work, check=True)
        print("EXTREMAL_REPLAY_OK", "full" if args.full else "small", sep=" | ")


if __name__ == "__main__":
    main()
