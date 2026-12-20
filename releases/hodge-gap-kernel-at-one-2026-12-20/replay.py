"""Replay all tables without installing dependencies or altering the release."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess
import sys
import difflib

root = Path(__file__).resolve().parent
jobs = ("limits", "independent_limits", "three", "bands",
        "check_skew", "check_cauchy", "power_family", "power_nodes")

def lines(s):
    return [x.rstrip() for x in s.strip().splitlines()]

def run(name):
    proc = subprocess.run([sys.executable, "-B", "-X", "utf8", name+".py"],
                          cwd=root, capture_output=True)
    if proc.returncode:
        raise RuntimeError(name+"\n"+proc.stderr.decode("utf8", errors="replace"))
    actual = lines(proc.stdout.decode("utf8"))
    expected = lines((root/(name+".txt")).read_text(encoding="utf8"))
    if actual != expected:
        raise ArithmeticError(name+"\n"+"\n".join(difflib.unified_diff(expected, actual)))
    return name, len(expected)

if __name__ == "__main__":
    if not __debug__ or sys.version_info < (3,10):
        raise SystemExit("Use Python 3.10 or newer without optimization.")
    with ThreadPoolExecutor(max_workers=3) as pool:
        for name, count in pool.map(run, jobs):
            print("MATCH", name, count, "lines", flush=True)
    if (root/"limits.txt").read_bytes() != (root/"independent_limits.txt").read_bytes():
        raise ArithmeticError("The two inventories disagree.")
    print("All eight output tables reproduced. The two local counts agree.")
