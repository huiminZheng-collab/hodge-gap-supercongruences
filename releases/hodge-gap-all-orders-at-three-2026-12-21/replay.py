"""Rebuild every finite check and compare with the archived tables."""
from pathlib import Path
import os
import subprocess
import sys

HERE = Path(__file__).resolve().parent
TABLES = ("jordan_filter", "iterate_filter", "verify_iterates", "residual_lines", "verify_low")

def main():
    if sys.version_info < (3, 10):
        raise SystemExit("Please use Python 3.10 or later")
    env = dict(os.environ)
    env.pop("PYTHONOPTIMIZE",None)
    for name in TABLES:
        # No optimization in the child. The checks rely on assertions.
        child = subprocess.run([sys.executable,"-E","-s","-B","-X","utf8",name+".py"],
                               cwd=HERE, env=env,stdout=subprocess.PIPE,check=True)
        result = child.stdout.replace(b"\r\n",b"\n")
        if result != (HERE/(name+".txt")).read_bytes():
            raise SystemExit("Different table for " + name)
        print("MATCH",name)
    print("REPLAY_OK",len(TABLES))

if __name__=="__main__":
    main()
