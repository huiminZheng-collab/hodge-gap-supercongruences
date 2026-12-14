"""Run the finite checks and compare their complete transcripts."""
import argparse
from pathlib import Path
import subprocess
import sys


def main():
    opts = argparse.ArgumentParser()
    opts.add_argument("--gp", help="PARI/GP executable, enables independent GP checks")
    opts.add_argument("--output-dir", type=Path, help="External directory for new logs")
    args = opts.parse_args()
    root = Path(__file__).resolve().parent
    out = args.output_dir.resolve() if args.output_dir else None
    if out:
        if out == root or root in out.parents:
            raise ValueError("keep logs outside this package")
        out.mkdir(parents=True, exist_ok=True)
    jobs = {
        "asd_check": "ASD_OK,29",
        "modular_residual": "MODULAR_INTERFACE_FINITE_CHECKS=OK SCOPE=FINITE",
        "verify_trace": "OK fields=27 ordinary_fields=25 jacobi_terms=3248 residuals=6",
        "check_carries": "OK fields=16 terms=4574 carried=4074 propagated=2221",
        "check_reflection": "REFLECTED_TRACE_OK primes=13 endpoints=13 M=16",
    }
    for name, marker in jobs.items():
        commands = {"py":[sys.executable, "-B"]}
        if args.gp and name in ("asd_check","modular_residual"):
            commands["gp"] = [args.gp, "-q", "-f"]
        baseline = None
        for ext,argv in commands.items():
            label = name+"."+ext
            result = subprocess.run(argv+["checks/"+label], cwd=root, capture_output=True, timeout=900)
            log = result.stdout.decode("utf-8").replace("\r\n","\n")
            if result.returncode or result.stderr or "***" in log or marker not in log.splitlines():
                raise RuntimeError(label+" failed\n"+log+result.stderr.decode(errors="replace"))
            if baseline is not None and baseline != log:
                raise ArithmeticError("implementations disagree on "+name)
            recorded = root/"observed"/(name+".txt")
            if recorded.is_file() and recorded.read_text(encoding="utf-8") != log:
                raise ArithmeticError("recorded transcript differs for "+label)
            if out:
                (out/(name+".txt")).write_text(log,encoding="utf-8",newline="\n")
            baseline = log
            print(label, "PASS", flush=True)
    print("FINITE_CHECKS_PASSED", "GP_INCLUDED" if args.gp else "PYTHON_ONLY")


if __name__ == "__main__":
    main()
