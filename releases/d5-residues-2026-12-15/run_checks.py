"""Reproduce the finite tests, cross-check overlaps and compare recorded logs."""
import argparse
import sys
from pathlib import Path
from subprocess import run

HERE=Path(__file__).resolve().parent


def require(ok,msg):
    if not ok:
        raise ValueError(msg)


def main():
    cli=argparse.ArgumentParser()
    cli.add_argument("--gp",help="optional PARI/GP executable")
    cli.add_argument("--output-dir",type=Path,help="fresh log directory outside this package")
    cli.add_argument("--large",action="store_true",help="also check the two larger primes")
    args=cli.parse_args()
    out=args.output_dir.resolve() if args.output_dir else None
    if out:
        require(HERE!=out and HERE not in out.parents,"choose an external directory")
        out.mkdir(exist_ok=True,parents=True)
    jobs=[("check_residues.py","ETA_AND_ENDPOINTS_OK,48,1115,5"),
          ("check_boundary.py","BOUNDARY_OK,86,414062055")]
    if args.large:
        jobs.append(("check_large.py","LARGE_OK,2"))
    if args.gp:
        jobs.append(("check_eta.gp","ETA_FULL_OK,17983,[31, 2111, 14591, 44159, 160319]"))
    zeros=[]
    for program,marker in jobs:
        cmd=([sys.executable,"-B"]+(["-O"] if not __debug__ else [])) if program.endswith(".py") else [args.gp,"-q","-f","-s","512000000"]
        proc=run(cmd+[program],cwd=HERE/"checks",capture_output=True,timeout=1200)
        log=proc.stdout.decode("utf-8").replace("\r\n","\n")
        require(proc.returncode==0 and not proc.stderr and "***" not in log and
                log.splitlines()[-1:]==[marker],program+" failed\n"+log+proc.stderr.decode(errors="replace"))
        if program=="check_residues.py":
            zeros=[int(s.split(",")[1]) for s in log.splitlines() if s.startswith("ZERO,")]
            require(len([s for s in log.splitlines() if s.startswith("REFINE,")])==12,"coverage")
        if program.endswith(".gp"):
            require(log.rstrip().endswith(str(zeros)),"sieve comparison")
        filename=program.rsplit(".",1)[0]+".txt"
        baseline=HERE/"observed"/filename
        if baseline.exists():
            require(baseline.read_text(encoding="utf-8")==log,"log mismatch "+program)
        elif not out:
            raise FileNotFoundError(filename)
        if out:
            (out/filename).write_text(log,encoding="utf-8",newline="\n")
        print(program,marker,flush=True)
    print("RESIDUES_REPLAY_OK",len(jobs),len(zeros),sep=",")


if __name__=="__main__":
    main()
