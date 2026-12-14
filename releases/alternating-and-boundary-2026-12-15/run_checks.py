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
    args=cli.parse_args()
    out=args.output_dir.resolve() if args.output_dir else None
    if out:
        require(HERE!=out and HERE not in out.parents,"choose an external directory")
        out.mkdir(exist_ok=True,parents=True)
    jobs=[
        ("check_d3_pairing.py","D3_OK,11,264,528"),
        ("check_general_pairing.py","PAIRING_OK,48,12,157"),
        ("check_d6_extensions.py","EXTENSIONS_OK,11,51,612"),
        ("check_extra.py","EXTRA_OK,2"),
        ("check_odd_trace.py","ODD_TRACE_OK primes=54 p_min=3 p_max=257")
    ]
    if args.gp:
        jobs.append(("check_alternating.gp","ALTERNATING_GP_OK,176"))
    leads={}
    traces={}
    matched=gp_rows=0
    for program,marker in jobs:
        cmd=([sys.executable,"-B"]+(["-O"] if not __debug__ else [])) if program.endswith(".py") else [args.gp,"-q","-f","-s","128000000"]
        proc=run(cmd+[program],cwd=HERE,capture_output=True,timeout=1200)
        log=proc.stdout.decode("utf-8").replace("\r\n","\n")
        require(proc.returncode==0 and not proc.stderr and "***" not in log and
                log.splitlines()[-1:]==[marker],program+" failed\n"+log+proc.stderr.decode(errors="replace"))
        for line in log.splitlines():
            r=line.split(",")
            if r[0]=="D3":
                leads[(r[1],"3")]=r[6]
            elif r[0]=="D5":
                leads[(r[1],"5")]=r[6]
                traces[r[1]]=r[2:5]
            elif program=="check_odd_trace.py" and r[0] in traces:
                require(traces[r[0]]==r[1:4],line)
                matched+=1
            elif r[0]=="ALT":
                require(leads[(r[1],r[2])]==r[5],line)
                gp_rows+=1
        filename=program.rsplit(".",1)[0]+".txt"
        baseline=HERE/"observed"/filename
        if baseline.exists():
            require(baseline.read_text(encoding="utf-8")==log,"log mismatch "+program)
        elif not out:
            raise FileNotFoundError(filename)
        if out:
            (out/filename).write_text(log,encoding="utf-8",newline="\n")
        print(program,marker,flush=True)
    require(matched==12 and gp_rows==(16 if args.gp else 0),"coverage")
    print("REPLAY_OK",matched,gp_rows,sep=",")


if __name__=="__main__":
    main()
