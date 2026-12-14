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
        ("point_counts.py","GEOMETRY_OK,6,7,13"),
        ("check_eta_hecke.py","ETA_HECKE_OK forms=2 bound=96 primes=24 coefficients=8544 comparisons=4608"),
        ("check_six_primes.py","SIX_PRIMES_OK group=64 exponent=4 frattini=16 classes=13 primes=6 covered=64"),
        ("check_odd_trace.py","ODD_TRACE_OK primes=54 p_min=3 p_max=257"),
        ("check_fifth_filter.py","EVEN_FILTER_OK,10,115,210"),
        ("check_even_arithmetic.py","EVEN_ARITHMETIC_OK,2261,3")
    ]
    if args.gp:
        jobs.append(("check_forms.gp","ETA_SIEVE_OK,2261,[31, 2111, 14591]"))
    geom={}
    modular={}
    odd={}
    gp_rows=0
    for program,marker in jobs:
        cmd=([sys.executable,"-B"]+(["-O"] if not __debug__ else [])) if program.endswith(".py") else [args.gp,"-q","-f","-s","256000000"]
        proc=run(cmd+[program],cwd=HERE/"checks",capture_output=True,timeout=1200)
        log=proc.stdout.decode("utf-8").replace("\r\n","\n")
        require(proc.returncode==0 and not proc.stderr and "***" not in log and
                log.splitlines()[-1:]==[marker],program+" failed\n"+log+proc.stderr.decode(errors="replace"))
        for line in log.splitlines():
            r=line.split(",")
            if not r[0].isdigit():
                continue
            p=int(r[0])
            if program=="point_counts.py":
                geom[p]=[int(t) if t else None for t in r]
            elif program=="check_eta_hecke.py":
                _,square,E,sign,sigma2=modular[p]=list(map(int,r))
                h=geom[p]
                require(E==h[3] and sigma2==sign*p*p*E,line)
                if h[6] is not None:
                    require(h[7:]==[sigma2,sign*p**6] and h[6]==E**2-2*sigma2,line)
            elif program=="check_odd_trace.py":
                odd[p]=list(map(int,r[1:4]))
                if p in geom:
                    require(odd[p][:2]==geom[p][1:3],line)
            elif program=="check_forms.gp":
                _,H,C,tau,E,square,pred=map(int,r)
                if p in odd:
                    require(odd[p]==[H,C,tau],line)
                if p in modular:
                    require([square,E]==modular[p][1:3],line)
                require(E==pred==(H+C)//2 and p in odd.keys()|modular.keys(),line)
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
    full=sorted(p for p in modular if geom[p][6] is not None)
    require(full==[5,7,11,17,23,31] and len(modular)==12 and len(odd)==54,"coverage")
    require(gp_rows==(55 if args.gp else 0),"GP coverage")
    print("REPLAY_OK",len(full),len(modular),len(odd),gp_rows,sep=",")


if __name__=="__main__":
    main()
