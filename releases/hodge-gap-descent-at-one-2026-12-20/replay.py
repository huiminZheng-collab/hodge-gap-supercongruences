"""Regenerate all computational logs in memory. Python 3.10+, standard library."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import sys, subprocess, argparse, ast, re

base=Path(__file__).resolve().parent
jobs=[
    ('challenge','descent.py verify witnesses.tsv','verify.txt'),
    ('challenge','moments.py','moments.txt'),
    ('parity','twisted.py','twisted.txt'),
    ('challenge','descent.py half half.tsv','half.txt'),
    ('parity','check_half.py ../challenge/half.tsv','check_half.txt'),
    ('parity','recurrence.py','recurrence.txt'),
    ('.','small.py','small.txt'),
    ('.','small_independent.py','small_independent.txt'),
    ('.','check_two.py','check_two.txt'),
    ('challenge','edge.py','edge.txt'),
]
def need(ok,*msg):
    if not ok: raise ArithmeticError(msg)
def lines(raw):
    return [x.rstrip() for x in raw.decode('utf-8-sig').strip().splitlines()]
def run(job):
    where,cmd,log=job
    p=base/where
    r=subprocess.run([sys.executable,'-B','-X','utf8',*cmd.split()],cwd=p,capture_output=True)
    need(not r.returncode and not r.stderr,cmd,r.returncode,r.stderr[-400:])
    got=lines(r.stdout)
    expected=lines((p/log).read_bytes())
    if got!=expected:
        i=next((k for k,(a,b) in enumerate(zip(got,expected)) if a!=b),min(len(got),len(expected)))
        raise ValueError((cmd,'line',i+1,got[i:i+1],expected[i:i+1]))
    print('PASS',cmd,len(got),'lines',flush=True)

def compare():
    a,b={},{}
    for line in lines((base/'small.txt').read_bytes()):
        v=re.match(r'ordinary (\(.*?\)) p (\d+) r (\d+) prec (\d+) unit (\d+)',line)
        if v:
            x,p,r,n,y=v.groups()
            a[ast.literal_eval(x),int(p),int(r)]=(int(n),int(y))
    for line in lines((base/'small_independent.txt').read_bytes()):
        v=re.match(r'(\(.*?\)) p (\d+) r (\d+) threshold \d+ digits (\d+) unit (\d+)',line)
        if v:
            x,p,r,n,y=v.groups()
            b[ast.literal_eval(x),int(p),int(r)]=(int(n),int(y))
    need(a.keys()==b.keys() and len(a)==10,'inventory')
    for k,(n,y) in b.items():
        need(a[k][0]>=n and a[k][1]%k[1]**n==y,'unit',k)
    print('PASS 10 independent unit-root matches')
if __name__=='__main__':
    if not __debug__:raise SystemExit('Use Python without -O')
    ap=argparse.ArgumentParser()
    ap.add_argument('--jobs',type=int,default=2)
    args=ap.parse_args()
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        list(pool.map(run,jobs))
    compare()
    print('All arithmetic outputs matched. This does not verify the proofs.')
