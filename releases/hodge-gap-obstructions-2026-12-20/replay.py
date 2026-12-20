"""Compare regenerated arithmetic outputs. Does not edit the signed tree."""
import argparse
from pathlib import Path
import sys
import subprocess
from concurrent.futures import ThreadPoolExecutor

base = Path(__file__).resolve().parent
jobs = [
    ('counter/quick_check.py', None),
    ('counter/direct13.py','direct13.txt'),
    ('smooth/check_smooth.py','check.txt'),
    ('spectral/spectral_check.py','spectral_check.txt'),
    ('spectral/delayed.py','delayed.txt'),
    ('spectral/deformed.py','deformed.txt'),
    ('spectral/full_factor.py','full_factor.txt'),
    ('clausen/check_original.py','original.txt'),
    ('clausen/check.py','check.txt'),
    ('clausen/offcenter.py','offcenter.txt'),
    ('clausen/two_states.py','two_states.txt'),
    ('spectral/clausen_independent.py','clausen_independent.txt'),
    ('spectral/two_state_tests.py','two_state_tests.txt'),
]
def lines(s):
    return [t.rstrip() for t in s.decode('utf-8-sig').strip().splitlines()]
def run(task):
    key, target = task
    f = base / key
    cmd = [sys.executable,'-B','-X','utf8',f.name]
    if f.name=='gauss_verify.py':
        cmd.append('certificates.txt')
    if f.suffix=='.gp':
        cmd = [args.gp,'-q','-f',f.name]
    result = subprocess.run(cmd,cwd=f.parent,capture_output=True)
    if result.returncode or result.stderr and f.name!='verify.py':
        raise RuntimeError((key, result.returncode, result.stderr[-600:]))
    actual = lines(result.stdout)
    if target:
        expected = lines((f.parent/target).read_bytes())
        if actual!=expected:
            a = next((i for i,(x,y) in enumerate(zip(actual,expected)) if x!=y),min(len(actual),len(expected)))
            raise ValueError((key,'first mismatch',a+1,actual[a:a+1],expected[a:a+1]))
    elif actual != ['checked 1128 pair polynomials, inventory, sign, reciprocity and trace identities']:
        raise ValueError((key,actual))
    print('PASS',key,len(actual),'lines',flush=True)
if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Run without -O')
    parser = argparse.ArgumentParser()
    parser.add_argument('--gp',help='optional path or name of PARI/GP executable')
    parser.add_argument('--full',action='store_true',help='Rebuild all traces twice (NumPy required)')
    parser.add_argument('--jobs',default=2,type=int)
    args = parser.parse_args()
    if args.gp:
        jobs[0:0]=[('smooth/smooth.gp','smooth.out'),('counter/compare13.gp','compare13.txt')]
    if args.full:
        jobs[0:0]=[('counter/verify.py','certificates.txt'),('counter/gauss_verify.py','gauss.txt')]
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        list(pool.map(run,jobs))
    print('Matched',len(jobs),'checks. Arithmetic checks do not verify proofs.')
