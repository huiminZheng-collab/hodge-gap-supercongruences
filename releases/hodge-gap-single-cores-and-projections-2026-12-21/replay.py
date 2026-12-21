"""Check the single-core and projection package and replay normalized finite calculations."""
from pathlib import Path
import hashlib
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

root=Path(__file__).resolve().parent

def need(ok,why):
 if not ok:raise ValueError(why)

def validate(path,filename):
 names=set()
 for row in (path/filename).read_text(encoding='utf8').splitlines():
  h,n=row.split('  ',1)
  need(n not in names and '..' not in n and not Path(n).is_absolute(),n)
  need(hashlib.sha256((path/n).read_bytes()).hexdigest()==h,n)
  names.add(n)
 return names

def canonical(b):
 return [s.rstrip() for s in b.decode('utf-8-sig').splitlines() if s.strip()]

def one(n):
 p=root/(n+'.py')
 q=subprocess.run([sys.executable,'-B','-X','utf8',p.name],cwd=p.parent,capture_output=True)
 need(q.returncode==0 and not q.stderr,(n,q.stderr[-600:]))
 out=canonical(q.stdout)
 need(out==canonical(p.with_suffix('.txt').read_bytes()),(n,'transcript'))
 print('OK',n,len(out),flush=True)

def main():
 need(__debug__,'enable assertions')
 names=validate(root,'PAYLOAD-MANIFEST.sha256')
 need({'single/sieve.py','single/auxiliary.py','lattice/twist.py'}<=names,'dependencies')
 print('hashes',len(names),flush=True)
 jobs=sorted(s[:-3] for s in names if s.endswith('.py') and s[:-3]+'.txt' in names)
 need(len(jobs)==18,'driver count')
 if sys.argv[1:]==['--list']:
  print(*jobs,sep='\n')
  return
 request=sys.argv[1:] or jobs
 need(set(request)<=set(jobs),'unknown job')
 with ThreadPoolExecutor(max_workers=3) as pool:
  list(pool.map(one,request))
 print('PASS',len(request))

if __name__=='__main__':main()
