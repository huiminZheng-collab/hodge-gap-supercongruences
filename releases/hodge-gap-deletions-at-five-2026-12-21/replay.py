"""Replay each independent driver and compare its normalized transcript."""
from pathlib import Path
from subprocess import run,PIPE
from sys import executable,argv
from difflib import unified_diff
from hashlib import sha256

ROOT=Path(__file__).resolve().parent
if not __debug__:raise RuntimeError('Enable assertions')

def canonical(s):
    return [t.rstrip() for t in s.decode('utf-8-sig').splitlines() if t.strip()]

def replay(name):
    script=ROOT/(name+'.py')
    tag=script.stem
    ref=script.with_name(tag+'.txt')
    result=run([executable,'-B','-X','utf8',script.name],cwd=script.parent,stdout=PIPE,stderr=PIPE)
    if result.returncode or result.stderr:
        print(result.stderr.decode(errors='replace')[-550:],flush=True)
        raise ValueError(name)
    x,y=canonical(ref.read_bytes()),canonical(result.stdout)
    if x!=y:
        print('\n'.join(unified_diff(x,y))[:650],flush=True)
        raise AssertionError(name)
    print('OK',name,len(x),'lines',flush=True)

def main():
    manifest=ROOT/'PAYLOAD-MANIFEST.sha256'
    if manifest.exists():
        rows=manifest.read_text(encoding='utf8').splitlines()
        for row in rows:
            digest,name=row.split('  ',1)
            assert sha256((ROOT/name).read_bytes()).hexdigest()==digest,name
        print('SHA256',len(rows),flush=True)
    tasks=sorted(p.relative_to(ROOT).with_suffix('').as_posix()
                 for p in ROOT.rglob('*.py') if p.with_suffix('.txt').is_file())
    assert len(tasks)==22, tasks
    requested=argv[1:] or tasks
    failures=[]
    for name in requested:
        assert name in tasks
        try:replay(name)
        except Exception as ex:
            failures.append(name)
            print('ERROR',name,str(ex)[:130],flush=True)
    if failures:raise SystemExit('Failed: '+str(failures))
    print('REPLAY PASS',len(requested))
if __name__=='__main__':
    main()
