"""Replay the cost-six-and-up proof at seven in a private temporary directory."""
import argparse
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

ROOT=Path(__file__).resolve().parent


def compiler(name):
    if name:
        path=shutil.which(name)
    else:
        path=shutil.which('g++') or shutil.which('clang++')
        if not path and os.name=='nt':
            path=shutil.which('C:/msys64/mingw64/bin/g++.exe')
    if not path:
        raise SystemExit('Supply a C++17 compiler with unsigned __int128 via --cxx PATH')
    return Path(path).absolute()


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--cxx',help='C++17 compiler supporting unsigned __int128')
    cxx=compiler(parser.parse_args().cxx)
    env=dict(os.environ)
    env.pop('PYTHONOPTIMIZE',None)
    env['PATH']=str(cxx.parent)+os.pathsep+env.get('PATH','')
    with tempfile.TemporaryDirectory() as tmp:
        work=Path(tmp)
        exe=work/('sieve.exe' if os.name=='nt' else 'sieve')
        for f in ('seven_catalog.py','seven_sieve.cpp','seven_finish.py'):
            shutil.copyfile(ROOT/f,work/f)
        subprocess.run([str(cxx),'-O3','-std=c++17','-UNDEBUG','seven_sieve.cpp','-o',str(exe)],
                       cwd=work,env=env,check=True)
        print('Checking the small-count branch with one deletion',flush=True)
        extra=work/('small.exe' if os.name=='nt' else 'small')
        shutil.copyfile(ROOT/'independent.cpp',work/'independent.cpp')
        subprocess.run([str(cxx),'-O3','-std=c++17','-UNDEBUG','independent.cpp','-o',str(extra)],
                       cwd=work,env=env,check=True)
        check=subprocess.check_output([str(extra)],cwd=work,env=env,text=True,encoding='ascii')
        if check.splitlines()!=(ROOT/'independent.txt').read_text('ascii').splitlines():
            raise SystemExit('Mismatch with independent.txt')
        print('Matched the separate one-deletion lift.',flush=True)
        output=[]
        for cmd in ([sys.executable,'-B','seven_catalog.py'],[str(exe)],
                    [sys.executable,'-B','seven_finish.py']):
            print('Running',Path(cmd[-1]).name,flush=True)
            out=subprocess.check_output(cmd,cwd=work,env=env,text=True,encoding='ascii')
            output.extend(out.splitlines())
        if output!=(ROOT/'expected.txt').read_text('ascii').splitlines():
            print(*output,sep='\n')
            raise SystemExit('Mismatch with expected.txt')
        print('Matched all catalog, sieve, and final test lines.')


if __name__=='__main__':
    main()
