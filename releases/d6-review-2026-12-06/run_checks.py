"""Run finite mathematical checks. Output directories must be outside this package."""
import argparse
import os
from pathlib import Path
import subprocess
import sys

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--gp', help='PARI/GP executable; enables the independent GP suites')
    parser.add_argument('--output-dir', type=Path, help='External directory for fresh observed logs')
    args = parser.parse_args()
    root = Path(__file__).resolve().parent
    out = args.output_dir.resolve() if args.output_dir else None
    if out and (root == out or root in out.parents):
        raise ValueError('Keep fresh logs outside the frozen package')
    if out:
        out.mkdir(parents=True, exist_ok=True)
    env = dict(os.environ)
    env.pop('PYTHONOPTIMIZE', None)
    suites = [
        ('core-python', [sys.executable,'checks/verify_d6_all_layer_p5s.py'], 'ALL_SCOPES_PASSED FAILURES=0'),
        ('modular-python', [sys.executable,'checks/modular_residual.py'], 'MODULAR_INTERFACE_FINITE_CHECKS=OK UNIVERSAL_IDENTIFICATION=UNPROVED'),
        ('foundation-python', [sys.executable,'checks/foundation.py'], 'COUNTEREXAMPLES=0'),
    ]
    if args.gp:
        suites += [
            ('core-gp', [args.gp,'-q','-f','checks/verify_d6_all_layer_p5s.gp'], 'GP_ALL_SCOPES_PASSED FAILURES=0'),
            ('modular-gp', [args.gp,'-q','-f','checks/modular_residual.gp'], 'MODULAR_INTERFACE_FINITE_CHECKS=OK UNIVERSAL_IDENTIFICATION=UNPROVED'),
            ('foundation-gp', [args.gp,'-q','-f','checks/foundation.gp'], 'COUNTEREXAMPLES=0'),
        ]
    captured = {}
    for name,cmd,marker in suites:
        result = subprocess.run(cmd,cwd=root,env=env,capture_output=True,timeout=600)
        raw = result.stdout+result.stderr
        content = raw.decode('utf-8',errors='replace').replace('\r\n','\n')
        if out:
            (out/(name+'.txt')).write_text(content,encoding='utf-8',newline='\n')
        if result.returncode or marker not in content or any(x in content.lower() for x in ('***','syntax error','user error','traceback')):
            raise RuntimeError(name+' failed\n'+content)
        captured[name] = content
        print(name+': PASS',flush=True)
    if args.gp and captured['modular-python'] != captured['modular-gp']:
        raise RuntimeError('Independent modular output disagreement')
    print('FINITE_CHECKS_PASSED; universal claims require mathematical review.')

if __name__ == '__main__':
    main()
