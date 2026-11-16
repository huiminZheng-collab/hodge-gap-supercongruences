"""Run the two Python mathematical suites with assertions enabled."""
import os
from pathlib import Path
import subprocess
import sys

if not __debug__:
    raise SystemExit('Refusing optimized Python: mathematical assertions are required.')
root = Path(__file__).resolve().parent
environment = dict(os.environ)
environment.pop('PYTHONOPTIMIZE', None)
for script in ('work/brainstorm_20261116_telescoping.py', 'work/independent_audit_full_layer.py'):
    print('RUN', script, flush=True)
    subprocess.run([sys.executable, str(root / script)], cwd=root, env=environment, check=True)
