"""Recheck the computations in a temporary directory with assertions enabled."""
from pathlib import Path
from tempfile import TemporaryDirectory
import sys,subprocess,shutil
root=Path(__file__).resolve().parent
checks='paired odd_residues audit_bridge audit_middle audit_raw spaces lift last mixed_scan half_rows singular screen middle seven_one seven_two seven_small_t crosscheck'.split()
with TemporaryDirectory() as tmp:
    d=Path(tmp)
    for p in root.glob('*.py'):
        if p.name!='replay.py':shutil.copyfile(p,d/p.name)
    for name in checks:
        data=subprocess.check_output([sys.executable,'-B',name+'.py'],cwd=d).decode('utf8').splitlines()
        exp=(root/(name+'.txt')).read_text(encoding='utf8').splitlines()
        if data!=exp:
            raise ValueError((name,len(data),len(exp),[(i,x,y) for i,(x,y) in enumerate(zip(data,exp)) if x!=y][:2]))
        print('Matched',name,flush=True)
subprocess.run([sys.executable,'-B',str(root/'many'/'replay.py'),*sys.argv[1:]],check=True)
print('Matched',len(checks),'Python outputs plus the independent lift and the three-part high-cost test.')
