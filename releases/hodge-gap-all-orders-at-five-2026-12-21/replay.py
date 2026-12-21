"""Reproduce the quinary proof tables in a fresh temporary directory."""
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

SRC=Path(__file__).resolve().parent
PROGRAMS="""quinary_moments quinary_even quinary_lift quinary_last quinary_five
five_zero_t five_zero_two five_rows five_secondary singular_five last_low_crosscheck
five_two_nonprimary five_two_singular few_pairs one_large
five_empty line_check five_mixed_four five_mixed_seven five_mixed_log five_half_rows
audit_price review_primary audit_five_half
audit_one_five audit_fifth_shift audit_two""".split()
PRODUCTS={'quinary_moments':'five_rows.txt','quinary_even':'five_even_rows.txt',
          'quinary_lift':'five_lift_rows.txt'}

def check(name,b):
    a=(SRC/name).read_bytes().replace(b'\r\n',b'\n')
    b=b.replace(b'\r\n',b'\n')
    if a!=b:
        ix=next((i for i in range(min(len(a),len(b))) if a[i]!=b[i]),min(len(a),len(b)))
        raise ValueError((name,ix,a[ix:ix+85],b[ix:ix+85]))

def main():
    env=os.environ.copy()
    for k in ('PYTHONOPTIMIZE','PYTHONPATH','PYTHONHOME'): env.pop(k,None)
    with tempfile.TemporaryDirectory(prefix='quinary-') as temp:
        work=Path(temp)
        for name in PROGRAMS+['transfer_check']:
            shutil.copyfile(SRC/(name+'.py'),work/(name+'.py'))
        for name in PROGRAMS:
            out=subprocess.check_output([sys.executable,'-B','-X','utf8',name+'.py'],
                                        cwd=work,env=env)
            target='low_rows_counts.txt' if name=='five_rows' else name+'.txt'
            check(target,out)
            if name in PRODUCTS:
                p=PRODUCTS[name]
                check(p,(work/p).read_bytes())
            print('OK',name,flush=True)
        print('Matched',len(PROGRAMS),'outputs and',len(PRODUCTS),'intermediate tables.')

if __name__=='__main__':main()
