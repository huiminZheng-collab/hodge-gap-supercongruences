"""Cross-check the last two weight-five cores at the optional prime 23."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'small'))
from scan import filter_large
import numpy as np
from math import gcd

if not __debug__:raise RuntimeError('enable assertions')
for C,L in (((9,14,14,24,24),[(14,12,89),(69,67,89)]),
            ((14,24,24,24,24),[(47,17,28),(102,72,28)])):
 assert all(m%23 for m in C) and gcd(110,506)==22
 assert all(z>=10 for x,y,z in L)
 residues=sorted({tuple(u%22 for u in t) for t in L})
 pool=np.array([(x,y,z+506*(z<10)) for a,b,c in residues
                for x in range(a,506,22) for y in range(b,506,22)
                for z in range(c,506,22)],dtype=np.int64)
 counts,left=filter_large(23,C,pool,1012,5)
 print(C,residues,counts,left[:5])
 assert len(pool)==24334 and not left
print('PASS')
