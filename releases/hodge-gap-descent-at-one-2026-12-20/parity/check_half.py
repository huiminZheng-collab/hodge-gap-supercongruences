"""Verify pure half-parameter certificate coefficients by digit reduction.
Usage: python -B check_half.py path/to/half.tsv
"""
import sys
from pathlib import Path
from math import comb
from twisted import check, digit, mm

def det_poly(M,mod):
    # Compute on integer lifts to make all divisions exact.
    n=len(M)
    tr=[0]
    c=[1]
    T=M
    for i in range(1,n+1):
        tr.append(sum(T[j][j] for j in range(n)))
        a=-sum(tr[j]*c[i-j] for j in range(1,i+1))
        check(a%i==0,'Newton')
        c.append(a//i)
        T=[[sum(a*b for a,b in zip(row,col)) for col in zip(*M)] for row in T]
    return [v%mod for v in c]

def expand(q,d,p):
    h=len(q)-1
    W=p**(d-1)
    a=[0]*(2*h+1)
    for i,b in enumerate(q):
        for j in range(i+1):
            a[h-i+2*j]+=b*comb(i,j)*W**j
    return a

def pure(d,p):
    e=d//2
    n=2*(e//2)
    prec=(d-1)*(n//2)+n+2
    mod=p**prec
    check(mod > 2*2**n*p**((d-1)*(n//2)),'Weil bound')
    L=digit(p,d,prec)
    polys=[]
    for parity in [0,1]:
        R=[r[parity::2] for r in L[parity::2]]
        a=det_poly(R,mod)
        if parity==(e-1)%2:
            lam=(-1)**(e*((p-1)//2))*p**(e-1)
            for i in range(1,len(a)):
                a[i]=(a[i]+lam*a[i-1])%mod
            check(a[-1]==0,'line')
            a.pop()
        polys.append([x-mod if 2*x>mod else x for x in a])
    return prec,polys

def main(path):
    lines=Path(path).read_text(encoding='ascii').splitlines()
    for line in lines:
        D,B,ell,N,ap,am=line.split('\t')
        d,p=int(D),int(B)
        expected=[expand(list(map(int,q.split(','))),d,p) for q in (ap,am)]
        prec,found=pure(d,p)
        check(expected==found,(d,p,expected,found))
        print('d',d,'p',p,'prec',prec,'pure polynomial degrees',*[len(q)-1 for q in found])
    print('matched',2*len(lines),'pure factors')
if __name__=='__main__':
    main(sys.argv[1])
