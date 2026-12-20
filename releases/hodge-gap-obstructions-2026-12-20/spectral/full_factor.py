"""Check full Fredholm factors on the reciprocal-pair certificate sample.
Use from the spectral directory. Reads the paired certificates in ../counter.
"""
from ast import literal_eval
from fractions import Fraction
from math import gcd
from pathlib import Path
from spectral_check import check, mat, char_poly, reduced, vp, polydiv, prepare

def linear(poly, lam, mod):
    return [(x-lam*y)%mod for x,y in zip(poly+[0],[0]+poly)]

def one(d,D,tau,data):
    p,aux,T,eig,poly,pairs=data
    alpha=tuple(Fraction(i,h) for h in D for i in range(1,h) if gcd(i,h)==1)
    check(len(alpha)==d,'rank')
    n=d+4
    mod=p**n
    full=poly[:]
    evenline = tau==1 and d%2==0
    if evenline:
        sign=(-1)**sum(((a.numerator-a.denominator)*pow(a.denominator,-1,p))%p
                       for a in list(alpha) if 2*a<1)
        sign*=(-1)**((alpha.count(Fraction(1,2))//2)*((p-1)//2))
        check(eig==sign*p**(d//2-1), ('line',d,D,tau,p,eig,sign))
        full=linear(full,eig,mod)
    check(len(full)==d+1-(tau==1),'degree')
    for j in range(d,n):
        full=linear(full,p**j,mod)
    U=mat(alpha,tau,p,n)
    A,B=char_poly(U,mod)
    check([x%mod for x in full]+[0]*(n+1-len(full))==A,(d,D,tau,p,full,A))
    return evenline, (A[1]%p!=0)

def stress():
    p,r,acc=5,3,10
    n=3*8+acc
    alpha=[Fraction(1,2)]*4+[Fraction(1,3),Fraction(2,3)]
    U=mat(alpha,1,p,n)
    A,B=char_poly(U,p**n)
    mu,C=reduced(A,p,n)
    P=[1,-4,1390,-12500,9765625]
    check(reduced(P,p,n)[0]==mu,'root normalization')
    R=reduced(P,p,n)[1]
    # B/Tate, where Tate=1+25T. Obtain division in the formal power series ring.
    J=[1]
    for b in B[1:]:
        J.append((b-25*J[-1])%p**n)
    # The normalized test can use the original B, with the geometric
    # denominator P/(1-mu*T) times (1+25T). For the version after
    # cancellation, use S=(P/(1-mu*T)) and J=B/(1+25T).
    ell=max(r*i-vp(x,p) for i,x in enumerate(R))
    check(ell==2 and (vp(J[1],p)+ell>=3),'content')
    # Compute the distinguished polynomial of the reduced denominator.
    modulus=p**acc
    def scaled(V):
        check(all(vp(v,p)+ell>=r*i for i,v in enumerate(V)), 'integrality')
        return [x*p**ell//p**(r*i)%modulus for i,x in enumerate(V)]
    Y=scaled(R)
    m=next(i for i,x in enumerate(Y) if x%p)
    check(m==1,'pure degree')
    W=prepare(Y,p,acc,m)
    # After division by the line, v(J_i)>=h_i for i>=2 (row exponents
    # on the residue kernel omit row 2). For i>=9, h_i-3i>=18.
    eta=polydiv(scaled(J[:9]),W,modulus)[1]
    check(vp(eta[0],p)==3,'pure remainder')
    print('stress p=5 r=3 reduced m',m,'ell',ell,'W',W,'eta',eta,'mod',modulus)
    print('unit root mod 125',mu%125,'F1 mod 125',U[0][0]%125,
          'error mod 125',(U[0][0]-mu)%125)
    check(vp((U[0][0]-mu)%125,p)==2,'loss')

def main():
    counts={-1:0,1:0}
    lines=ordinary=0
    inputs=(Path(__file__).resolve().parents[1]/'counter'/'certificates.txt').read_text(encoding='utf-8-sig')
    for row in inputs.splitlines():
        d,D,tau,data=literal_eval(row)
        extra,is_unit=one(d,D,tau,data)
        counts[tau]+=1
        lines+=int(extra)
        ordinary+=int(is_unit)
    print('checked',sum(counts.values()),'by sign',counts,'low lines',lines,'ordinary',ordinary)
    stress()
if __name__=='__main__':
    main()
