"""Endpoint p=d-1. Check the exceptional row and rank-two residuals.
Run python -B edge.py alongside descent.py.
"""
from math import prod
from descent import candidates, alphas, ordinary, vp, require

def row(alpha,p):
    # D0(t+X) as coefficients in F_p[X]/X^p.  Using all p columns.
    e=(p+1)//2
    mult=[0]*p
    for a,m in alpha:
        r=(a*pow(m,-1,p)-1)%p
        for j in range(1,r+1):
            mult[j]+=1
    rows=[[0]*p for _ in range(p)]
    for t in range(p):
        g=[1]+[0]*(p-1)
        for j in range(1,p):
            c=pow(j,-1,p)
            for _ in range(mult[j]):
                g=[c*((t+j)*x+y)%p for x,y in zip(g,[0]+g)]
        for k in range(p):
            for i,v in enumerate(g):
                rows[i][k]=(rows[i][k]+v)%p
            g=[(t*x+y)%p for x,y in zip(g,[0]+g)]
    # Apply (1-X^(p-1))^(-e) modulo X^p, then subtract the claimed defect.
    rows[p-1]=[(x+e*y)%p for x,y in zip(rows[p-1],rows[0])]
    require(all(not any(r) for r in rows[e:p-1]),'intervening row')
    require(rows[-1]==[e*x%p for x in rows[0]],'last row')
    require(rows[0][0]==ordinary(alpha,p),'constant')
    return any(rows[-1])

def residual(D,p):
    # Here A has rank two. Calculate U1(j), and gamma from F_w / F_(w-1)
    # via the ordinary one-digit bound. The test uses no high-gap congruence.
    alpha=alphas(D)
    if not ordinary(alpha,p):
        print('nonordinary',p,D)
        return 0
    w=p
    e=(p+1)//2
    mod=p**w
    d=len(alpha)
    den=prod(m for a,m in alpha)
    terms=[1]
    v=0
    unit=1
    for k in range(mod-1):
        t,h=vp(k+1,p)
        v-=t*d
        unit=unit*pow(den*h**d,-1,mod)%mod
        for a,m in alpha:
            t,h=vp(a+k*m,p)
            unit=unit*h%mod
            v+=t
        require(v>=0,'integrality')
        terms.append(unit*p**v%mod)
    gamma=sum(terms)*pow(sum(terms[:mod//p]),-1,mod)%mod
    q=min((-a*pow(m,-1,p))%p for a,m in alpha)
    support=[]
    for j in range(q+1):
        val=sum(terms[p*j:p*(j+1)])*pow(terms[j],-1,mod)%mod
        delta=(val-gamma)%mod
        require(delta%(p**(w-1))==0,'divisibility')
        support.append(delta//p**(w-1)*pow(e*gamma,-1,p)%p)
    require(not any(support),'residual',D,support)
    print('rank two',p,D,'gamma mod',mod,gamma,'a(0..q) mod p',support)
    return len(support)

def main():
    total=0
    for p in [3,5,7,11]:
        d=p+1
        tested=visible=0
        for D in candidates(d):
            if any(m%p==0 for m in D):continue
            tested+=1
            visible+=row(alphas(D),p)
            if d==4 or d==6 and D==(2,)*d:
                total+=residual(D,p)
        print('row correction p',p,'cases',tested,'nonzero defect',visible)
    print('rank-two support values',total)

if __name__=='__main__':main()
