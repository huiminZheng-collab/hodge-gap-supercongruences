"""Finite-slope constraints beyond the invertible leading square at 13."""
from twist import *
p=13
C=(36,1260,162,10,4,14,0,0,0,0,0)
Z=(0,)*11
V0=(0,0,8,8,12,1)
rows=(
 (11,0,11,9,7,5,5,1,3,12,7),
 (10,8,3,8,12,5,1,1,9,12,2),
 (12,7,6,9,9,3,4,6,3,6,10),
 (6,2,7,6,0,11,0,4,5,0,4),
 (7,11,6,7,0,2,0,9,8,0,9),
 (0,)*11
)
def predicted(u):
    return tuple((z+sum(a*t for a,t in zip(r,u)))%p for r,z in zip(rows,V0))

def table(u):
    orb=[(m,a+156*b) for m,(a,b) in enumerate(zip(C,u),2)]
    V=[r[:5] for r in norm_u(p,5,2,orb)[:5]]
    A=V[1]
    need(not (A[0]%13 or A[1]%13 or A[2]%13))
    x=A[0]//13%13
    d1=(A[1]//13-7*x)%13
    d2=(A[2]//13-7*x)%13
    return V,(x,V[2][0]//13%13,V[3][0]//13%13,d1,(d2-2*d1)%13,V[4][0]%13)

def raw(u,N,extra=0):
    M=p**N
    orb=[(m,a+156*b) for m,(a,b) in enumerate(zip(C,u),2)]
    V=norm_u(p,4,N+2,orb,extra)
    return [[p**min(3,i)*x%(p**(N+5)) for x in r] for i,r in enumerate(V)]
def slope(u,N,extra=0):
    M=p**N;K=M*p
    V=raw(u,N,extra)
    n=len(V)
    lam=[1]+[0]*(n-1)
    for _ in range(N+3):
        q=mul([lam],V,K*p)[0]
        lam=[x*pow(q[0],-1,K*p)%(K*p) for x in q]
    ee=lambda i: int(i>=3)
    S=[[(V[i][j]-V[i][0]*lam[j])*p**ee(j)//p**(2+ee(i))%K
        for j in range(1,n)] for i in range(1,n)]
    v=[V[i][0]//p**(2+ee(i))%K for i in range(1,n)]
    # Replace basis e2 by e2+2e3 (indices start at degree 1).
    W=identity(n-1);W[2][1]=2
    S=mul(inverse(W,K),mul(S,W,K),K)
    v[2]=(v[2]-2*v[1])%K
    need(all(not any(x%p for x in r) for r in S[2:]))
    A=[r[:2] for r in S[:2]]
    need(echelon(A,p,K))
    H=zero(2,n-3)
    for j in range(N+2):
        D=add(S[:2],mul(H,S[2:],K),K)
        H1=mul(inverse([r[:2] for r in D],K),[r[2:] for r in D],K)
        if H1==H:break
        H=H1
    else:raise ArithmeticError('unstable fixed point')
    a,b=mul([r+h for r,h in zip(identity(2),H)],[[x] for x in v],K)
    need(b[0]%p==0)
    Y=[a[0]%M,b[0]//p]
    x,y,z,t,d,w=predicted(u)
    need(Y[0]%p==x and Y[1]%p==(d*y+z+2*w)*pow(d+2,-1,p)%p)
    return Y
def jacobian(u):
    x,y,z,t,d,w=predicted(u)
    J=pow(d+2,-1,p)
    R=(d*y+z+2*w)*J%p
    return [list(rows[0]),[(a*d+b+c*(y-R))*J%p for a,b,c in zip(rows[1],rows[2],rows[4])]]
def plus(u,j,n):
    return tuple(a+(n if i==j else 0) for i,a in enumerate(u))
def main():
    for u in (Z,*(plus(Z,j,1) for j in range(11))):
        V,b=table(u)
        need(b==predicted(u),u,V,b,predicted(u))
        for n in range(2,5):need(not echelon([r[:n] for r in V[:n]],p,p))
        if u==Z:print('base',V,b)
    b=[list(rows[i]) for i in (0,1,2,4)]
    sel=next(J for J in __import__('itertools').combinations(range(11),4) if echelon([[r[j] for j in J] for r in b],p,p))
    I=[[r[j] for j in sel] for r in b]
    print('independent inputs',tuple(j+2 for j in sel),'minor',I,'inverse',inverse(I,p))
    print('base Y',slope(Z,3))
    u=plus(Z,1,11)
    for n in (1,2,3,4):
        Y=slope(u,n+1)
        need(Y==slope(u,n+1,extra=2))
        need(not any(a%p**n for a in Y))
        J=jacobian(u)
        for j in range(11):
            B=slope(plus(u,j,p**n),n+1)
            need(all((b-a-r[j]*p**n)%p**(n+1)==0 for a,b,r in zip(Y,B,J)))
        i,j=next((i,j) for i,j in product(range(11),repeat=2) if (J[0][i]*J[1][j]-J[0][j]*J[1][i])%p)
        h=mul(inverse([[a[i],a[j]] for a in J],p),[[-a//p**n] for a in Y],p)
        print('passes',n,'digits',u,'Y mod',p**(n+1),Y)
        u=plus(plus(u,i,p**n*h[0][0]),j,p**n*h[1][0])
    print('PASS')
if __name__=='__main__':main()
