"""Independent full commutation modulo 25, and the two lower-cut calculations."""
from fractions import Fraction
from itertools import product
from math import comb,factorial
from functools import lru_cache


def need(ok,*vals):
    if not ok:
        raise ArithmeticError(vals)


@lru_cache(None)
def coef(m,j):
    b=comb(2*j,j)
    if m==2:return Fraction(b,4**j)
    if m==3:return Fraction(b*comb(3*j,j),27**j)
    if m==4:return Fraction(b*comb(4*j,2*j),64**j)
    raise ValueError(m)


@lru_cache(None)
def digit(m,b):
    # Eleven-point Lagrange interpolation loses at most v_5(10!)=2.
    out=[0]*6
    for j in range(11):
        sample=coef(m,5*j+b)/coef(m,j)
        f=[1]
        for u in range(11):
            if u!=j:
                f=[r-u*s for r,s in zip([0]+f,f+[0])]
        scale=sample*(-1)**(10-j)/factorial(j)/factorial(10-j)
        for i in range(6):out[i]+=scale*f[i]
    out=[a/5**i for i,a in enumerate(out)]
    return [a.numerator*pow(a.denominator,-1,25)%25 for a in out]


def mul(*rows):
    out=[1]+[0]*5
    for row in rows:
        out=[sum(row[j]*out[i-j] for j in range(i+1))%25 for i in range(6)]
    return out


@lru_cache(None)
def fp(m,b,x):
    if x==0:return [1]+[0]*5
    f=fp(m,b,x//2)
    return mul(f,f,digit(m,b)) if x%2 else mul(f,f)


def divide(a,b):
    z=[]
    for i in range(len(a)):
        z.append((a[i]-sum(b[i-j]*z[j] for j in range(i)))*pow(b[0],-1,25)%25)
    return z


def block(x,w,y):
    D=[[0]*6 for _ in range(6)]
    for b in (0,1):
        f=mul(fp(2,b,x),fp(3,b,y),fp(4,b,w-y))
        for j in range(6):
            for i in range(6):
                D[i][j]=(D[i][j]+f[i])%25
            f=[(a+b*v)%25 for a,v in zip([0]+f,f)]
    return D


def solve(A,B):
    n=len(A)
    C=[a[:]+b[:] for a,b in zip(A,B)]
    for j in range(n):
        i=next((i for i in range(j,n) if C[i][j]%5),None)
        if i is None:return None
        C[i],C[j]=C[j],C[i]
        inv=pow(C[j][j],-1,25)
        C[j]=[inv*z%25 for z in C[j]]
        for i in range(n):
            if i==j:continue
            C[i]=[(a-C[i][j]*b)%25 for a,b in zip(C[i],C[j])]
    return [r[n:] for r in C]


def labels(A,k,second=False):
    D=[r[:k] for r in A[:k]]
    H=solve(D,[[r[k]] for r in A[:k]])
    if H is None:return None
    if second:
        D[k-1]=[(t+5*H[-1][0]*v)%25 for t,v in zip(D[k-1],A[k][:k])]
    out=[]
    for tail in product((0,1),repeat=k-2):
        c=(1,0)+tail
        rhs=[[c[i]*v%25 for v in row] for i,row in enumerate(D)]
        Q=solve(D,rhs)
        if second:
            for i in range(k-1):
                rhs[i]=[(z+5*Q[i][i+1]*v)%25 for z,v in zip(rhs[i],D[i+1])]
            Q=solve(D,rhs)
        p=25 if second else 5
        if all(Q[i][j]%p==(c[i] if i==j else 0)
               for i in range(k) for j in range(i+1)):
            out.append(''.join(map(str,c)))
    return out


def quotient():
    AA=[]
    for x,n in product(range(5),range(20)):
        if n%4==2:continue
        M=block(x,n+20-x,0)
        pairs=[(k,labels(M,k)) for k in (5,4,3,2)]
        pair=next(t for t in pairs if t[1] is not None)
        if pair[1]:
            AA.append((x,n))
            if x and n:
                need(labels(M,5)==['10111'])
            elif x:
                k=4+(x==3)
                need(labels(M,k)==['10101' if k==5 else '1010'])
            else:need(labels(M,4) is not None)
    need(AA==[(0,0),(0,5),(0,15),(1,0),(2,0),(2,1),(2,19),(3,0),(4,0)])
    print("leading classes",AA)
    for n in (1,19):
        count=0
        for x,w,y in product(range(2,100,5),range(6,106),range(5)):
            if (x+w)%20!=n:continue
            D=block(x,w,y)
            need(labels(D,5,True)==[],x,w,y)
            count+=1
        need(count==500)
        print("phase",n,"all full triangular conditions incompatible",count)


def logs(f):
    a,b,c=[u*pow(f[0],-1,5)%5 for u in f[1:4]]
    return [0,a,(b-3*a*a)%5,(c-a*b+2*a**3)%5,0,0]


def vpoly(j,c):
    # Invert f(T)+c f(T+1) on the flag, no recursive moments.
    V=[[int(i==j)+c*comb(j,i) for j in range(4)] for i in range(4)]
    b=[[int(i==j)*(1+c)] for i in range(4)]
    return [u[0]%5 for u in solve(V,b)]+[0,0]


def shift(f,b):
    return [sum(comb(j,i)*f[j]*b**(j-i) for j in range(i,6))%5 for i in range(6)]


def cuts():
    logs2,logs4,ratios,G=[],[],[],[]
    for b in (0,1):
        a,r,s=[digit(m,b) for m in (2,3,4)]
        h=divide(r,s)
        h[0]=(h[0]-1)%25
        need(all(t%5==0 for t in h))
        ratios.append([u//5 for u in h])
        logs2.append(logs(a))
        logs4.append(logs(s))
        G.append([v%5 for v in divide(s,a)])
        print("digit",b,"jets",logs2[-1][:4],logs4[-1][:4],ratios[-1][:4],G[-1][:4])
    for c in (1,2,3):
        equations={}
        for j in range(3):
            f=vpoly(j,c)
            for i in range(j+1,4):
                row=[]
                for K in (logs2,logs4,ratios):
                    row.append(sum(c**b*mul([0]+K[b][1:],shift(f,b))[i] for b in (0,1))%5)
                equations[i,j]=row
        print("phase",c,"rows",equations)
        for tail in product((0,1),repeat=2):
            labels=(1,0)+tail
            rows=[row for (i,j),row in equations.items() if labels[i]!=labels[j]]
            ker=[v for v in product(range(5),repeat=3)
                 if all(sum(a*b for a,b in zip(row,v))%5==0 for row in rows)]
            expected=[(a,-a%5,0) for a in range(5)] if c==1 and labels[3]==0 else [(0,0,0)]
            need(ker==expected)
    for w in range(5):
        def jet(i,j):
            return [sum(mul(*([G[b]]*w),shift([0]*j+[1]+[0]*(5-j),b-3),K[b])[i]
                        for b in (0,1))%5 for K in (logs2,ratios)]
        L=jet(1,0)
        M=jet(3,0)
        if w==2:
            q=sum(mul(*([G[b]]*w))[2] for b in (0,1))*3%5
            need(q==3)
            M=[(a-q*b)%5 for a,b in zip(jet(2,1),jet(0,1))]
        need((L[0]*M[1]-L[1]*M[0])%5)
        print("reflection",w,L,M)


if __name__=="__main__":
    quotient()
    cuts()
    print("PASS")
