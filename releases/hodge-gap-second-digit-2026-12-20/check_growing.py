"""Independent finite checks for the theorem on growing low kernels."""
from math import comb

def check(ok):
    if not ok:
        raise ArithmeticError("failed check")

def rank(rows):
    have={}
    for row in rows:
        v=[x%3 for x in row]
        while True:
            j=next((j for j,x in enumerate(v) if x),None)
            if j is None:break
            if j not in have:
                have[j]=[x*v[j]%3 for x in v]
                break
            v=[(x-v[j]*y)%3 for x,y in zip(v,have[j])]
    return len(have)

def low(P,b):
    # Work after multiplying the output by the common unit (1-X^2)^b.
    # Digit two is zero mod (9,X^g), since (X+3/2)^(2P+2b) is.
    n=P-2*b
    d=2*P+2*b
    g=P+b-1
    u=[comb(d,i)%9 for i in range(g)]
    v=[comb(d,i)*pow(5,d-i,9)%9 for i in range(g)]
    cols=[]
    for j in range(g):
        cols.append([(x+y)%9 for x,y in zip(u,v)])
        u=[0]+u[:-1]
        v=[(x+y)%9 for x,y in zip(v,[0]+v)]
    check(g-rank(cols)==b)
    piv=[comb(n,i)%9 for i in range(n+1)]+[0]*(g-n-1)
    out=[]
    for j in range(b):
        a=[sum(x*y for x,y in zip(row,piv))%9 for row in zip(*cols)]
        check(all(x%3==0 for x in a))
        out.append([x//3 for x in a])
        # Multiply by X^3-X to get the next kernel vector.
        piv=[(x-y)%9 for x,y in zip([0]*3+piv,[0]+piv)][:g]
    K=[[(i+j+2)*comb(i+j,i)%3 if (i+j)%2==0 else 0 for j in range(b)] for i in range(b)]
    null=b-rank(K)
    check(g-rank(cols+out)==null)
    # The complement and parity statements require the separation of (1).
    eta=1
    while eta<b:eta*=3
    if P>=9*eta:
        # In this range of tests t<=4, so a=eta for b>=2.
        vecs=[]
        for i in range(b+2*eta,2*b+2*eta):
            a=[0]*g
            for k in range(b+1):a[i+2*k]=(-1)**k*comb(b,k)
            vecs.append(a)
        check(rank(cols+vecs)==g)
        # Check the actual normalized columns separately, restoring the inverse unit.
        for i in range(n,g):
            check(any(sum(comb(b+k-1,k)*col[i-2*k] for k in range(i//2+1))%3
                      for col in cols[:2*b]))
    return null

def v3(x):
    check(x>0)
    n=0
    while x%3==0:x//=3;n+=1
    return n

def factorial_v(x):
    n=0
    while x:x//=3;n+=x
    return n

def carries(t,b):
    a=1
    while a<b or 2*a<t:a*=3
    P=3**t
    count=0
    for j in range(b):
        for i in range(j):
            for l in range(t+1):
                for u in range(l+1):
                    x=P-2*a-1-i+u
                    y=P-2*a-1-j+l-u
                    if (x+y)%2:continue
                    val=factorial_v(x+y)-factorial_v(x)-factorial_v(y)-v3((x+y)//2)
                    check(val+l>=int(l!=0))
                    count+=1
    return count

if __name__=='__main__':
    print("P, number of sizes b, nullities after using the second digit")
    for P in (9,27,81):
        z=[low(P,b) for b in range(1,P//3+1)]
        print(P,len(z),*z)
    print("t, sizes tested, carry checks")
    for t in range(3,11):
        cases=[b for b in (2,3,4,5,7,8,9,10,13,17,20,27,28,39,77,81)
               if b<=3**(t//2)]
        print(t,len(cases),sum(carries(t,b) for b in cases))
