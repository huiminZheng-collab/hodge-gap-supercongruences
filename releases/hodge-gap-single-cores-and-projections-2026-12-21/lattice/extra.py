"""Check the optional sixth row used to guarantee a nonnilpotent line."""
from math import gcd,lcm
from uniform import four,five,det,need

def v(n,l):
    a=0
    while n%l==0:n//=l;a+=1
    return a

def bdet(A):
    # Fraction-free elimination. Row interchanges do not affect absolute values.
    A=[r[:] for r in A];d=1
    for k in range(len(A)-1):
        i=next(i for i in range(k,len(A)) if A[i][k])
        A[k],A[i]=A[i],A[k]
        for i in range(k+1,len(A)):
            for j in range(k+1,len(A)):
                a,b=divmod(A[k][k]*A[i][j]-A[k][j]*A[i][k],d)
                need(b==0);A[i][j]=a
        d=A[k][k]
    return abs(A[-1][-1])

if __name__=='__main__':
    P=(2,3,5,7,11,13,17,19)
    L=lcm(*range(1,22));A=[]
    for m in range(2,23):
        a=[-m*v(m,l) for l in P]
        b=[sum(v(i,l) for i in range(1,m))-(m-1)*v(m,l) for l in P]
        c=[x*L**i for i,x in enumerate(four(m))]
        need(all(int(x)==x for x in c))
        A.append(a+b+list(map(int,c)))
    d1=bdet(A[1:]);d2=bdet(A[:1]+A[2:])
    g=gcd(d1,d2)
    print('determinants',d1,d2)
    print('gcd',g)
    need(g==2**8*3**5*5**2*7*11*13*17**2*19**2)
    for p,t in ((13,6),(17,1),(19,12)):
        q=lambda i:(pow(i,p-1,p*p)-1)//p
        B=[five(m,p)+[sum(q(i) for i in range(1,m))-(m-1)*q(m)] for m in range(2,8)]
        need(det(B)%p==t)
        print('p',p,'det',t)
    print('PASS')
