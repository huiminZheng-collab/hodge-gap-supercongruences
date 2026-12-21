"""Cost two, t equal to one, through degree five in characteristic seven."""
from collections import Counter
from itertools import product
from math import comb
from seven_two import digit,mul,power,coefficient


def rows(u,k):
    A = [[0]*6 for i in range(6)]
    for b in range(7):
        f = [1,0,0,0,0,0]
        for x,n in enumerate((2,2,1,u,k,u,1)):
            for _ in range(n):
                for h in range(1,(x-1)%7+1):
                    y = pow(h,-1,7)
                    f = [((1+b*y)*a+y*c)%7 for a,c in zip(f,[0]+f)]
        for j in range(6):
            for i,x in enumerate(f):
                A[i][j] = (A[i][j]+x)%7
            f = [(b*a+c)%7 for a,c in zip(f,[0]+f)]
    return A


def det(A,n):
    B = [r[1:n+1] for r in A[1:n+1]]
    s = 1
    for j in range(n):
        h = next((h for h in range(j,n) if B[h][j]),None)
        if h is None:
            return 0
        if h!=j:
            s = -s
            B[h],B[j] = B[j],B[h]
        s *= B[j][j]
        z = pow(B[j][j],-1,7)
        for h in range(j+1,n):
            B[h] = [(x-B[h][j]*z*y)%7 for x,y in zip(B[h],B[j])]
    return s%7


def run():
    C = Counter()
    for u,k in product(range(45),range(1,43)):
        if (u+k)%7!=4 or k%3!=1:
            continue
        A = rows(u,k)
        assert A[2][0]==6
        if det(A,3):
            C['m3']+=1
        elif det(A,4):
            C['m4']+=1
        elif u==0:
            assert k==4
            C['orbit15']+=1
        else:
            print('u,k,D42,m5',u,k,A[4][2],det(A,5))
            assert A[4][2]==3 and det(A,5)
            assert u>=2 and k>=16
            C['m5']+=1
    print(C)
    for k in range(4,294,42):
        D = [[0]*7 for _ in range(7)]
        for b in range(4):
            w = mul(digit(15,b),power(2,b,k-2))
            for i,j in product(range(1,7),repeat=2):
                D[i][j] += sum(comb(j,l)*b**(j-l)*w[i-l] for l in range(min(i,j)+1))
        pair = [coefficient(D,i)%49 for i in (3,4)]
        assert any(pair)
        print('k,c3,c4',k,*pair)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Use assertions')
    run()
