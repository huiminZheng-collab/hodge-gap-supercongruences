"""Logarithms of the first two quinary digit weights for three rational orbits."""

if not __debug__:
    raise RuntimeError("Run without Python optimization or use replay.py")

from transfer_check import digits, mul, add


def logs(m,b):
    # Use digits in z, then divide out the change X=5z.
    M=5**6
    f=digits(5,6,m)[b]
    assert f[0]%5==(1 if b==0 else 3)
    f=(0,)+tuple(x*pow(f[0],-1,M)%M for x in f[1:4])
    p=(1,0,0,0)
    L=(0,)*4
    for j in range(1,4):
        p=mul(p,f,M)
        L=add(L,[x*(-1)**(j-1)*pow(j,-1,M) for x in p],M)
    return [x//5**i%125 for i,x in enumerate(L) if i]


def matrix(b):
    a=logs(2,b)
    c=logs(4,b)
    d=logs(3,b)
    assert all((x-y)%5==0 for x,y in zip(d,c))
    return [[x,y,(z-y)//5] for x,y,z in zip(a,c,d)]


def det(M):
    (a,b,c),(d,e,f),(g,h,i)=M
    return a*(e*i-f*h)+b*(f*g-d*i)+c*(d*h-e*g)


if __name__=='__main__':
    for m in range(2,5):
        print(m,logs(m,0),logs(m,1))
    A=matrix(0)
    B=matrix(1)
    for w in (1,2,3):
        J=[[(x+w*y)%25 for x,y in zip(a,b)] for a,b in zip(A,B)]
        print(w,J,det(J)%25)
        assert det(J)%25==(20,24,4)[w-1]
        if w==1:
            assert J==[[4,4,11],[11,6,1],[6,6,3]]
            H=(4,3,1)
            assert all(sum(x*y for x,y in zip(col,H))%5==0 for col in zip(*J))
            assert all((a-b)%5==0 for a,b,c in J)
            assert sum((a-b)*h for (a,b,c),h in zip(J,H))%25==15
            assert [(a-b)%5 for a,b,c in A[:2]]==[2,0]
