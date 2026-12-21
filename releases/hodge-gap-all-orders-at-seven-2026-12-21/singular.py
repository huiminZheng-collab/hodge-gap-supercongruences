"""The four classes with all six leading minors singular at gap two."""
from math import comb
from mixed_digits import digit, power, mul, splits, layer
from mixed_scan import rows, det, center, extent, cases


def matrix(k,y):
    d=8
    M=7**d
    w=[mul(power(digit(2,b,d),k,M),power(digit(3,b,d),y,M),M) for b in range(4)]
    U=[[sum(g[i-j]*7**j*comb(t,j)*b**(t-j) for b,g in enumerate(w)
            for j in range(min(i,t)+1))%M for t in range(d)] for i in range(d)]
    lam=[1]+[0]*(d-1)
    for _ in range(3):
        h=[sum(a*b for a,b in zip(lam,col))%M for col in zip(*U)]
        lam=[x*pow(h[0],-1,M)%M for x in h]
    return [[(x-lam[j]*r[0])%M//7**i for j,x in enumerate(r)] for i,r in enumerate(U)]


def initial():
    rem=[]
    for k,x,y in cases():
        U=rows(k,x,y)
        if not U[0][0] or any(det(U,i+1) for i in range(1,7)):continue
        rem.append((k,x,y))
    print('All m1..m6 zero',rem)
    assert rem==[(44,2,1),(45,0,1),(45,0,3),(47,0,1)]
    assert extent(center(rows(44,2,1)),2)>=2
    for sp in splits(2,1):
        assert layer(44,sp,0,3,3)==[]
    print('44,2,1 all five splits excluded at layer three.')


def main():
    initial()
    for k,y in ((45,1),(45,3),(47,1)):
        vals=[]
        for t in range(7):
            D=matrix(k+42*t,y)
            U=rows(k,0,y)
            C=center(U)
            assert all((C[i][j]-D[i][j])%7==0 for i in range(1,7) for j in range(1,7))
            vals.append(tuple(D[i][j]//7%7 for i,j in ((1,1),(2,1),(1,2),(3,1))))
        print('k,y',k,y,'D11/7, D21/7, D12/7, D31/7',vals)
        if (k,y)==(45,1):
            assert all(v[0]==0 and v[1]==(3-t)%7 for t,v in enumerate(vals))
        if (k,y)==(45,3):
            assert all(v[0]==1 and v[1]==(6-3*t)%7 for t,v in enumerate(vals))
        if k==47:
            assert all(v[0]==6-t for t,v in enumerate(vals))
            assert vals[6]==(0,0,0,5)
    for j in range(7):
        k=171+294*j
        D=matrix(k,1)
        assert D[2][1]%343==49*(6-j)
        assert D[3][1]%49==42 and D[4][1]%7==2
        c=(2*(6-j)+3*6+4*2)%7
        assert bool(c)==(j!=5)
        print('k',k,'ell B e',c)
    D=matrix(1641,1)
    L=[0,0,1,1,1,2,2,2]
    A=[[0]*8 for _ in range(8)]
    for i in range(1,8):
        for j in range(1,8):
            x=7**(i+L[j])*D[i][j]
            assert x%7**(2+L[i])==0
            A[i][j]=x//7**(2+L[i])%49
    ell=[0,0,2,3,4,0,0,0]
    B=[[(x-(ell[j] if i==1 else 0))%49//7 for j,x in enumerate(r)] for i,r in enumerate(A)]
    assert all(A[i][j]%7==(ell[j] if i==1 else 0) for i in range(1,8) for j in range(1,8))
    u=[r[1] for r in B]
    assert u==[0,2,1,6,2,3,0,0]
    assert [r[2:6] for r in B[2:5]]==[[0,6,0,6],[0,0,0,0],[0,0,0,0]]
    z=sum(ell[i]*B[i][j]*u[j] for i in range(1,8) for j in range(1,8))%7
    print('k=1641, B e, ell B^2 e',u[1:],z)
    assert z==3


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run with assertions enabled.')
    main()
