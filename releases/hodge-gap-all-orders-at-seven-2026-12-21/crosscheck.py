"""Check the two-deletion result via shifted weight equations, full digits,
and the uncentered characteristic polynomial, with other representatives."""
from transfer import *


def genuine(ms,z,h):
    H = 7**h
    t,u,k = cnt(ms)
    T,U,K,V,W = z
    x2 = (K-k)%H + 6*H
    x3 = (U-u-V)%H + 6*H
    x4 = (T-t-V-W)%H
    x4 += H*((3-t-x4-V-W-2*(k+x2))%6)
    return x2,x3,x4,V,W


def compare(ms,z,h):
    v = genuine(ms,z,h)
    U = matrix(ms,v,7)
    c,g = principal(U)
    D = center(U)
    assert all(not c[i]%7**h for i in range(3,7))
    assert not U[1][0]%49
    if h==3:
        assert not deltas(U,2)[1][1]%7**5
    return U,c,D


def run():
    C=Counter()
    count=0
    for ms in TYPES:
        y=linear(ms)
        A=[r+[-b] for r,b in zip(columns()[:5],y)]
        sol=solve(A,5)
        assert len(sol)==1
        T,U,K,V,W=sol[0]
        z=(7*T,7*U,7*K,V,W)
        Z,c,D=compare(ms,z,2)
        g=c[2]//7%7
        assert not c[2]%7
        C[g]+=1
        # Second iterate combination, eliminating the low input column.
        w=mv(D,[0]+[7**i*r[0] for i,r in enumerate(Z) if i])
        k=(w[2]-D[2][1]*pow(D[1][1],-1,M)*w[1])%M
        assert k%343==0 and k//343%7==(-2-g)%7
        assert (D[4][4]+D[5][4])%49==7*((4*g)%7)
        assert c[7]%49==7*((-g)%7)
        if g:
            continue
        # This check restores the phase by changing the total count at 4
        # and the total at 2 jointly. It uses normalized iterates.
        def next_level(v):
            return tuple(a+b*i for a,b,i in zip(z,(49,49,49,7,7),v))
        def eq(v):
            P=matrix(ms,genuine(ms,next_level(v),3),7)
            L,_=principal(P)
            x=deltas(P,2)[1][1]
            return [x//7**4%7]+[r//49%7 for r in L[3:7]]
        B=affine(eq)
        S=solve(B,5)
        assert len(S)==1
        z2=next_level(S[0])
        _,c2,_=compare(ms,z2,3)
        pair=tuple(x%343 for x in c2[7:9])
        assert any(pair)
        print(ms,z2,pair)
        count+=1
    assert count==9 and [C[i] for i in range(7)]==[9,11,10,10,15,13,10]
    print('by g',C)
    for k in range(4,294,42):
        P=matrix((15,),(k+292,0,0,0,0),7)
        c,_=principal(P)
        pair=tuple(x%49 for x in c[3:5])
        assert any(pair)
        print('orbit 15',k,pair)
    # Minimal t at the period boundary. Shift t and restore the phase.
    n=0
    for ms in TYPES:
        t,u,k=cnt(ms)
        for h in (2,3):
            H=7**h
            T=7 if h==2 else 49
            K=7 if h==2 else 49
            x2=(K-k)%H
            x2+=H*((3-T-2*(k+x2))%6//2)
            assert (T+2*(k+x2))%6==3
            x3=H-u
            x4=T-t
            v=x2,x3,x4,0,0
            U=matrix(ms,v,7)
            c,_=principal(U)
            for w in ((x2+H,x3+H,x4+4*H,0,0),
                      (x2,x3-H//7,x4+6*H-2*H//7,H//7,H//7)):
                P=matrix(ms,w,7)
                p,_=principal(P)
                assert U[1][0]%H==P[1][0]%H
                assert all(not (a-b)%H for a,b in zip(c[2:6+h],p[2:6+h]))
                n+=1
    print('period comparisons',n)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Use assertions')
    run()
