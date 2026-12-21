"""Gap-two test at five without a deletion. Import transfer_check.py."""
if not __debug__:
    raise RuntimeError("Run without Python optimization or use replay.py")

from transfer_check import weights,iterate,shift
from collections import Counter

def square(k,u,v):
    # Ordinary z-coordinates, precision 5^5 before row normalization.
    p=5
    D=5
    m=p**D
    W=weights(p,D,[(2,k),(3,u),(4,v)])
    U=[[0]*4 for _ in range(4)]
    for x,w in enumerate(W):
        for i,row in enumerate(shift(p,D,x)[:4]):
            for j,a in row:
                if j<4:
                    for ell in range(i,4):
                        U[ell][j]+=a*w[ell-i]
    if U[0][0]%p==0:return
    # Two steps suffice to recover the invariant functional mod 25.
    lam=[int(j==0) for j in range(4)]
    for _ in range(2):
        lam=[sum(x*y for x,y in zip(lam,c))%m for c in zip(*U)]
        lam=[x*pow(lam[0],-1,m)%m for x in lam]
    D=[[((y-lam[j]*r[0])%m)//p**i for j,y in enumerate(r)] for i,r in enumerate(U)]
    return U[1][0]//5%5,U[2][0]//25%5,D

def cases(k,t):
    out=square(k,0,t)
    if not out:return "nonordinary"
    q,r,M=out
    _,A,B,C=[x%5 for x in M[1]]
    _,D,E,F=[x%5 for x in M[2]]
    _,G,H,I=[x%5 for x in M[3]]
    if A:return "first"
    if B*D:return "cycle"
    if not q and not B*r:return "stable"
    if (A*(E*I-F*H)+B*(F*G-D*I)+C*(D*H-E*G))%5:return "invertible"
    assert (k%20,t) in [(3,1),(1,3)],(k,t,out)
    return "exceptional"

def first_digit():
    for group in [[0],[1],[2],[3],range(4,24)]:
        counts=Counter(cases(k,t) for t in group for k in range(4,24))
        print(group,dict(counts))

def second_digit():
    for t in [1,3]:
        for u in range(t+1):
            vals=[]
            for j in range(5):
                k=(3 if t==1 else 1)+20*j
                q,r,M=square(k,u,t-u)
                if t==1:
                    assert (q,r)==(2,0)
                    assert [[x%5 for x in M[i][1:]] for i in (1,2,3)]==[
                        [0,2,2],[0,0,0],[0,0,0]]
                    vals.append(M[2][1]//5%5)
                else:
                    assert (q,r)==(1,2)
                    assert [[x%5 for x in M[i][1:]] for i in (1,2,3)]==[
                        [0,0,1],[2,0,2],[0,0,0]]
                    vals.append(M[1][2]//5%5)
            print("t,u",t,u,"second digits",vals)
            assert vals==([3,0,2,4,1] if t==1 else [0,2,4,1,3])

def shortened():
    # Use t=3, k=1+100j. Digits 0,1,2 only.
    for u in (0,2,3):
        out=[]
        for j in range(7):
            k=1+100*j
            W=weights(5,11,[(2,k),(3,u),(4,3-u)])[:3]
            d=iterate(5,11,W,5)
            z=[]
            for s,g in enumerate(d,1):
                div=5**(2*s-1)
                assert all(x%div==0 for x in g)
                z.append((g[1]//div%25,g[2]//div%25))
            if u!=3:
                x,y=z[2]
                v,w=z[3]
                assert x%5
                out.append((x*w-y*v)%25)
            else:
                assert z[1][1]%5==3 and z[2][1]%5==0
                out.append(z[4][1])
        assert out==[{0:15,2:20,3:5}[u]]*7
        print("t=3 u",u,"obstructions",out)
if __name__=="__main__":
    first_digit()
    second_digit()
    shortened()

def third_slope():
    exceptions=[]
    for t in range(1,24):
        for k in range(4,24):
            d=square(k,0,t)
            if not d: continue
            q,r,M=d
            _,A,B,C=[x%5 for x in M[1]]
            _,D,E,F=[x%5 for x in M[2]]
            _,G,H,I=[x%5 for x in M[3]]
            if q or (A*E-B*D)%5 or (A*(E*I-F*H)+B*(F*G-D*I)+C*(D*H-E*G))%5:
                continue
            exceptions.append((k,t))
            if t==1:
                assert (k,r,A,D,E,F)==(22,0,4,0,0,0)
            else:
                assert t>=4 and (A,B,G,H)==(1,1,4,4)
    print("residual mixed gap-three data",exceptions)
    for k,u,v in [(23,0,1),(23,1,0),(1,1,2)]:
        q,r,M=square(k,u,v)
        assert q!=0 and M[1][1]//5%5!=0
        print("persistent first coordinate", k,u,v,q,M[1][1]//5%5)

if __name__=="__main__":
    third_slope()

def halves_gap_three():
    residual={}
    for k in range(4,24):
        data=square(k,0,0)
        if not data:continue
        q,r,M=data
        _,A,B,C=[x%5 for x in M[1]]
        _,D,E,F=[x%5 for x in M[2]]
        _,G,H,I=[x%5 for x in M[3]]
        if q or (A*E-B*D)%5 or (A*(E*I-F*H)+B*(F*G-D*I)+C*(D*H-E*G))%5:
            continue
        residual[k]=(r,A,B,C,D,E,F,G,H,I)
    assert sorted(residual)==[4,11,16,18,22,23]
    print("half residues and second seed, nine entries")
    for k,row in residual.items():print(k,*row)
    for k0 in (11,16,18):
        checks=[]
        for j in range(11):
            W=weights(5,12,[(2,k0+20*j)])[:3]
            d=iterate(5,12,W,4)
            x=[]
            for s,g in enumerate(d,1):
                div=5**(3*s-1)
                assert g[2]%div==0
                x.append(g[2]//div%5)
            checks.append((x[1]*x[3]-x[2]*x[2])%5)
        assert len(set(checks))==1 and checks[0]!=0
        print("half determinant",k0,checks)

if __name__=="__main__":
    halves_gap_three()
