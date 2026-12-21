"""Exercise the possible loss at degree five using actual high-lift changes."""
if not __debug__:
    raise RuntimeError("Run without Python optimization or use replay.py")

from audit_one_five import BASE,matrix,residues,newton

residues()
for h in (2,3,4):
    M=5**h
    changes=0
    raw=0
    for m,(a,b) in BASE.items():
        for t,k in [(10,32),(11,33),(12,34),(15,35),(1000,126)]:
            u=0
            q,D=matrix(m,t,k,u)
            c=newton(D)
            for T,K,U in ((t+4*M,k,u),(t,k+4*M,u),(t+M,k+3*M,u),(t+4*M,k,u+M//5)):
                Q,E=matrix(m,T,K,U)
                C=newton(E)
                assert all((x-y)%M==0 for x,y in zip(c[1:],C[1:]))
                assert all((x-y)%M==0 for x,y in zip(q[:5],Q[:5]))
                for i in range(1,9):
                    assert all((x-y)%(M if i<=5 else M//5)==0 for x,y in zip(D[i],E[i]))
                assert (Q[5]-q[5])%(M//5)==0
                changes+=1
                raw+=bool((Q[5]-q[5])%M)
    print("h",h,"changes",changes,"raw q5 failures",raw,"centered or c5 failures",0)
