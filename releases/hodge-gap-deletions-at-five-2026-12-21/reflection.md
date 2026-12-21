# Reflection for the two active shifts

Use [the orbit weights](empty.md) with $w=y+z$.

## 1. An exact symmetry of the active weights

Put $P(X)=\phi_{2,0}(X)$ and
$$
 J(X)=\frac{(X+1/2)(X+3/2)}{(X+1)(X+2)},\qquad
 E(X)=\frac{\prod_{i=0,1,3,4}(X+i+1/2)}{\prod_{j=1}^4(X+j)}.
$$
We have $\phi_{2,2}(X)=P(X)J(X)$ and $P(X+5)=P(X)E(X)$ on $5\mathbf Z_5$. The latter follows at $X=5n$ by cancelling the factor containing 5 in the numerator and denominator, then by continuity. Direct multiplication gives
$$
 E(X)E(-15/2-X)=J(X)/J(X+5),\qquad J(-5/2-X)=1/J(X).
$$
Consequently $\phi_{2,2}(-5/2-X)/P(X)$ is invariant under $X\mapsto X+5$. It is constant by density and equals 1 at $X=-5/4$. These analytic identities also give identities of the corresponding series after scaling.

The elementary factorial identity $A_4(n)=A_2(n)A_2(2n)$ gives, for $b=0,1$,
$$
 g_b(T)=\phi_{4,b}(5T)/\phi_{2,b}(5T)=\phi_{2,2b}(10T).
$$
With $\iota(T)=-1/4-T$ we have $g_0(T)=g_1(\iota(T))$ and $\iota(5T+b)=5\iota(T)+1-b$. Thus
$$
             B_*h(T)=\sum_{b=0,1}g_b(T)^w h(5T+b)
$$
commutes with pullback by $\iota$. Both weights have constant 1 modulo 5.
