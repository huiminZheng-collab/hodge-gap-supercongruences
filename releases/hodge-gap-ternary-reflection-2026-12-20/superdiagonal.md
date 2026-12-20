# The superdiagonal in the two reflected ranges

Work modulo three with the notation $D_1=D+B$ of the [reflected flag](reflected-flag.md). In particular $B$ has just the superdiagonal $s_i=N_{i,i+1}$. The shifted inputs give columns $v_j$ supported on rows of parity $j$. We assume a denominator under the even central reduction of the [introduction](README.md). The starting congruence on the diagonal at $i\equiv g\bmod3$ is established in [the pole calculation](reflected-poles.md), without using the vanishing proved here.

**Proposition.** In each of the two cases below $B=0$ on the low square.

## 1. The order $4P-2b$

Use $P=3^t$, $t\ge3$, $1\le b<P/2$, $d=P-b$, $n=P-2b$ and $g=P+d-1$. The reflected flag yields $N_j=0$ for $j\le d$, so $s_i=0$ for $i<d$. Projecting its equation (2) to parity opposite to $j$ gives
$$
                  Bv_j\in\operatorname{span}(v_l:l<j)\qquad(j<d).
$$
For $j<d$ the column $v_j$ is represented by a polynomial divisible by $(1-X^2)^b$ of degree at most $P+j-1<g$. Indeed in (1) there we take twice the parity-$j$ part of
$$
                    (1-X^2)^b(1+X)^{n+j}.
$$
Its degree $P+j$ has the opposite parity. Thus $Bv_j$ has degree at most $P+j-2$ and is divisible by $X^d(1-X^2)^b$. The latter has degree $P+b$. This proves $Bv_j=0$ for $j\le b-1$.

If any $s_i$ is nonzero, take the least such $i$ and put $m=i+1$. By the first kernel in the reflected flag, $i=2n+3l\equiv d\bmod3$, so $m\not\equiv g\bmod3$. If $m<P$, the visibility assertion there gives a $j\le b-1$ with $v_j(m)\ne0$, a contradiction. If $m=P+r$, take $j=r+1<d$. Now $v_j(m)\ne0$ and $Bv_j$ vanishes below row $m-1$ by minimality. Its degree is at most $P+j-2=m-1$, so it is a nonzero monomial. This contradicts divisibility by $(1-X^2)^b$.

## 2. The order $6P-2b$

Use $P=3^t$, $t\ge2$, $1\le b<P$, $e=3P-b$, $g=e-1$ and $m=\nu_0(b)>0$ as in [the upper flag](upper-flag.md). The first missing pivot is $j_0=e-3m>P$. In addition to $m\le b/3$, we have $m\le(P-b)/3$. For $b>P/2$ this follows from $\nu_0(b)=\nu_0(P-b)$ in the Hankel recursion. Hence
$$
                  9m\le3(P-b)\le e-b,\qquad 2e+b\le3j_0 .
$$
We have $N_j=0$ for $j\le j_0$ by strict triangularity and the first kernel. Thus for $j<b$ the vector $Bv_j$ vanishes below index $j_0$ and belongs to the span of the preceding shifted columns.

Restriction to rows $0,\ldots,j_0-1$ is injective on the span of the first $b$ columns. Indeed, for a combination with shifted input $f$ of degree $<b$, put $R=X^{2e}f(X)$. Apart from a unit the output is the sum of the three translates of $R$, truncated to $g$ positions. If the initial rows vanish then this translation-invariant polynomial vanishes to order at least $j_0$ at $0,1,-1$. Its degree is less than $2e+b\le3j_0$, so it vanishes identically.

This proves $Bv_j=0$ for $j<b$. A nonzero $s_i$ would require $i=j_0+3l$ by the filtered reflection of the short-interval notes. Then $i+1\not\equiv g\bmod3$, and the visibility assertion of the upper flag supplies a nonzero coordinate in row $i+1$ of some $v_j$ with $j<b$, a contradiction.
