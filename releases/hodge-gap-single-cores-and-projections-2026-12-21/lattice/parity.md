# Parity of the full low translation block in every odd order

The following proof uses only finite-field linear algebra. Its central choice is to apply a **reflected first difference** before taking the highest coefficient. Reflection makes the difference pairing symmetric, and the difference removes the invariant directions. No geometric splitting, ordinarity or actual lift of the residue multiset is needed for Theorem 4.

## 1. The full low square

Let $p$ be odd, $h=(p-1)/2$, $d=2g+1\ge3$. Take one central residue $h+1$ and any $g$ complementary pairs
$$
                   (s_j,p+1-s_j),\qquad 1\le s_j\le h+1 .
$$
Thus $s_j=1$ gives the pair $(1,0)$ and $s_j=h+1$ gives two more central entries. This represents every symmetric multiset of odd size. For a residue $a$ put $r_a=[a-1]_p$ in $0,\ldots,p-1$. In $\mathbf F_p[X]$ write
$$
 D(X)=\prod_a\prod_{i=1}^{r_a}(1+X/i),\quad M=\deg D=dh,\quad
 Y=X^p-X,\quad E G(X)=G(X+1),\quad \mathcal T f=\sum_{b=0}^{p-1} E^b(D f).
$$
The product over $a$ uses multiplicities. Write $Q_g=([X^i]\mathcal T X^j)_{0\le i,j<g}$.

**Theorem 4.** At every odd prime without any relation between $d$ and $p$,
$$
          \boxed{\quad\dim\ker Q_g\equiv\sum_{j=1}^g(s_j-1)\pmod2.\quad}    \tag{1}
$$
In particular the rank of this square has a fixed parity even when the ordinary row is zero. Multiplication on the output by a common unit series preserves its nullity. At ordinary lists the uncentered square and its centered Schur complement have the same nullity.

**Proof.** The polynomial ring is free over $\mathbf F_p[Y]$ with basis $1,X,\ldots,X^{p-1}$. On that basis the trace kills the first $p-1$ entries and sends $X^{p-1}$ to $-1$. The image of $1-E$ consists exactly of polynomials with zero trace, by the distinct leading terms $-jX^{j-1}$ for $1\le j<p$. A primitive for a zero-trace polynomial may be taken of degree at most one higher by using this basis over the invariant ring. If $\deg f\le g-1$, then
$$
        \deg Df\le M+g-1=gp+h-1<(g+1)p-1 .
$$
The trace therefore has degree at most $g-1$ in $Y$. Because $Y$ has a simple zero at zero, vanishing through $X^{g-1}$ is equivalent to vanishing of the entire trace. This is the precise reason for choosing the full low square.

Consider $R=\mathbf F_p[X]/(Y^d)$ and let $\ell$ take the coefficient of $X^{pd-1}$ in the canonical representative. Put
$$
    \mathcal B(G,H)=\ell\left(G(X)\big(H(-X)-H(1-X)\big)\right).
$$
The coefficient functional is invariant under $X\mapsto c-X$ for $c=0,1$, since $pd-1$ is even and both substitutions preserve the ideal. Thus $\mathcal B$ is symmetric. The multiplication pairing given by $\ell$ is perfect, by testing a nonzero polynomial against the complementary monomial to its leading term. The radical of $\mathcal B$ is exactly
$$
                  I=\langle1,Y,\ldots,Y^{d-1}\rangle ,
$$
since it is the kernel of $1-E$ in the quotient, computed in the same free basis modulo $Y^d$. Hence $R/I$ is a nondegenerate symmetric space of dimension $pd-d=2M$. This last quotient is a vector-space quotient.

Let $P=X^d D$. Use two subspaces of $R/I$ given by
$$
      L=\operatorname{image}\{G:\deg G\le M+g\},\qquad
      U=\operatorname{image}(PR).
$$
Both have dimension $M$. The first space before projection contains exactly $g+1$ independent invariants because $M+g=gp+h$. In the second case $P\mid Y^d$, $\deg P=M+d$ and $PR\cap I=0$ by the order at zero. The space $L$ is isotropic since the difference lowers the degree by at least one, and $2(M+g)-1=pd-2$.

Write $v_b=\operatorname{ord}_{X=b}D$. For representatives $1,\ldots,p-1$ these multiplicities are nondecreasing and $v_b+v_{-b}=d$ by complementarity. At zero the multiplicity in $P$ is $d$. Thus $P(X)P(-X)$ and $P(X)P(1-X)$ are divisible by $Y^d$. For the second product use $v_b+v_{1-b}=v_b+d-v_{b-1}\ge d$ when $b\ge2$, and the zero of $P$ at the origin for $b=0,1$. This proves that $U$ is isotropic. Both spaces are consequently maximal isotropic.

There is a natural isomorphism
$$
                       L\cap U\simeq\ker Q_g.                           \tag{2}
$$
Represent an intersection class by a polynomial $G$ of degree at most $M+g$. Since $G$ differs from a multiple of $P$ by an invariant modulo $Y^d$, the polynomial $(1-E)G$ is divisible by $D$. Indeed $D$ divides both $P$ and $EP$ by the multiplicity inequalities, and $Y^d$ is invariant. Send $G$ to $(1-E)G/D$, of degree at most $g-1$ and zero weighted trace. This is well defined and injective on classes. Conversely choose a primitive $G$ of $D f$ of degree at most $M+g$. Subtract a polynomial in $Y$ of degree below $d$ to make $G$ vanish to order $d$ at zero. Going successively through $-1,-2,\ldots,-(p-1)$, the equation $G(X)-G(X+1)=D(X)f(X)$ and monotonicity give order at least $v_b$ at each $b\ne0$. This new representative is divisible by $P$, proving (2).

Start with all $s_j=1$. Through degrees below $g$ all nonzero shifts vanish because $D$ contains $(1-X^{p-1})^g$. The remaining output is multiplication by a unit, so $L\cap U=0$. Increase a single $s$ by one, $1\le s\le h$. This multiplies $P$ by $(1+X/s)/(1-X/s)$, moving one zero from $s$ to $-s$. Thus the old and new ideals meet in codimension one in each, by their polynomial least common multiple. This remains true in $R/I$ since the sum of the ideals still has order $d$ at zero and hence intersects $I$ trivially.

For clarity let $U,U'$ be these neighbors and $J=U\cap U'$. Then $J^\perp/J$ is a nondegenerate plane with exactly two isotropic lines, $U/J$ and $U'/J$. By $L=L^\perp$ and dimension counting, $L\cap J^\perp$ has dimension $\dim(L\cap J)+1$. Its image in that plane is one of the two lines. Hence $\dim(L\cap U)$ and $\dim(L\cap U')$ differ by exactly one. The claimed parity follows by increasing each pair the prescribed number of times.

The odd-order assumption is essential to this argument. In even order the same highest coefficient changes sign under reflection.
