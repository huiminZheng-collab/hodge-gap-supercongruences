# Testing low slopes without constructing the factor

Work under the [local geometric hypotheses](../hodge-gap-ternary-reflection-2026-12-20/README.md) §1 at an odd prime, with the normalization of [shared-line.md](shared-line.md). In particular $g=\lfloor(d-1)/2\rfloor$, $e=\lfloor d/2\rfloor$ and $T=cUJ$ on $Z=z\mathbf Z_p\langle z\rangle$. Put $D_{ij}=p^{-i}[z^i]Tz^j$ for $i,j\ge1$. Its reduction is the Schur complement of $q_{00}$ in the normalized digit matrix. Write $m_n$ for the determinant of that matrix on indices $0,\ldots,n$ modulo $p$. Let $Y_0=1$, $Y_s=(U-\gamma)U^{s-1}1$. Thus $cY_s=T^{s-1}v_*$ for $s\ge1$.

## Left eigenvectors

Suppose the geometric gap satisfies $r\ge R$, $R\le g$, and an eigenvalue $\xi$ of $B|_A$ has slope $0<\sigma<e-1$. In a finite extension containing $\xi$ there is a sequence $b=(b_i)_{i\ge1}$ such that
$$
 \inf_i v_p(b_i)=0,\qquad v_p(b_i)\ge i-\sigma,\qquad
 b_i=0\ (1\le i<R),\qquad
 \sum_{i\ge1} b_iD_{ij}=\xi p^{-j} b_j\quad(j\ge1).             \tag{1}
$$
For odd $d$ the upper restriction on $\sigma$ is unnecessary.

Indeed take a nonzero left eigenvector on $A$ and extend it by zero on $W=A^\perp$ in $V$. It extends to a left eigenvector on $H$ since $H/V$ is either zero or a line of different slope. This is just an upper triangular block equation with invertible scalar difference. It vanishes on the unit eigenline, so it is nonzero on $\ker\lambda\cap H$. Compose with $\Psi=\Pi UJ$. After extending scalars to $\mathbf Q_p$, its image on the centered polynomials contains $B(\ker\lambda\cap H)=\ker\lambda\cap H$. The resulting bounded functional $\eta$ is nonzero and satisfies $\eta T=\xi\eta$. It kills $z,\ldots,z^{R-1}$ by [the opposite flag calculation](shared-line.md). Scaling $b_i=p^i\eta(z^i)$ to have minimum valuation zero gives the equation in (1). The minimum exists by boundedness. Integrality of $D$ gives the lower bound on each $v_p(b_i)$ from that equation.

In particular, for $n=\lfloor\sigma\rfloor$ the rows $R,\ldots,n$ on columns $1,\ldots,\lceil\sigma\rceil-1$ of $\bar D$ must be dependent. If $n<R$ no such slope exists. Reduction is in the residue field of the finite extension, so the test requires no integrality of the slope. Full rank over $\mathbf F_p$ suffices. It is enough to check columns $1,\ldots,n-1$ for an entire half-open interval $[n,n+1)$.

## From slope exclusion to coefficient orders

Let $q$ be an integer with $1\le q\le d$ and suppose $A$ has no positive slopes strictly below $q$. Write
$$
 C(t)=\frac{\det(1-tU)}{1-\gamma t}=\det(1-tT),\quad
 H_i=i(i+1)/2,\qquad
 \ell_q=\max_{i\ge0}\{qi-v_p([t^i]C)\}.
$$
Here $T$ is conjugate via $J$ to $U$ on $\ker\lambda$, and $C$ includes the tail. Then
$$
 \operatorname{ord}Y_s\ge qs-\binom q2+\ell_q
 \quad(s\ge1),\qquad
 \operatorname{ord}Y_s+v_p([t^i]C)\ge q(s+i)-\binom q2 .       \tag{2}
$$
This follows from the [cofactor calculation](../hodge-gap-all-orders-at-three-2026-12-21/ternary-theorem.md) §2 for all coefficient outputs. At the indicated radius $I(t/p^q)$ is integral with constant term one, and all positive slopes below $q$ occur on $H/A$. Hence the Gauss order of $P_{H/A}(t/p^q)$ is exactly $-\ell_q$. Entire division followed by formal inversion gives (2).

If $m_n\ne0$, the row bounds give the first $n+1$ slopes $0,1,\ldots,n$ **only if the intervening minors are also units**. What always follows is that the first $n$ positive slopes have sum $H_n$ and the next positive slope is at least $n+1$. Indeed the determinant coefficient at size $n+1$ has valuation exactly $H_n$, a vertex forced by the strict triangular lower bounds on the other coefficients. Thus, if $A$ has no positive slope at most $n$ and $n+1\le d$, (2) at $q=n+1$ gives
$$
 \operatorname{ord}Y_s\ge(n+1)s,\qquad
        p^{-i}[z^i]U1\equiv0\bmod p^{n+1-i}\quad(1\le i\le n).
$$
For this use it suffices that $n<e-1$ when the left eigenvector argument is required. The half-open interval after $n$ is harmless since the next slope is at least $n+1$. In particular the failure of a single one of these divisibilities forces a positive slope of $A$ at most $n$.
