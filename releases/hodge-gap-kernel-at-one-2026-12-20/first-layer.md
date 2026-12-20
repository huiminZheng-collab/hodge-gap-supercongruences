# Only one layer can be needed when the row normalization is integral

## 1. The result

Use the [common reductions theorem](collision.md), including its lattice $L=L^\natural$, indices $I$, $T=\operatorname{diag}(p^i)$ and the assumption
$$
                       M=T^{-1}B\ \text{integral}.                        \tag{1}
$$
This holds in particular for $d\le p(p-1)$ by the earlier small-prime notes. Use the local geometric hypotheses in the [introduction](README.md), $p$ odd, $F(p)$ a unit. Suppose the extreme factor $A$ has dimension at least four, so $1\le r\le g-1$. Define
$$
           E_{N,s}=F(Np^s)-\gamma F(Np^{s-1}).
$$

**Theorem.** Under these assumptions the following hold.

1. For every $N,s\ge1$ one has $E_{N,s}\in p^{rs-1}\mathbf Z_p$.
2. For each fixed $N\ge1$, precision $rs$ for all $s\ge1$ is equivalent to precision $r$ at $s=1$ alone.
3. If some upper parameter is divisible by $p$, or if $\mathcal J$ is injective on polynomials of degree at most $r-1$, then the sharp congruence holds for all $N,s\ge1$ without testing any layers. Here $\mathcal J$ is the translation map of [the common reductions note](collision.md).
4. More explicitly, the function
$$
                 f(z)=p^{1-r}\big(U1(z)-\gamma\big)\bmod p
$$
is a polynomial of degree $<r$ in $\ker\mathcal J$. Write $q=\min_{a\in\alpha}[-a]_p$. Simultaneous sharp precision is equivalent to $f(b)=0$ for $0\le b\le q$, and it suffices to test the first layer for $1\le N\le\min(q+1,r)$. If failure occurs, $f$ is nonzero.

For $r=2$, a failure requires $q_{10}\ne0$ and $\mathcal J(z)=c\mathcal J(1)$, with $c=q_{01}/q_{00}$ in the three-row notation. In fact $f=q_{10}(z-c)$, and when $A_1$ is a unit the all-multiplier assertion is equivalent to $q_{10}=0$. This eliminates the possible obstruction appearing for the first time at layer two. The theorem does not infer an extreme subspace from the two preliminary minors.

## 2. Row weights on the factor

The case $r=1$ follows directly from the usual ordinary contraction, and $f=0$. Assume $r\ge2$. Use the adapted basis $v_i$, $i\in I_A$, of $L_A=L\cap A$ in the common reductions note, starting with $v_0=1$. Write $\epsilon_i=[i\in E_A]$ for a nonunit leading coefficient. The smallest positive pivot is $r$. By (4)–(5) and (8) there,
$$
          v'_i=p^{i-\epsilon_i}T^{-1}v_i
$$
form an integral basis of $L\cap T^{-1}A$. For $x\in L_A$, $Mx\in L\cap T^{-1}A$. Hence
$$
                   Bx=\sum_{i\in I_A}p^{i-\epsilon_i} m_i(x)v_i           \tag{2}
$$
with integral linear functionals $m_i$. In particular all rows except zero are in $p^{r-1}$. If $x\bmod p$ belongs to $R=\bar A\cap\bar W$, then every $m_i(x)$ is divisible by $p$. Indeed $R\subseteq\ker\bar M$ and the lattice in the rescaled subspace is saturated.

Let $\lambda$ be the normalized integral left unit eigenfunctional on $L$ with $\lambda(1)=1$. It vanishes on $W=A^\perp$. On polynomials of degree $<r$ the orthogonal projection to $A$ is exactly $h\mapsto\lambda(h)1$ by the degree flag. Subtract $\lambda(v_i)1$ from the basis vectors of positive index, retaining the notation $v_i$. This does not alter the pivot valuations or the rescaled lattice basis. In (2) the constant coordinate is now $\gamma\lambda(x)$.

If $r\in E_A$ then $\bar v_r$ is a polynomial of degree $<r$ in $R$. Indeed reduce by deleting the leading term, a multiple of $p$. The remaining polynomial has $\lambda$-value zero modulo $p$, so it lifts to an integral vector in $W$ by the preceding projection formula. The same conclusion holds for $\bar v_{r+1}$ if both $r,r+1\in E_A$. To see the extra drop in degree, the leading indices of $\bar A$ in the common reductions note, (7), are
$$
                     (I_A\setminus E_A)\ \cup\ (D-E_W).
$$
They exclude $r$ when $r\in E_A$, because $D-r\in I_A$. Thus $\bar v_{r+1}$, already of degree at most $r$, must have degree $<r$. All coordinates below $r$ correspond to the actual monomials. Here and below a missing index contributes no row.

## 3. Cofactors and the second layer

Work on $L_A\oplus\mathcal T^0$ with $\mathcal T^0=\mathbf Z_p\langle z\rangle$ and the operator
$$
    \widehat U_A=
       \begin{pmatrix}B|_A&0\\R_0|_A&p^dS\end{pmatrix},
       \qquad J(v,h)=v+\mathcal D h,\qquad UJ=J\widehat U_A .
$$
These definitions are those of the earlier descent theorem. All tail rows are divisible by $p^g$ by the small-prime lattice estimate and $g\ge r+1$. Let
$$
 \mathscr A=\det(1-t\widehat U_A),\qquad
 \mathscr B_N=\mathscr A\sum_{s\ge0}F(Np^s)t^s,\qquad
 \mathscr C=\mathscr A/(1-\gamma t).
$$
Each positive coefficient $[t^k]\mathscr B_N$ is a signed sum of determinants with the integral evaluation row $\mathcal L_N J$ and $k$ noninitial output rows. The columns consist of the initial vector and the same $k$ other indices. This is the cofactor identity with row zero replaced by evaluation, first in finite sections and then by convergence of the tail. Here $\mathcal L_N h=\sum_{j<N} A_j h(j)$.

By (2), the available row valuations in increasing order are bounded below by $r-1,r,r+1,r+1,\ldots$. Thus the coefficient for $k=1$ has valuation at least $r-1$ and every coefficient for $k\ge3$ has valuation at least $kr$. For $k=2$ the only possible shortage is the row pair $r,r+1$ with both indices in $E_A$. Divide those two rows by $p^{r-1},p^r$, respectively. In columns $v_r,v_{r+1}$ both rows now vanish modulo $p$ by §2. The determinant with the evaluation row and column zero therefore vanishes modulo $p$. This proves
$$
         [t^k]\mathscr B_N\in p^{kr}\mathbf Z_p\qquad(k\ge2).            \tag{3}
$$

The nonunit slopes on $A$ are at least $r$ by the geometric assumptions and the descent theorem. The tail slopes are at least $d$. Therefore $\mathscr C(t/p^r)$ is integral with constant term 1. In the identity
$$
       \mathscr C(t)\left(F(N)+\sum_{s\ge1}E_{N,s}t^s\right)
                      =\mathscr B_N(t)
$$
only the degree-one coefficient on the right can be nonintegral after scaling, and that by at most one digit. This proves assertions 1 and 2. More precisely for $s\ge1$ one has
$$
 p^{1-rs} E_{N,s}\equiv
     (p^{1-r}E_{N,1})\,[t^{s-1}]\mathscr C(t/p^r)^{-1}\pmod p .
$$

## 4. Identifying the error polynomial

Equation (2) for $x=1$ and the tail bound show that $f$ is either zero or a scalar multiple of $\bar v_r$ with $r\in E_A$. Hence $f$ belongs to the common reduction $R$ and has degree $<r$. By (2) of the common reductions theorem all low normalized rows annihilate it. This implies $\mathcal J(f)=0$ by the degree estimate there, using $(d/2-1)(p-1)+r-1<pg$. Thus $q_0(f)=\sum_{b<p}A_b f(b)=0\bmod p$ as well.

Since $p^{1-r}E_{N,1}\equiv\mathcal L_N f\bmod p$, simultaneous vanishing at the first layer is equivalent, by successive differences and $A_{pu+b}\equiv A_u A_b\bmod p$, to vanishing on $0,\ldots,q$. Exactly these first digits have nonzero weights $A_b\bmod p$. If $q=0$ the vanishing follows from $q_0(f)=0$. If $q+1\ge r$, vanishing at the first $r$ digits forces the whole polynomial to be zero. This proves 3 and 4. For gap two the coefficient of $z$ in $f$ is $q_{10}$ by definition, and $q_0(f)=0$ gives its constant coefficient. This proves the final assertions.
