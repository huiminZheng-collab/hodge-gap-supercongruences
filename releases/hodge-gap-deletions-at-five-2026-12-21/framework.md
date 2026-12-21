# Local hypotheses and the two-column test

This note uses the local comparison at the singular parameter. The geometric comparison is an input. Here is a short specification of what is used, including the output multiplier in the digit calculations.

## 1. Geometric input

For a complete primitive orbit $O_m$ put $A_m(n)=\prod_{\alpha\in O_m}((\alpha)_n/n!)$ and write $A(n)$ for the product over the list. The argument is $+1$ and the lower entries are all one. The number of upper entries, with multiplicity, is $d\ge5$. For each auxiliary prime $p$ actually used, assume $p$ is odd, does not divide any denominator and has the following realization. Use $G=\lfloor(d-1)/2\rfloor$.

* On the polynomial space of degree below $d-1$ over $\mathbf Q_p$ there is the finite transfer $B=\Pi U=p^{d-1}\Phi^{-1}$ of [the descent comparison, §2](../hodge-gap-descent-at-one-2026-12-20/descent.md). On integral polynomial inputs $B-U$ has coefficients of valuation at least $G$ by the division estimate below.
* The pure part is stable and contains $1,T,\ldots,T^{G-1}$. Assume the opposite degree flag, pairing and an actual stable polarized extreme summand containing both endpoints, with its projection $P$ on the pure part. It commutes with $B$, preserves the degree flag and has diagonal indicators of the Hodge grades there. In particular $P1=1$ and if the first positive grade $r$ satisfies $r\ge2$, then $P(T)$ is constant.
* Comparisons at different primes are required for the same Hodge grades. The arguments using one commuting projector are stated in the linear realization above. Scalar extension with that projector is harmless. No inference of a common realization from unrelated local splittings, or of a common grade from only one embedding, is made.

These assumptions specify which part of the geometric input is being used. All subsequent projections are induced on quotients with a proved integral matrix. No integral splitting of the entire pure lattice is assumed.

**Remainder estimate.** Here are the details needed for the first assumption. Write $Q(z)=\prod(z+\alpha)$ and $\mathcal D f=z^d f-Q(z)f(z+1)$. Its leading term on $z^i$ is $-(i+d/2)z^{d-1+i}$. Thus projecting a term of degree $d-1+j$ by downward elimination loses at most $\sum_{i=0}^j v_p(d+2i)$ digits. Counting multiples of each prime power gives the upper bound $(j+1)/(p-1)+\log_p(d+2j)$. The raw row of $U$ is already divisible by $p^{d-1+j}$. Since $d+2j\le d\,3^{j/3}$ and $\log_3 d\le d/2-1$ for $d\ge5$, the remaining order is at least
$$
       d-3/2-\log_3 d+j/6\ \ge G.
$$
The same bound applies to the difference before and after projection, including discarded terms. For $p=5$ one has $d+2j\le d\,5^{j/2}$, giving the stronger bound $d-5/4-\log_5 d+j/4$. For $d=2a\ge6$ this is at least $a$. The bounds grow with $j$, justifying the infinite tail.

## 2. The digit formula including the output unit

With $\phi_b(pn)=A(pn+b)/A(n)$, the transfer is
$$
 U f(T)=\sum_{b=0}^{p-1}\phi_b(pT) f(pT+b),\qquad
             \phi_b(X)\in\mathbf Z_p[[X]] .
$$
Thus output row $i$ costs at least $i$ digits. In the residue field let $r_\alpha=[\alpha-1]_p$ be the least nonnegative representative and
$$
 D_\alpha(X)=\prod_{i=1}^{r_\alpha}(1+X/i),\qquad
 D_{p,m}=\prod_{\alpha\in O_m}D_\alpha,\qquad D=\prod_{\alpha\in\mathcal A}D_\alpha.
$$
The full normalized reduction is
$$
 H_{ij}=[X^i](1-X^{p-1})^{-d/2}
                          \sum_{b=0}^{p-1} D(X+b)(X+b)^j.          \tag{1}
$$
For the derivation, use the digit-zero unit products of [the geometric calculation](../hodge-gap-descent-at-one-2026-12-20/geometry.md). For an individual parameter the unit product runs up to $[\alpha-1]_{p^L}$, skipping multiples of $p$. Each complete block of $p$ integers gives $1-X^{p-1}$ on reduction. The remaining block gives $D_\alpha$. The sum of the complete block counts tends in $\mathbf Z_p$ to
$$
     p^{-1}\sum_\alpha(\alpha-1-r_\alpha)=-d/2,
$$
since the involution $\alpha\leftrightarrow1-\alpha$ gives $\sum\alpha=d/2$ and $\sum r_\alpha=d(p-1)/2$. This limit works coefficient by coefficient by Frobenius. For a general digit the additional factor $(X+\alpha)_b/(1+X)_b$ turns $D_\alpha(X)$ into $D_\alpha(X+b)$ by cancellation. The denominator is a unit at zero. This also works when the numerator has zero constant. These observations prove (1). The common output unit can be omitted for the determinant of a leading square. It is included when testing entries in rows $i\ge p-1$.

## 3. Why a leading square is enough

Suppose the first $k$ rows and columns in (1) form an invertible block $H_k$, with $2\le k\le G$. Put $R=\operatorname{diag}(p^i)_{0\le i<k}$. The contraction (1) of [the ordinary proof](empty.md), equally valid without ordinarity, gives a quotient $\pi=(I,H')$, $\pi B=S\pi$, $S=RD'$ and $\overline{D'}=H_k$. Indeed $R^{-1}B_{11}$ is a unit matrix in the sense of being invertible over $\mathbf Z_p$, the scaled top rows are integral, and the tail rows are in $p^k$. These give the contraction ratio $p^{-1}$.

The kernel consists of vectors whose iterates under $B$ have norm $O(p^{-kj})$ after $j$ steps. In one direction use the induced tail matrix. In the other use $\|S^{-1}\|\le p^{k-1}$ and $\pi v=S^{-j}\pi B^j v$. The projection on the pure part preserves this decay. Since the first $k$ monomials belong to the pure part and map to the standard basis, the projection induces an upper triangular projector $E$ commuting with $S$, with the original initial indicators $\chi_i$ on the diagonal.

It is integral. Otherwise clear denominators minimally in $D'E=R^{-1}ERD'$. On reduction the left side is nonzero while the right side vanishes, since the diagonal was integral and strictly upper entries gain powers of $p$. This proves
$$
                   H_k\bar E=\operatorname{diag}(\chi_i)H_k.
$$
If $r\ge2$ then $\chi_0=1,\chi_1=0$, $\bar E(1)=1$, $\bar E(T)=\lambda$. The first two columns give
$$
            (1-\chi_i)H_{i0}=0,\qquad\chi_i H_{i1}=\lambda H_{i0}.
$$
In particular $H_{10}=0$, $H_{00}=0$ implies $H_{01}=0$, and all defined ratios $H_{i1}/H_{i0}$ agree. The leading square and every witness are required to fit the flag of the actual list. The use of a smaller representative to evaluate entries does not require a geometric comparison for that representative.
