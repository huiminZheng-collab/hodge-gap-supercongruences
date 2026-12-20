# A self-dual lattice and a test for integral splitting

Use the filtered setting at $+1$ of the descent theorem recalled in the introduction. Write $w=d-1$, $D=d-2$, $\delta=d/2$, $e=\lfloor d/2\rfloor$, $g=\lfloor(d-1)/2\rfloor$. The pure part has dimension $2g$. Output coordinates in the pure part are indexed by
$$
 I=\{0,\ldots,g-1\}\ \cup\ \{D-g+1,\ldots,D\}.
$$
This set is stable under $i\mapsto D-i$. Index always means the actual polynomial degree, including when one degree has been skipped. Let $C$ be the matrix in the [pairing proof](kernel.md) with $c_i=C_{i,D-i}=(-1)^i(i+1-\delta)$. A column $C_j$ means the full polynomial $[y^j]C(z,y)$. The form on $V$ has matrix $\Gamma=C[I,I]^{-1}$ in the coordinates of $I$.

## 1. Statement

Suppose $p$ is odd, $p\nmid m$, and $d\ge3$. There is no upper bound on $d$ in the splitting criterion.
We define $L^\natural$ by the basis of $V$ given by
$$
       b_i=z^i\quad(0\le i<g),\qquad
       b_i=C_{D-i}\quad (D-g<i\le D).
$$
The lattice is self-dual for $\Gamma$. With $B=p^w\Phi^{-1}$ the digit transfer on the polynomial quotient, put $B^\natural=[B|_V]_{(b_i)}$ and $D_p=\operatorname{diag}(p^i)_{i\in I}$. Then
$$
 D_*^{-1} B^\natural\ \text{ is integral},\qquad
 D_*=\operatorname{diag}(p^{\min(i,g)})_{i\in I}.                           \tag{1}
$$
If $d\le p(p-1)$ we moreover have $M=D_p^{-1} B^\natural$ integral. These statements require neither ordinarity nor any proposed motivic splitting. The extra bound in this range uses $i$ and makes no assertion of divisibility by $p^{i+1}$ on the upper half of the indices.

Here is an application. Put
$$
 a=\begin{cases}g-1&d\text{ odd},\\g-2&d\text{ even}.\end{cases}
$$
Over $\mathbf F_p$ define
$$
 D_0(Z)=\prod_{\alpha_j\in\alpha}\binom{Z+[\alpha_j-1]_p}{[\alpha_j-1]_p},
 \qquad \mathcal J(f)=\sum_{b\in\mathbf F_p}(D_0 f)(X+b).
$$
Assume that
$$
     \mathcal J:\ \mathbf F_p[z]_{\le a}\longrightarrow\mathbf F_p[X]
                 \quad\text{is injective}.                                \tag{2}
$$
A negative bound on the degree gives a zero source. Equivalently it suffices to check the rank on the first $g$ output coefficients. We prove the following conclusions.

* Every actual $B$-stable subspace of $V$ whose induced filtration degrees are symmetric about $w/2$ has an integral filtered orthogonal projector on $L^\natural$.
* Suppose such a subspace $A$ contains $1$, has dimension at least four and first positive Hodge degree $r$, and $F(p)$ is a unit. Then for all $N,s\ge1$,
$$
                  F(Np^s)-\gamma F(Np^{s-1})\in p^{rs}\mathbf Z_p.           \tag{3}
$$
  The choice of $r$ in this assertion is geometric. No first-layer or higher-layer check of the truncations is required. There is a stronger linear test in §5 when (2) fails.

This provides one sufficient condition across several gaps. The rank test need not be necessary. In particular we do not assume any unproved universal nonvanishing of a Hasse invariant.

## 2. Triangular coordinates at infinity

Let $L=\mathbf Z_p[z]_{\le D}$. The coordinate map retaining $I$ is an isomorphism from $V\cap L$ onto $\mathbf Z_p^I$, as explained in the pairing proof. In those coordinates the lattice basis has block matrix
$$
       E=\begin{pmatrix}1&H\\0&T\end{pmatrix},
$$
where the upper right block consists of the low coordinates of the reversed first $g$ columns of $C$, and $T$ is upper triangular with diagonal $c_i$ on the high indices. Writing $\eta=(-1)^{d-1}$ and $J$ for order reversal of $g$ entries,
$$
 C[I,I]=\begin{pmatrix}HJ&\eta JT^t\\TJ&0\end{pmatrix},\qquad
 C^\natural=E^{-1} C[I,I] E^{-t}
             =\begin{pmatrix}-HJ&\eta J\\J&0\end{pmatrix}.
$$
Indeed $\eta JH^t=HJ$. This proves unimodularity. The inverse form $(C^\natural)^{-1}$ is integral as well. The basis has leading degrees $I$, so the Hodge filtration remains the degree flag with the given steps. The diagonal coefficients of $C^\natural$ on $i+j=D$ are units, and $C^\natural_{ij}=0$ for $i+j>D$.

We need extra divisibility in the coordinates where $p\mid c_i$. Use the series $\Psi=z^{-\delta}(1+O(z^{-1}))$ and formal falling factorials $G_\nu$ of [the division argument](two-dimensional.md), §1. Thus $(1-E_1)G_\nu=-\nu G_{\nu-1}$, with $E_1$ translation by 1. Expand $\Psi h$ at infinity in that triangular basis and write
$$
            t_i(h)=[G_{i-\delta}]\,(\Psi h).
$$
On polynomials this is an integral upper triangular transform with diagonal one. The functional extends to the Tate algebra by summing the images of monomials, since each such image is integral. It vanishes on polynomials of degree below $i$. For $i\ge0$,
$$
        t_i(\mathcal D f)\in (i+1-\delta)\mathbf Z_p
                   \quad(f\in\mathbf Z_p\langle z\rangle),\qquad
        t_i(C_j)\in(i+1-\delta)\mathbf Z_p .                            \tag{4}
$$
Indeed on polynomial inputs $\Psi\mathcal D f=(1-E_1)(z^d\Psi f)$ and the indicated factor comes from taking the difference. Pass by continuity for $f$ in the Tate algebra. For the second claim use the identity
$$
 C(z,y)=(\mathcal D_z-\epsilon\mathcal D_y)\frac{-\epsilon}{z+y},
                         \qquad\epsilon=(-1)^d.
$$
Here $\mathcal D$ acts on everything following it. In the expansion at $z=\infty$ the term involving only $\mathcal D_y$ has degree at most $-1$ in $z$ before multiplication by $\Psi$. The other term gives (4) by the same difference calculation with a formal Laurent series. All calculations through a specified degree have only finitely many terms.

## 3. The integral matrix

Use $Uf=Bf+\mathcal D R_0 f$ for $f\in L$. We have
$$
              R_0 L\subseteq p^g\mathbf Z_p\langle z\rangle.             \tag{5}
$$
In fact reducing degree $w+n$ loses at most $\max_{0\le j\le n}v_p(d+2j)$ by the falling factorial argument. Since $d+2j\le dp^j$ this loss is at most $n+\lfloor\log_p d\rfloor\le n+w-g$. The last inequality follows from $d<3^{w-g+1}$ for $d\ge3$. The actual logarithmic bound ensures convergence. The original row has valuation at least $w+n$.

**All dimensions.** For $i\in I$ on the high side one has $v_p(c_i)\le i-g$. For $d=2g+1$ the relevant integer is $2(i-g)+1$, and for $d=2g+2$ it is $i-g$. Use $2k+1\le 3^k$ for $k\ge0$. Therefore $t_i(Uf)\in p^i\mathbf Z_p\subseteq p^g c_i\mathbf Z_p$ for every $f\in L$. Equations (4) and (5) give $t_i(Bf)\in p^g c_i\mathbf Z_p$. In descending order of the high indices, (4) and $t_i(b_i)=c_i$ show that all high coordinates of $Bf$ in the new basis are divisible by $p^g$ if $f\in L^\natural$. On low indices the monomial bounds for $U$ and (5) now give (1). The low rows after dividing by $p^i$ agree modulo $p$ with $q_i$ on the corresponding input polynomials. This is the only matrix estimate needed for §4.

**Stronger estimate when $d\le p(p-1)$.** Now $d+2j<p^{j+2}$ for $j\ge0$ by the bound on $d$ and induction. The loss above is at most $n+1$, so (5) holds with $D$ in place of $g$.

For a high index $i$ we claim that
$$
                        t_i(Uf)\in p^i c_i\mathbf Z_p\qquad(f\in L).      \tag{6}
$$
The usual row bound gives $p^i$, with normalized reduction equal to $q_i(f)=p^{-i}[z^i]Uf\bmod p$. If $c_i$ is not a unit, its valuation is one since $0<2i+2-d\le d-2<p^2$. Moreover $i\ge\delta-1+p/2$. By the [translation formula](kernel.md), §3, we can write
$$
  \mathcal H_f(X):=\sum_{j\ge0}q_j(f)X^j
      =(1-X^{p-1})^{-\delta}\sum_k a_k(X-X^p)^k,\qquad
  k\le(\delta-1)(p+1)/p
$$
for nonzero $a_k$. This bound is strictly smaller than $i$ because $(\delta-1)/p<p/2$. A contribution to degree $i$ requires $i=k+n(p-1)$ with $1\le n<p$, since $i\le d-2<p(p-1)$. Its coefficient apart from $a_k$ is
$$
                  \binom{\delta-1-k+n}{n}
                    =\binom{\delta-1-i+pn}{n}\equiv0\bmod p .
$$
This proves (6). Combining (4), (5), (6) gives $t_i(Bf)\in p^i c_i\mathbf Z_p$ on every high index. Recover the coordinates of $Bf$ for $f\in L^\natural$ by downward substitution. For high $i$ the leading coefficient is $c_i$ and contributions of higher basis vectors are multiples of $c_i$ by (4), with an additional factor $p^j$ for each already treated $j>i$. This gives the required coordinate in $p^i\mathbf Z_p$. At low indices use the original polynomial row bounds and (5), since higher coordinates already have greater divisibility. This proves (1) and also shows that the normalized low rows on low inputs are exactly $q_i$ modulo $p$.

The two ingredients in this argument have different roles. The extra factor from the difference primitive is necessary on the tail because $R_0$ need only have $D$ digits. On the main digit rows the binomial coefficient supplies this same factor whenever it is needed.

## 4. Why the projection becomes integral

For any subspace as in §1 let $P$ denote the orthogonal projection for the explicit form $(C^\natural)^{-1}$. We justify this choice. The form pairs basis indices trivially for $i+j<D$ and perfectly on the opposite diagonal. The pivot degrees of an adapted basis of the subspace are invariant under $i\mapsto D-i$, since their Hodge degrees are symmetric. Thus its restricted pairing matrix is nondegenerate by the same opposite diagonal argument. The projection preserves each initial degree segment. In fact, to project a vector of degree $\le i$, the equations of orthogonality against the pivot vectors of degrees $<D-i$ force successively the coefficients of all pivots $>i$ to be zero. In particular $P$ is upper triangular with diagonal entries 0 or 1. Also $PB=BP$ on the pure part, since $B$ is a similitude for this form.

Suppose $P$ is not integral in the basis of the lattice. Multiply by the smallest power $p^u$ clearing the denominators, and put $N=p^u P\bmod p$. Then $N$ is nonzero strictly upper triangular. In these coordinates
$$
      (D_*^{-1}B^\natural)(p^u P)=(D_*^{-1}p^uP D_*)(D_*^{-1}B^\natural).
$$
In every row $i<g$ the first factor on the right vanishes modulo $p$. Indeed an entry strictly above the diagonal gains at least one power of $p$ in these rows. Hence the image of $N$ is killed by all the low normalized rows. Self-adjointness implies that $Y=N\overline{C^\natural}$ satisfies $Y^t=\eta Y$, with $Y_{ij}=0$ for $i+j\ge D$. As $C^\natural$ is unimodular, $Y$ is nonzero and its columns are still in that kernel.

Take a nonzero column of $Y$ with largest possible index $j$. Every entry of the column has index $i\le j$ by symmetry up to sign, and $i+j<D$. For odd $d$, this puts the column in degrees $\le g-1$. For even $d$, the form is alternating and we have $i<j$. Since $I$ omits $g$ and $D=2g$, this puts the column in degrees $\le g-2$ (if $i=g-1$ then $j\ge g+1$). In either case we have a nonzero polynomial of degree at most $a$ killed by the low normalized rows.

For such polynomials $\mathcal J(f)$ has degree at most $g-1$ in $X^p-X$. Indeed its degree in $X$ is bounded by $(\delta-1)(p-1)+a<pg$. The unit prefactor does not affect vanishing through degree $g-1$, and $X^p-X$ has order one. The low normalized rows therefore detect exactly the kernel in (2). This gives the contradiction.

For an integral projector and $A$ as in §1, $P$ maps the basis vectors $b_i$ with $i<r$ into $\mathbf Z_p1$, since $r\le g-1$ by symmetry and the absence of the central Hodge degrees. Also $P L^\natural=L^\natural\cap A$. Applying $P$ to (1) on this intersection gives
$$
          B(L^\natural\cap A)\subseteq\mathbf Z_p1+p^r(L^\natural\cap A).
$$
The tail (5) is divisible by $p^r$. On the direct sum of this lattice and the integral Tate algebra use the block operator $(v,f)\mapsto(Bv,R_0v+p^d S f)$, with initial vector $(1,0)$ and evaluations $(v,f)\mapsto\mathcal L_N(v+\mathcal D f)$. These are integral and the evaluations of the iterates are $F(Np^s)$. Subtracting the actual evaluation at $N=1$ times the initial vector leaves an image divisible by $p^r$ in the kernel of that evaluation. Normalizing by the same evaluation on the ball of radius $p^{-r}$ around the initial vector gives unit denominators by ordinarity and contracts distances by $p^{-r}$. Thus consecutive normalized iterates differ by multiples of $p^{rs}$ at step $s$, and each normalizing ratio at that step differs from the limiting unit eigenvalue by a multiple of $p^{rs}$. Evaluating at $N$ and clearing the unit denominators proves (3).

## 5. The full normalized matrix and a stronger linear test

In this section alone suppose $d\le p(p-1)$, so $M=D_p^{-1}B^\natural$ is integral by §3. A bar means reduction modulo $p$. Set
$$
     J_0=p^D D_p^{-1}C^\natural D_p^{-1},\qquad
     R=C^\natural M^t J_0^{-1}.
$$
The matrix $J_0$ is integral and unimodular, since it reduces to the opposite diagonal of $C^\natural$. By the pairing identity,
$$
                M C^\natural M^t=p J_0,\qquad R=pM^{-1}.
$$
In particular the elementary divisors of $M$ consist of $g$ units and $g$ copies of $p$ up to units. Indeed $R$ is integral and $v_p\det M=g$ by taking determinants. This also proves that $\ker\overline M=\overline{C^\natural}\operatorname{im}(\overline M^t)$ has dimension $g$ and is totally isotropic for $(\overline{C^\natural})^{-1}$.

Here is a second sufficient test for the projector in §4, allowing one to use more of the matrix than (2). Let $S(Z)$ keep only the entries of a matrix $Z$ at $j=i+1$ and set all other entries to zero. The missing degree, when present, is still skipped. For a proposed symmetric pivot set of the stable subspace let $P_0$ be the diagonal matrix of its indicator. For $H=0$ and $H=P_0$ separately consider the finite-field equations
$$
\begin{split}
 N\ &\text{strictly upper triangular},\qquad
 N\overline{C^\natural}=\overline{C^\natural}N^t,\qquad \overline M N=0,\\
 N&=\overline R\,(H+S(N))\,\overline M .
\end{split}                                                            \tag{7}
$$
If neither system admits a nonzero $N$, the projection is integral. One can omit the preliminary rank test entirely here. For a further restriction one may require $N^2=0$, which already follows from the two displayed matrix equations involving $M$.

Indeed, for the minimal $u\ge1$ in the proof of §4 put $Z=p^u P$. Then
$$
                 Z=R\,(p^{-1}D_p^{-1} Z D_p)\,M .
$$
The middle factor is integral and reduces to $H+S(N)$, with $H=P_0$ if $u=1$ and $H=0$ otherwise. Strict upper triangularity modulo $p$ also gives $\overline M N=0$ by the full row scaling. This proves (7). The diagonal of $P$ used here is the indicator of the pivot set, by the degree filtration. All these tests are one-sided for recognizing the existence of a splitting. A solution of (7) alone does not construct a subspace.

For comparison, at $p=3,d=8$ one has $D=6$, outside this last range. As explained in [the trace calculation](trace.md), the normalized sixth row on the initial vector is nonzero in the monomial calculation for ordinary parameters although $3\mid c_6$. For example take eight half parameters, so $F(3)\equiv2\bmod3$ and the tail division has bound $p^w$ here. In fact $v_3(8+2n)\le n$ for $n\ge0$ by direct inspection at $n=0,1$ and $8+2n<3^{n+1}$ thereafter. In this case $b_6$ has top coefficient $c_6$ and the sixth coordinate of $B1$ in the new basis has valuation exactly five. Thus the full normalization (1) with $D_p$ in place of $D_*$ would be false without a range restriction. The weaker estimate used to prove the all-dimension criterion still holds.
