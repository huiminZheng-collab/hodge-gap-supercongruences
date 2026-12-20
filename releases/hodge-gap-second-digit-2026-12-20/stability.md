# Low determinants near repeated residue lists

We give an exact reduction for odd orders on either side of a repeated even list. The base matrix may be singular. More generally, with any fixed number of added or removed parameters, the large low determinant eventually equals a single fixed finite determinant. All identities below are over $\mathbf F_p$ for odd $p$.

## 1. Notation and main identity

For a multiset $\nu$ of residues write
$$
 D_\nu(X)=\prod_{v\in\nu}\binom{X+[v-1]_p}{[v-1]_p},
 \qquad
 \mathcal J_\nu(f)=\sum_{a\in\mathbf F_p}D_\nu(X+a)f(X+a).
$$
Here $[\,\cdot\,]_p$ denotes the least nonnegative representative. Write $\mathcal P_l$ for the polynomials of degree $<l$, with ascending monomial basis. Set
$$
 \Delta_l(\nu)=\det\big(\mathcal P_l\longrightarrow\mathcal P_l,\
                    f\longmapsto\mathcal J_\nu(f)\bmod X^l\big),
                   \qquad\Delta_0=1.
$$
This is the low determinant $\det U_l(\nu)$ in the preceding work. Its unit prefactor $(1-X^{p-1})^{-|\nu|/2}$ has lower triangular multiplication matrix with diagonal one and can be omitted. For an actual order $d$, the full low square has size $g=\lfloor(d-1)/2\rfloor$.

Let $P=p^t$ with $t\ge1$. The notation $P\beta$ repeats each entry of $\beta$ exactly $P$ times, so $D_{P\beta}=D_\beta^P$. Write $\theta$ for one copy of $1/2$. Let $\beta$ be complementary under $v\mapsto1-v$, of size $2b$ with $b\ge1$.

**Theorem.**
$$
\begin{aligned}
 \Delta_{bP}(P\beta+\theta)
   &=\Delta_b(\beta)^{P-1}\Delta_b(\beta+\theta),\\
 \Delta_{bP-1}(P\beta-\theta)
   &=\Delta_b(\beta)^{P-1}\Delta_{b-1}(\beta-\theta).
\end{aligned}                                                         \tag{1}
$$
In the second line assume $\theta$ occurs in $\beta$. The factor raised to $P-1$ is one if nonzero. When $\Delta_b(\beta)\ne0$, the nullities on the two sides, comparing the large matrix with the final small one, are equal.

The projection consequence uses the self-dual lattice at $+1$ of the previous notes. A nonzero full low determinant gives integral projection onto every actual stable factor with symmetric induced degrees. Indeed a nonintegral filtered self-adjoint commuting endomorphism with integral diagonal would give a nonzero strictly upper triangular matrix $N$ after clearing denominators and reducing. The low normalized rows annihilate $N$. Invertibility on the low space makes $N$ vanish on this space. Since the low space is its own orthogonal complement, self-adjointness then puts the entire image of $N$ in the low space, giving a contradiction.

The same test works after adjoining any number of residue pairs $(0,1)$. In fact adjoining a pair replaces $D_\nu$ by $(1-X^{p-1})D_\nu$. The new translation sum on $X f$ is $(X-X^p)\mathcal J_\nu(f)$, and the new constant digit sum is one. Thus the low determinant with its size increased by one is unchanged. These statements use residue data only, so the smaller lists need no separate geometric realization. The original geometric and ordinary assumptions are still required to deduce the all-layer congruence on the given factor.

## 2. Proof of (1)

Treat both signs together. Set $\sigma=0$ in the plus case and $\sigma=-1$ in the minus case. Write $\alpha=P\beta\pm\theta$, $\alpha_0=\beta\pm\theta$ and
$$
 (K,L)=
 \begin{cases}
  (D_\theta,1)&\text{plus},\\
  ((X-X^P)/D_\theta,\ X-X^P)&\text{minus}.
 \end{cases}
$$
The polynomial $D_\theta$ has distinct roots among the prime field elements. In particular $K\mid X-X^P$ in both cases. We have
$$
       D_\alpha L=D_\beta^P K,\qquad D_{\alpha_0}L=D_\beta K,
               \qquad L(X+a)=L(X)\quad(a\in\mathbf F_p).
$$
Let $M=\deg K$, $\lambda=\operatorname{lc}(K)$, $l=M+\sigma$. Then $1\le l<P$.

**An enlarged square.** For $R=P$ or $1$ put $g_R=bR+\sigma$. Use as input $G\in\mathcal P_{bR+l}$, and take as outputs
$$
 \left(
  \left([X^i]\sum_a D_\beta(X+a)^R G(X+a)\right)_{-\sigma\le i<bR},
                     \quad G\bmod K
 \right).                                                             \tag{2}
$$
The remainder has degree $<M$. Call this map $T_R$. In the input basis
$$
          K,\ XK,\ldots,X^{g_R-1}K,\qquad 1,X,\ldots,X^{M-1}
$$
the first $g_R$ columns have remainder zero. The other output on these columns is the desired translation sum multiplied by $L$. In the minus case dropping row zero leaves a unit lower triangular multiplication matrix because $L=X-X^P$. Therefore
$$
  \det T_R=(-1)^{Mg_R}\lambda^{-g_R}\Delta_{g_R}(R\beta\pm\theta).
                                                                         \tag{3}
$$
The factors outside $\Delta$ agree for $R=P$ and $R=1$ since $g_P-g_1=b(P-1)$. The nullity of $T_R$ equals that of the corresponding low square.

**The two variables.** For $R=P$ write $G(X)=H(X^P,X)$ uniquely with
$$
 H(Y,X)=\sum_{j=0}^{b-1}Y^j H_j(X)+Y^b H_b(X),
        \qquad H_j\in\mathcal P_P\ (j<b),\qquad H_b\in\mathcal P_l.
$$
Before deleting the constant when necessary, the first output in (2) is the coefficient array modulo $Y^b$ of
$$
     \mathscr T H=\sum_{a\in\mathbf F_p}D_\beta(Y+a)H(Y+a,X+a).
$$
Indeed $(X+a)^P=X^P+a$. No term develops an $X$-degree $\ge P$. In the remainder output one may use $H(X,X)$ since $K\mid X^P-X$.

Separate off the high $X$-degrees $l,\ldots,P-1$. Only the first $b$ blocks have such degrees. Translation in $X$ is triangular with diagonal one, so ordering by $X$-degree gives $P-l$ diagonal blocks equal to the matrix for $\Delta_b(\beta)$. None of these rows receives a contribution from lower $X$-degrees.

For the remaining part all $X$-degrees are $<l$. Evaluation at $Y=X$ maps the input onto $\mathcal P_{b+l}$ with kernel
$$
       (X-Y)\cdot\{H':\deg_Y H'<b,\ \deg_X H'<l-1\}.                   \tag{4}
$$
Indeed the monomials $1,Y,\ldots,Y^{b-1}$ and $Y^bX^i$ for $0\le i<l$ provide a section. On the first output use evaluation at $Y=X$ modulo $X^b$, omitting the constant when $\sigma=-1$. Its kernel is the same space as (4) with the products reduced modulo $Y^b$. Multiplication there is injective by the highest $X$-degree, and the dimensions agree. The remainder output is kept unchanged.

The operator $\mathscr T$ commutes with multiplication by $X-Y$, since both variables are translated by the same element. The remainder vanishes on (4). Thus the map on (4) contributes $\Delta_b(\beta)^{l-1}$ by the same triangular argument. The induced map on the quotient is exactly $T_1$ since evaluation commutes with the simultaneous translations.

For clarity about signs, the basis vectors of (4) replace $X^iY^j$ by $X^iY^j-X^{i-1}Y^{j+1}$ for $1\le i<l$, $j<b$. These are determinant-one basis changes on both sides, with $Y^b$ dropped on the output side. Move all positions $X^iY^j$ with $1\le i<P$, $j<b$ to the front in matching order on both sides, using the replacements at $i<l$. The only possible difference of permutation signs comes from the omitted constant passing $b(P-1)$ such positions. This number is even. In the complementary positions the input section and output quotient use the original ascending order of (2) for $R=1$. We conclude that
$$
                  \det T_P=\Delta_b(\beta)^{P-1}\det T_1.
$$
The two separated diagonal blocks are invertible if $\Delta_b(\beta)\ne0$, giving the nullity assertion as well. Equation (3) proves (1).

## 3. Consequences in orders $2P\pm1$

For $\beta$ a single complementary pair, $D_\beta$ has degree $p-1$, so $\Delta_1(\beta)=-\operatorname{lc}(D_\beta)\ne0$ by the prime field power sums. In the plus case the constant digit sum for $P\beta+\theta$ equals that of $\beta+\theta$. Consequently **every ordinary list of this form has integral projection**. In particular one may use any complete pair of rational parameters repeated $P$ times together with one half.

In the minus case with $\beta$ two halves we obtain
$$
                   \Delta_{P-1}\big((2P-1)\theta\big)=1.
$$
The undeleted all-half list here is nonordinary. Indeed the first digit sum reduces to $\sum_a D_\theta(a)=0$ since $D_\theta(a)^{2P-1}=D_\theta(a)$ in the prime field. The integral projection statement does not require ordinarity. Adding a residue pair $(0,1)$ makes the digit sum one, without changing the determinant. For example, at three use any positive number of copies of $(1/4,3/4)$ with these $2P-1$ halves.

For $2P+1$ halves and $p\equiv1\bmod4$ the determinant is always nonzero. In fact put $k=(p-1)/4$. The constant sum is
$$
      \sum_{a=0}^{2k}(-1)^a\binom{2k}a^3
                       =(-1)^k\frac{(3k)!}{(k!)^3}\ne0\bmod p .
$$
Here $D_\theta(a)=(-1)^a\binom{2k}a$ on the first $p$ digits. To verify the identity, take the constant term of $\prod_{i\ne j}(1-x_i/x_j)^{a_i}$ in three variables. It equals $(\sum a_i)!/\prod a_i!$ for nonnegative integer exponents. Indeed for positive exponents the identity $\sum_i\prod_{j\ne i}(1-x_i/x_j)^{-1}=1$ by interpolation at zero gives the multinomial recursion. A zero exponent deletes that variable upon taking the constant term. At $a_i=k$ expand the three opposite pairs by the binomial theorem along a directed three-cycle. The constant terms have the same index $a$ on each edge and give the displayed sum times $(-1)^k$. The factorials are units since $3k<p$. At $p\equiv3\bmod4$ the analogous constant sum vanishes by reversal.

## 4. Fixed additions and removals of any size

Let $\gamma$ be a fixed nonempty complementary list of length $c$. Put $M=\deg D_\gamma=c(p-1)/2$. Assume subtractions below are defined, with multiplicity. In either of the following two cases the determinant $\Delta_g$ of the indicated list is **independent of $P=p^t$** throughout the stated range.

| List | Size of the low square | Range |
| --- | --- | --- |
| $P\beta+\gamma$ | $g=bP+s$, $s=\lfloor(c-1)/2\rfloor$ | $P>M+s$ |
| $P\beta-\gamma$ | $g=bP-r$, $r=\lfloor c/2\rfloor+1$ | $P>M+r$ |

If $\Delta_b(\beta)=0$, the determinants in the table are zero throughout. Otherwise the nullities are independent of $P$ as well. In particular, a single nonzero test at the smallest power in the range proves integrality for the entire infinite family. One may apply the same result after adjoining arbitrarily many residue pairs $(0,1)$.

**Additions.** Set $l=M+s$. Enlarge the input as in (2) to $G\in\mathcal P_{bP+l}$, taking the first $g$ coefficients of $\sum_a D_\beta(X+a)^P G(X+a)$ and the remainder modulo $D_\gamma$. Its determinant differs from $\Delta_g(P\beta+\gamma)$ by the factor $(-1)^{Mg}\operatorname{lc}(D_\gamma)^{-g}$ as in (3). This factor is independent of $P$ since $P\equiv1\bmod p-1$ and $P$ is odd.

Use the same two variables with $H_b$ of degree $<l$. On the output take the first $b$ complete $Y$-blocks and the first $s$ coefficients of the next. Separating the high $X$-degrees $l,\ldots,P-1$ gives the factor $\Delta_b(\beta)^{P-l}$. The signs of the two permutations agree since the last $s$ coefficients and the remainder together have length $l$. The rest is a fixed square of size $(b+1)l$. In fact the transfer rows are obtained from $\mathscr T$ on $X$-degrees $<l$, and the remainder of $H(X^P,X)$ is fixed as well. At every root $a$ of $D_\gamma$ of multiplicity $n$, $X^P\equiv a\bmod (X-a)^n$ since $P> M\ge n$. This determines the remainder without $P$.

**Removals.** Set $l=M+r$. Use input coordinates
$$
      \frac{f(X)}{D_\gamma(X)}
       = H(X^P,X)+\sum_{j,k}\frac{c_{jk}}{(X+j)^k},
       \qquad f\in\mathcal P_g ,
$$
where $-j$ runs over the distinct roots of $D_\gamma$ and $k$ runs from one to the corresponding multiplicity. The polynomial part has degree $<bP-l$. Thus $H=\sum_{v=0}^{b-1}Y^v H_v(X)$ with $\deg H_v<P$ and $\deg H_{b-1}<P-l$. Order the polynomial coordinates as before, followed by the $M$ partial fraction coordinates in a fixed order. The determinant of this coordinate map to $f$ is
$$
      (-1)^{M(g-M)}\operatorname{lc}(D_\gamma)^{g-M}
                   \det\left(\frac{D_\gamma(X)}{(X+j)^k}\right)_{j,k}.
$$
The last matrix consists of the indicated columns in $\mathcal P_M$. They are a basis by uniqueness of partial fractions. The displayed scalar is independent of $P$.

Multiply by $D_\beta^P$ and sum over translates. The polynomial part again gives $\mathscr T H$. Each partial fraction column gives the polynomial in the two variables
$$
          \sum_a \frac{D_\beta(Y+a)}{Y+a+j}(X+a+j)^{P-k}.
$$
Indeed every root of $D_\gamma$ is a root of $D_\beta$ by the multiset condition. Substitution $Y=X^P$ thus gives exactly the required translates. On the output use the first $b$ blocks but omit the top $r$ coefficients of the last one.

Separate the $X$-degrees $0,\ldots,P-l-1$ in every block. They give the factor $\Delta_b(\beta)^{P-l}$, since those input degrees cannot affect higher ones. The row and column permutations have equal signs as all blocks before the last have the same size on both sides. The remaining matrix has size $(b-1)l+M$. Its entries are independent of $P$. Indeed the coefficient of $X^{P-1-u}$ in $(X+a)^{P-1-v}$ for $0\le v\le u<l$ is
$$
        \binom{P-1-v}{u-v}a^{u-v}=(-1)^{u-v}\binom uv a^{u-v}\bmod p .
$$
This follows by expanding $(1+T)^P/(1+T)^{v+1}$ up to degree $<P$. The same calculation applies to the partial fraction columns with $v=k-1$ and shift $a+j$.

In both cases $P-l$ is positive and constant modulo $p-1$, proving the determinant statements even when the base determinant vanishes. For a nonzero base determinant the separated block is invertible, proving stability of the nullity.

## 5. Examples and checks

All entries in the following three families are halves. In each case the determinant is the indicated constant for every $P=p^t$ in the range.

| $p$ | Order | Range | Full low determinant |
| ---: | --- | --- | ---: |
| 5 | $2P+3$ | $t\ge2$ | 1 |
| 5 | $2P-3$ | $t\ge2$ | 4 |
| 7 | $2P+3$ | $t\ge2$ | 4 |

At five the minus family is ordinary. On the first digits the half coefficient is $1,3,1,0,0$, so the sum at exponent $2P-3$ equals $1+3^3+1=4\bmod5$. The two plus families are nonordinary. Their sums equal those at exponent five, giving $1+3^5+1=0\bmod5$ and $1+4^5+3^5+6^5=0\bmod7$. One can restore ordinarity by adjoining residue pairs $(0,1)$. The integral projection conclusion itself uses no ordinarity test.

Run python -B stability.py with [the script](stability.py) and Python 3.10 or newer. The [output](stability.txt) checks (1) for every complementary base of sizes $2,4,6,8$ at the listed primes and exponents, including singular bases. It also evaluates both the smallest admissible power and the next power in nine examples of §4. The script forms the translation sums directly. For a factor of multiplicity $m$ it uses the base-$p$ expansion of $m$ to multiply by the Frobenius powers of that linear factor. The tests of (1) are optional. For each example above the first power in the table is the only finite calculation required by §4.
