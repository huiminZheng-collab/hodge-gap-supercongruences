# Integral projection with unbounded low nullity

We work at three in the setting of the [introduction](README.md). As in the preceding projection notes, remove every pair with residues $(0,1)$ and denote the remaining order by $h$.

Let $K_b$ be the leading square of size $b$ of the explicit matrix in [the interpolation calculation](bockstein.md), equation (4). It is independent of $P$. In particular $K_b$ is invertible for every $b=3^k$, by the independent proof in §1 below. The [nullity recurrence](nullity.md) also allows many other values of $b$.

**Theorem.** Suppose
$$
          b\ge2,\quad \det K_b\ne0,\qquad k=\lceil\log_3 b\rceil,\qquad
          P=3^t,\quad t\ge\max(3,2k),\quad h=2P+2b .                   \tag{1}
$$
Every filtered self-adjoint endomorphism commuting with the actual transfer and integral on the graded pieces is integral on the self-dual lattice. The low square before or after deletion has nullity exactly $b$. In particular the kernel dimension as well as the order can grow without bound. The argument uses no enumeration. The number of deleted pairs is unrestricted.

All these data are ordinary. Without deletions the sum of the first three coefficients is $1+(-1)^h$ modulo three. With deletions it is one. Examples are $2P+2b$ halves with any number of copies of $(1/4,3/4)$. Under the previous local geometric hypotheses, the all-layer estimate of the introduction follows for actual extreme factors. Use the projected-lattice theorem with exponent zero for dimension at least four, and the dimension-two theorem for $3<d-1$ otherwise.

## 1. The kernel and its first lifting obstruction

Throughout, the letters $X$ and $z$ denote scalar polynomial variables. Set
$$
 n=P-2b,\qquad g=P+b-1,\qquad Y=X^3-X,\qquad S f(X)=f(X+1),
 \quad T=S+S^{-1},\quad \Delta=S-S^{-1}.
$$
Denote by $U_0$ the $g$-by-$g$ low square after deletion, using the monomials as inputs. All retained residues are $-1$ modulo three. By [the kernel calculation](single-entry.md), §2,
$$
          \ker U_0=(X+1)^n\,\mathbf F_3[Y]_{<b}.                       \tag{2}
$$
The preceding projection notes, center.md §2, also give the nullity before deletion.

Lift the low square to the digit matrix $U^+$ modulo nine using the retained parameters, in the sense of [the second-digit lemma](second.md). If $f\in\ker U_0$, the class of $U^+\hat f/3$ in $\operatorname{coker} U_0$ is independent of the lift $\hat f$, and of the lift of the common unit prefactor. Call this linear map $\partial$.

The interpolation calculation shows that $\partial$ is an isomorphism precisely when $K_b$ is invertible in the range $P\ge3b$. This applies because any complementary pair of half residues has the same parameter polynomial as two actual halves modulo nine. We include a second, direct proof of the following important case. In particular the proof in the case of powers of three does not need the interpolation calculation or the nullity recurrence.

**Proposition.** For $b=3^k$, $k\ge1$, $P\ge 3b$, the map $\partial$ is an isomorphism.

First we record the equations for membership in the image. Multiply all output series by $(1-X^2)^b$ and truncate modulo $X^g$. Write a target as $r+X^P t_1$ with $\deg r<P$ and $\deg t_1<b-1$. If it comes from a polynomial $f_0$ of degree below $g$, let $R_0=(X+1)^{2b}f_0$. By (10) of the kernel calculation, the output in these coordinates is
$$
                 (1+S)R_0+X^P(S-1)R_0\bmod X^g.
$$
Write $(1+S)R_0=r+X^P w$, so $\deg w\le3b-2$. Since $(1+S)^{-1}=(1-S+S^2)/2$ and $(S-1)(1+S)^{-1}=\Delta$, the final rows and divisibility of $R_0$ by $(X+1)^{2b}$ give
$$
 \begin{aligned}
       t_1-\Delta r &\equiv(1+S+S^{-1})w \pmod{X^{b-1}},\\
          (T-1)r &\equiv-\Delta w\pmod{X^{2b}}.                       \tag{3}
 \end{aligned}
$$
For the second formula evaluate $2R_0$ at $X-1$ and use $(X\pm1)^P=X^P\pm1$. Write $w=A(Y)+XB(Y)+X^2 C(Y)$, with $\deg A,\deg B\le b-1$ and $\deg C\le b-2$. The two right sides are $-C(Y)$ and $B(Y)-X C(Y)$. Thus there must be polynomials $B,D$ of degrees at most $b-1,b-2$ such that
$$
   D(Y)\equiv t_1-\Delta r\pmod{X^{b-1}},\qquad
   (T-1)r-XD(Y)\equiv B(Y)\pmod{X^{2b}}.                               \tag{4}
$$

Now take $f=(X+1)^n R(Y)$ in (2), lifting by the same expression. After absorbing $(1-X^2)^b$ into the common prefactor we can take that prefactor to be $(1+X)^{2P+2b}$, since $(1-X^2)^P\equiv1\bmod(3,X^g)$. Each complementary pair of half residues has the same parameter polynomial as two actual halves modulo nine. The exponent $2P+2b$ is a multiple of three. Hence in the digit at one we may replace $X+1/2$ by $X-1$ in that power, and $X+2$ by $X-1$ in the power $n$. The digit at two vanishes here since the power of $X+3/2$ may be replaced by the same power of $X$. The output in these coordinates is therefore
$$
  (X+1)^{3P}R(Y)+(X-1)^{3P}R\big(Y+3(X^2+X)\big)\pmod{9,X^g}.
$$
Cubing the reductions $(X\pm1)^P\equiv X^P\pm1\bmod3$ is valid modulo nine. Terms of degree at least $2P$ are immaterial. After division by three we get
$$
          r=-(X^2+X)R'(Y),\qquad t_1=-R(Y)\bmod X^{b-1}.              \tag{5}
$$
Here $R'$ is the ordinary derivative in its argument. In particular $r$ has degree below $P$.

Suppose the class is zero. In (4) use $Z=Y$ as uniformizer and put
$$
       L(Z)=Z+Z^3+Z^9+\cdots,\qquad X=-L(Z),\qquad
       L(Z)\equiv l(Z)+Z^b\pmod{Z^{2b}},\quad \deg l=b/3 .
$$
From (5) we have $\Delta r=(1-X)R'$ and $(T-1)r=(1-X-X^2)R'$. Thus, writing $J=R'+D$, (4) reads
$$
       J\equiv -R-lR'\pmod{Z^{b-1}},\qquad
       R'+L J-L^2 R'\equiv B\pmod{Z^{2b}} .
$$
The coefficients in degrees $b+i$, $0\le i\le b-1$, give
$$
      0=[Z^i]\,(J+l R')+[Z^{b+i}]\,(l J-l^2 R').                         \tag{6}
$$
Here the sign of $l R'$ uses $-2=1$. Write $R_i=[Z^i]R$. For $0\le i\le b-2$ the first term is $-R_i$. The second term involves only $R_j$ with $j>i$, since $\deg J\le b-2$ and $J$ is the truncation specified above. In fact it is zero for $i\ge2b/3-1$. Thus all $R_i$ for $2b/3-1\le i\le b-2$ vanish. For $i=b-1$, (6) gives $[Z^{b-1}]lR'=0$. The contribution from $Z$ in $l$ is $(b-1)R_{b-1}$ and all other contributions come from the already vanishing range. This proves $R_{b-1}=0$. Descending through (6) gives $R=0$. Since the source and target dimensions of $\partial$ are equal, this proves the proposition.

## 2. What commutation does on the low columns

Assume a denominator exists and use the nonzero $Z$ and strictly upper triangular $N=C_* U^t Z U$ of the central reduction. Here $U$ is the full low-row matrix with $2g$ columns. The symbols $Z$ and $N$ now denote matrices. By (2), $UN=0$ implies $N_j=0$ for every column $0\le j\le n$. The [diagonal lemma](parity.md) gives $\tau_i=\theta_{i\bmod2}$ for $i<n$, since $P\ge9\cdot 3^k$ and $n\ge7\cdot 3^k$. Let $D_\theta$ denote this parity diagonal on all $g$ rows. Write $D_1$ for the matrix with diagonal $\tau_i$ and first superdiagonal $s_i=N_{i,i+1}$, with other entries zero.

By the [full low-row condition](second.md), for $j<g$ one has
$$
             D_1 U_j-\tau_j U_j-\frac{U^+\hat N_j}{3}
                         \ \in\operatorname{span}(U_i:i<j)            \tag{7}
$$
after reduction. Only the first $g$ input coordinates occur in $N_j$. For $j<2b$, where these columns vanish, change the input polynomials to $(z+1)^j$. Denote the resulting digit columns by $v_j$. This unitriangular change preserves the equation with the same diagonal and the span of preceding columns. The column $v_j$ has parity $j$ on *all* rows. In fact for every $0\le j<g$ it is the truncation of
$$
     (1-X^2)^{-b}\sum_{a\in\mathbf F_3}(X+a)^{2P+2b+j}.
$$
Consequently $(D_1-D_\theta)v_j$ lies in the span of preceding columns and vanishes on the first $n$ rows. Those rows are injective on the first $2b$ columns by the diagonal lemma, so
$$
                      (D_1-D_\theta)v_j=0\qquad(0\le j<2b).             \tag{8}
$$

Every row $n\le i<g$ occurs nontrivially among these columns. With $f$ of degree $<2b$ put
$$
 A_+(X)=\left(\frac{1+X}{1-X}\right)^b f(X+1),\qquad
 A_-(X)=\left(\frac{1-X}{1+X}\right)^b f(X-1).
$$
The associated column combination is
$$
            A_++A_-+X^P(A_--A_+)\pmod{X^g}.                          \tag{9}
$$
Choose $f$ so that the principal part of $A_+$ at one is $1/(1-X)$ and $A_-$ has no pole at $-1$. Such $f$ exists since these are separate prescriptions on its jets at $-1$ and $1$, of length $b$ each. In (9) the first two terms have coefficient one at every degree at least $2b$. At the origin $A_+$ vanishes to order at least $b$ and $A_-$ to order at least $b-1$ by the same two prescriptions. This proves the claim for $P\le i<g$ as well.

Adjacent rows are supported on opposite column parities. Equation (8) now gives $D_1=D_\theta$ on the remaining rows, including the last. Since $D_\theta$ preserves the span of all low columns by parity, (7) says that $\partial(N_j)=0$ for every $j<g$. Invertibility of $\partial$ forces
$$
                    N_j=0,\quad Z U_j=0\qquad(j<g),                  \tag{10}
$$
the second assertion following by full row rank of $U$.

## 3. The last block vanishes by carries

Let $K=\max(k,\lceil\log_3(t/2)\rceil)$ and $a=3^K$. Thus $a\ge b$, $2a\ge t$ and $t\ge2K$. The latter uses $3^{\lfloor t/2\rfloor}\ge t/2$. Also $P\ge9a$. Take the following $b$ row indices:
$$
                  i=b+2a+j,\qquad 0\le j<b .
$$
They are all below $n$. The coordinate vectors on these rows span a complement to $\operatorname{im}U_0$. To prove it, let $v$ be a linear combination of their monomials lying in $\operatorname{im} U_0$. In (3) take $r=(1-X^2)^b v$, $t_1=0$. Its degree is below $P$. Since both translates of $r$ vanish to order at least $b$ at zero, (4) forces $D=0$ and then $B=0$, using that $v$ vanishes to order at least $b$. Thus $(T-1)r=0\bmod X^{2b}$. For $v=X^{b+2a+j}$, dividing this last expression by $X^b(1-X^2)^b$ gives
$$
                     (X+1)^j+(X-1)^j\pmod{X^b}.
$$
Indeed $(X\pm1)^{2a}\equiv1\bmod X^b$ and the untranslated term drops out. These $b$ polynomials are triangular with nonzero diagonal, proving the claim by nullity $b$.

It suffices by (10) to prove that $Z$ vanishes on the selected square. Since $Z$ is alternating, consider distinct indices $i,i'$ corresponding to $j,j'$. Use the even-order equation (3) of [the single-entry calculation](single-entry.md) and the log kernel formula there. The quadratic term vanishes. Each off-diagonal multiplier $L_{k i}$ has valuation at least $i-k$ by (10), including for exterior indices. The same estimate holds on the diagonal. A term of either linear sum therefore has a factor of valuation at least $l=m+q+r_0$, where $m,q$ are the two nonnegative Laurent shifts and $r_0\ge0$ is the distance from the summation index to its column. The arguments of the logarithmic coefficient are
$$
             x=P-\delta_1+u,\qquad y=P-\delta_2+v,\qquad
      2a+1\le\delta_1,\delta_2\le 3a,\quad u,v\ge0,\quad u+v=l .
$$
If $l>t$ then $x+y\le2P+l<2\cdot3^l$, so the grouped denominator bound kills the term. Otherwise $P-3a\le x,y<P$. Odd sums give zero by support. For even sums put $Q=(x+y)/2$. The base-three additions of $x,y$ carry at every position from $K+1$ through $t-1$, since both digits are two there. Thus
$$
             v_3\binom{x+y}{x}\ge t-K-1\ge K-1
$$
by the factorial valuation formula. Because $j\ne j'$, $P-Q$ is strictly between zero and $3a$, giving $v_3(Q)\le K$. For $l=0,1$ we even have
$$
       P-Q=2a+1+(j+j'-l)/2,\qquad 1\le1+(j+j'-l)/2\le b-1,
$$
so $v_3(Q)\le K-1$. The integral-index identity (5) of the earlier logarithmic kernel note now gives $H(y,x)$ integral for $l=0,1$ and of valuation at least $-1$ for $2\le l\le t$. The weights kill every term with $l>0$. At $l=0$ the two diagonal terms combine to give the unshifted entry times $\tau_i-\tau_{i'}$ modulo three. This is zero since the even sum requires indices of the same parity. This proves the required vanishing. It contradicts $Z\ne0$ and proves (1).

## 4. Checks

The [arithmetic check](check_growing.py) forms the low square at actual halves modulo nine by expanding the first two digit weights directly. It compares the dimension missed after division by three with the Pascal matrix for every size through $P/3$ at $P=9,27,81$. It also checks the complementary rows and the end of the flag in the indicated small cases. The [table](check_growing.txt) includes a separate count of the carry inequalities on the off-diagonal for selected sizes through $t=10$. No check is required in the proof.
