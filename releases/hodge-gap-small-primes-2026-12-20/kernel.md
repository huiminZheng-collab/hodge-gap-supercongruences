# A polynomial pairing for the digit operator at one

This note works with any odd prime $p$ allowed in the special-fiber descent argument. It gives a pairing by an explicit polynomial identity, a finite-field test on low-degree vectors for the inverse transfer, and a precision bound for actual filtered factors in terms of a lattice index. The test can show a failure of strong divisibility on the displayed lattice. Such a failure, by itself, says nothing about failure of the Hodge-gap congruence.

## 1. Notation

Use $d\ge3$, $w=d-1$, $e=\lfloor d/2\rfloor$, $\delta=d/2$, $\epsilon=(-1)^d$. The upper multiset $\alpha$ is a union with multiplicities of complete primitive rational orbits in $(0,1)$, of common denominator prime to $p$. In particular $1-\alpha=\alpha$. The lower parameters are all 1. Set
$$
 Q(z)=\prod_{a\in\alpha}(z+a),\quad
 A_n=\prod_{a\in\alpha}\frac{(a)_n}{n!},\quad
 F(N)=\sum_{n<N} A_n,\quad
 \mathcal L_N h=\sum_{n<N}A_n h(n).
$$
Let $P=\mathbf Q_p[z]_{<w}$, $L=\mathbf Z_p[z]_{<w}$, and $\mathcal T^0=\mathbf Z_p\langle z\rangle$. The digit weights $\phi_b(X)\in\mathbf Z_p[[X]]$ satisfy
$$
 \phi_b(pn)=A_{pn+b}/A_n,\qquad
 \phi_b(X)=\phi_0(X)\prod_a\frac{(X+a)_b}{(1+X)_b}.
$$
We use the following notation for transfer and division.
$$
 Uh(z)=\sum_{b=0}^{p-1}\phi_b(pz)h(pz+b),\quad
 \mathcal D f(z)=z^df(z)-Q(z)f(z+1),\quad
 Uh=Bh+\mathcal D R_0h\quad(h\in P).
$$
Here $B=\Pi U|_P$ and $R_0=\Delta U|_P$ with $\Pi,\Delta$ given by the polynomial division in the descent argument. There $B=p^w\Phi^{-1}$, and $V$ is the pure subspace of $P$. For odd $d$ one has $V=P$. For even $d$ it is the kernel of the residue $\Lambda(h)=[z^{-1}]\Psi(z)h(z)$, where $\Psi=z^{-e}(1+O(z^{-1}))$ has integral coefficients and $(z+1)^d\Psi(z+1)=Q(z)\Psi(z)$. The pairing identity itself does not need ordinarity or the geometric comparison.

## 2. The kernel and its exact error term

Define
$$
 C(x,y)=\frac{y^d-\epsilon x^d}{x+y}
             -\frac{Q(y)-\epsilon Q(x)}{x+y+1}.
 \tag{1}
$$
The second denominator divides the numerator because $Q(-1-x)=\epsilon Q(x)$. The degree-$d-1$ parts cancel. We use the same letter for the coefficient matrix with $x$ indexing rows and $y$ columns, numbered from zero. Direct expansion gives
$$
 C^t=-\epsilon C,\quad C_{ij}=0\ (i+j>w-1),\quad
 c_i:=C_{i,w-1-i}=(-1)^i(i+1-\delta).
 \tag{2}
$$
For example expand the second fraction as
$\sum_{j\ge0}y^j\sum_{k\ge0} [z^{j+k+1}]Q(z)\,(-1)^k(x+1)^k$.

**Kernel identity.** Write $X=px$, $Y=py$ and define
$$
 G(x,y)=\frac{\phi_0(X)\phi_0(Y)-1}{X+Y}
      +\phi_0(Y)\sum_{b=1}^{p-1}\frac{\phi_b(X)}{X+Y+b}.
$$
This is an integral overconvergent series in $x,y$, with the coefficient of $x^i y^j$ in $p^{i+j}\mathbf Z_p$. We have
$$
 U_x U_y C=p^w C+p^d\left(\mathcal D_y G(x,y)
                              -\epsilon\mathcal D_xG(y,x)\right).
 \tag{3}
$$
Consequently
$$
                         B C B^t=p^w C,\qquad \Phi C=C B^t .
 \tag{4}
$$

**Proof.** First $\phi_0(X)\phi_0(-X)=1$. To see this use the coefficientwise product for $\phi_0$ with factors $1+X/j$ for $1\le j\le[a-1]_{p^l}$, $p\nmid j$, for every $a$. The product is normalized to have constant coefficient one. For a complementary pair the two upper limits sum to $p^l-1$. Reflecting indices in the second interval, the product at $X$ times that at $-X$ for this pair is congruent modulo $p^l$ to
$$
 \prod_{1\le j<p^l,\ p\nmid j}(1-X^2/j^2).
$$
It tends coefficientwise to one. In fact modulo a fixed $p^a$ the product for $l\ge a$ is the product at level $a$ to the power $p^{l-a}$, and in each positive degree the binomial expansion tends to zero. Doubling the entire multiset handles an unpaired half. The square of the series in question is then one and its constant coefficient is one. This proves the claim. Formal division by $X+Y$ in the first term of $G$ is therefore integral, and all the other denominators are units. Substituting $X=px,Y=py$ gives the coefficient bound.

For the terms carrying $y^d,Q(y)$ in (1), at a fixed digit $b$ in $x$ telescope in the digit of $y$. The cancellation uses
$$
 Q(Y+c)\phi_c(Y)=(Y+c+1)^d\phi_{c+1}(Y)\quad(0\le c<p-1),\qquad
 Q(Y+p-1)\phi_{p-1}(Y)=p^dQ(y)\phi_0(Y+p).
$$
These identities follow first on $y\in\mathbf Z_{\ge0}$ and then analytically. The endpoints give
$$
 p^d\phi_b(X)\left(
 \frac{y^d\phi_0(Y)}{X+Y+b}
 -\frac{Q(y)\phi_0(Y+p)}{X+Y+b+p}\right).
$$
For $b=0$ split off $1/(X+Y)$ from the kernel $\phi_0(X)\phi_0(Y)/(X+Y)$ before applying $\mathcal D_y$. Combine with the analogous $x$ terms multiplied by $-\epsilon$. The split terms give exactly $p^{d-1}C$, as claimed. The calculation is valid after clearing the finitely many denominators. The displayed result is analytic including on the formerly excluded hyperplanes.

Apply $\Pi_x\Pi_y$ to (3). The projections kill the two difference terms. For clarity, a monomial of degree $i\ge w$ loses at most
$$
 D_i=\sum_{k=0}^{i-w}v_p(d+2k)
 \ \le\ \lfloor\log_p(d+2(i-w))\rfloor+v_p((i-w)!)
 \tag{5}
$$
by the leading term $-(k+\delta)z^{k+w}$ in $\mathcal D z^k$, counting each power of $p$. This loss is at most $i/(p-1)+O(\log(i+2))$. The coefficient bound on $G$ works in both variables at once. Applying $\mathcal D$ before the projections costs at most a fixed additive amount in the coefficient bound. Thus polynomial approximation justifies the projection in either order, giving (4).

**Restriction to the pure part.** If $d$ is odd the matrix $C$ is invertible by (2). For even $d$, $\Lambda_y C=0$. Indeed at $y=\infty$ write
$$
 C=(\mathcal D_y-\epsilon\mathcal D_x)\frac1{x+y}.
$$
The first term is killed by the translation invariance of formal residue after multiplication by $\Psi(y)$, since
$\Psi\,\mathcal D f=(1-E)(y^d\Psi f)$ with $E f(y)=f(y+1)$. The second term is killed since $\Psi(y)/(x+y)$ has degree at most $-e-1$ in $y$. The transpose gives the same conclusion in $x$. Deleting row and column $e-1$ leaves an invertible matrix by (2), since $c_{e-1}$ was the only zero on the opposite diagonal. Hence the column space of $C$ is exactly $V$.

Index $V$ by $J=\{0,\ldots,w-1\}$ with $e-1$ omitted only for even $d$. Use the coordinates of these indices in $P$. They give an integral identification $L\cap V\simeq\mathbf Z_p^J$. In the even case the inverse lift sends $z^j$ to $z^j-\Lambda(z^j)z^{e-1}$ since $\Lambda(z^{e-1})=1$. This preserves the leading degree because the correction vanishes for $j<e-1$. Let $C_J=C[J,J]$. Then $C$ is the lift of $C_J$ in both coordinates. It follows from (4) that
$$
           \Gamma=C_J^{-1},\qquad B_V^t\Gamma B_V=p^w\Gamma,
 \tag{6}
$$
where $B_V$ denotes the matrix in these coordinates. Also $\Gamma_{ij}=0$ for $i+j<w-1$ and $\Gamma_{i,w-1-i}=1/c_{w-1-i}$. This is an explicit pairing in the polynomial model. No identification with a particular normalization of a geometric polarization is needed.

## 3. Low-degree vectors for inverse transfer

Define the normalized row operation
$$
 q_i(h)=p^{-i}[z^i]Uh(z)\bmod p,\quad
 D(X)=\prod_{a\in\alpha}\binom{X+[a-1]_p}{[a-1]_p},\quad T(X)=X^p-X.
$$
For $h\in L$ the translation formula from the descent argument gives
$$
 \sum_{i\ge0}q_i(h)X^i
 =(1-X^{p-1})^{-\delta}
          \sum_{b\in\mathbf F_p}D(X+b)h(X+b).
 \tag{7}
$$
Indeed the product for $\phi_0(X)$ reduces to $(1-X^{p-1})^{-\delta}D(X)$, since the complete unit blocks each contribute $1-X^{p-1}$ and their count at level $l$ is $\delta(p^{l-1}-1)$. The ratio defining $\phi_b/\phi_0$ translates $D$ by $b$. The sum in (7) is a polynomial in $T(X)$. In degrees below $p$ an invariant polynomial in $X$ is constant, and division by the monic invariant $T(X)$ proves the assertion by induction. Summing translates lowers degree by at least $p-1$ by the power sums over $\mathbf F_p$.

There is a more economical formula on the columns of $C$. Write
$$
 D(X)=\sum_{l=0}^{p-1} X^l H_l(T(X)),\qquad
 R(t,y)=\sum_{l=0}^{p-1}(-y)^lH_l(t),\qquad
 K(t,y)=\frac{Q(y)R(t,y+1)-y^dR(t,y)}{t+T(y)} .
$$
Here $K$ is a polynomial in both variables with
$$
 \deg_t K\le\left\lfloor\frac{\delta(p-1)}p\right\rfloor-1,\qquad
 \sum_{i\ge0}q_i(C(\cdot,y))X^i
       =(1-X^{p-1})^{-\delta} K(T(X),y).
 \tag{8}
$$
Indeed $D(Z+1)(Z+1)^d=D(Z)Q(Z)$ modulo $p$. Evaluating at $Z=-1-y$ yields divisibility in $K$. Also
$$
 \sum_b \frac{D(X+b)}{X+y+b}=-\frac{R(T(X),y)}{T(X)+T(y)}.
$$
To verify this, divide $(X+b)^l$ by $X+y+b$. The quotient has degree at most $p-2$ and sums to zero, and the sum of the reciprocals is the logarithmic derivative of $T(X+y)$. In (1) the two terms involving the $x$-numerators cancel upon translating by one, using the identity for $D$. The other two give (8).

For $i\ge w$ let $D_i$ be as in (5) and put
$$
 t_0=\max_{n\ge0}(D_{w+n}-n),\qquad b_0=w-t_0.
$$
We have
$$
 t_0\le \lfloor\log_p d\rfloor,\qquad
 R_0 L\subseteq p^{b_0}\mathcal T^0,\qquad
 Bh\equiv Uh\pmod {p^{b_0}\mathcal T^0}\quad(h\in L).
 \tag{9}
$$
For the first inequality use $d+2n\le d p^{\lceil n/2\rceil}$ and $v_p(n!)\le\lfloor n/2\rfloor$ in (5). The others follow by summing the divided rows and by integrality of $\mathcal D$. In particular every row $i$ of $B$ has valuation at least $\min(i,b_0)$.

If $p<d<2p$, or if $p\ge5$ and $d=2p+1$, then $t_0=0$. Indeed $D_w=0$ and $d+2n<p^{1+\lceil n/2\rceil}$ for $n\ge1$, except possibly $p=3$, $n=1,2$. The inequality holds for $n=1,2$ at $p\ge5$ and for $n=3,4$ at every odd $p$, and continues in steps of two. For $p=3$, $d=4,5$ give $D_{w+1}\le1$, $D_{w+2}\le2$. For $d=2p$ the same estimates give $t_0=1$ by $D_w=1$ and direct counting at $p=3,n=1,2$.

For $0\le j<\delta-1$ put $h_j=C e_{w-1-j}$, where $e_i$ denotes a coordinate column. This polynomial has degree $j$ by (2). Whenever $j\ge t_0$, (4) and (9) give the equivalence
$$
 \Phi h_j\in p^{w-j}L
   \quad\Longleftrightarrow\quad
 [X^{w-1-j}]\,(1-X^{p-1})^{-\delta}K(T(X),y)=0
                                  \quad\text{in }\mathbf F_p[y].
 \tag{10}
$$
In fact the row $i=w-1-j$ of $BC$ is the transpose of $\Phi h_j$ up to the sign $-\epsilon$. Only one digit beyond $p^i$ is required. The vectors $h_j$ need not be an integral basis when some $c_j$ is divisible by $p$.

## 4. A highest-row obstruction for every extreme factor

Assume henceforth that $F(p)$ is a unit and $A\subset V$ satisfies the hypotheses for an extreme factor in the descent theorem. Explicitly, $A$ is an actual $\Phi$-stable subspace containing $1$ with the induced Hodge filtration. Its degrees are symmetric in $[0,w]$ with both endpoints simple and first positive degree $r$. We use that $B$ on $A$ has the unique simple unit eigenvalue $\gamma$, and every other eigenvalue there has valuation at least $r$. These properties follow from weak admissibility and polarization in that theorem. The degrees on $V$ of the basis indexed by $J$ are $w-h(i)$ with $h(i)=i+\mathbf 1_{i\ge e}$. Coordinate projections always use the monomial coordinates, even for the pure subspace.

Let $I\subset J$ be the leading indices of a basis of $A$ adapted to the degree flag. Thus $I$ is invariant under $i\mapsto w-1-i$, since $h(i)+h(w-1-i)=w$ on $J$. By (6), in a basis with leading coefficients one the matrix of $\Gamma$ on $A$ has nonzero opposite diagonal and vanishes below the corresponding degree sum. Hence it is nondegenerate. Its perpendicular space $A'$ in $V$ is $B$-stable, has leading indices $J\setminus I$, and lies inside degree $\le w-2$. Indeed a vector of leading index $i\in I$ would pair nontrivially with the basis vector of $A$ of leading index $w-1-i$. The dimensions give equality of the complementary index sets. In particular the induced filtrations split. This proof uses just (6) and the given symmetry.

Let $\lambda$ be the left unit eigenfunctional of $B$ normalized by $\lambda(1)=1$. It is integral on $L$. A primitive integral eigenfunctional modulo $p$ is a left unit eigenvector for a matrix whose only nonzero row is the constant row, with first entry $F(p)\bmod p$ by (9). Consequently its value on $1$ is a unit. Also $\lambda$ kills $A'$ by uniqueness of the unit root.

For each $1\le j<\min(r,\delta-1)$ one has
$$
             h_j-\lambda(h_j)1\in A'.
$$
Indeed every pure polynomial of degree $\le j$ belongs to $\mathbf Q_p1+A'$ by the leading indices. Taking the coefficient of degree $w-1$ after applying $\Phi$ and using (4), for every $v\in A$ one obtains the stronger identity
$$
 \boxed{\quad c_0[z^{w-1-j}]Bv
               =\lambda(h_j)[z^{w-1}]Bv. \quad}
 \tag{11}
$$
For the assertion with $v=1$ use $h_0=c_01$. For general $v$ the same relation holds on all of $A$ even before applying $B$. In the pure coordinates $h_j=C_J e_{w-1-j}$ and $h_0=C_J e_{w-1}$, so orthogonality reads $v^t\Gamma(h_j-\lambda(h_j)1)=0$. Apply it to $Bv\in A$. In particular,
$$
 [z^{w-1-j}] B(L\cap A)
       \subseteq p^{\min(w-1,b_0)-v_p(c_0)}\mathbf Z_p .
 \tag{12}
$$
No integral projection to $A$ was assumed. In the even case with $r\ge e-1$ one can also use the index $j=e-1$ when desired. The column $C e_{w-1-j}$ then has degree less than $j$, and the same proof with the full matrix, using $C^t=-\epsilon C$, applies to that column.

## 5. Consequences in the range from $p+2$ to $2p+1$

Write $t=d-p-1$. The following conclusions hold in the setting of §4.

* If $d=p+2$ then $r=1$.
* If $p+3\le d<2p$ then $r\le t$. Throughout this range,
  $$
      (\delta-k)q_k(v)=0\quad(v\in L\cap A,\quad
                     \max(0,t+1-r)\le k\le t-1).
      \tag{13}
  $$
  The sharp congruences always hold at $d=p+3$ for $p\ge5$. For odd $d$ the factor $\delta-k$ in (13) can vanish at $k=(t+1)/2$. Section 6 treats a symmetry condition on the low indices including $r=t$, in particular $d=p+4,r=3$.
* If $d=2p$ then $r\ge2$ implies $\sum_{a\in\alpha}a(a-1)=0$ in $\mathbf F_p$.
* If $p\ge5$ and $d=2p+1$ then $r=1$.

Here the sharp congruences mean
$$
              F(Np^s)-\gamma F(Np^{s-1})\in p^{rs}\mathbf Z_p
                       \qquad(N,s\ge1).
 \tag{14}
$$
The assertion when $r=1$ is automatic from the usual normalized contraction for $U$, since its nonconstant rows are in $p\mathbf Z_p$. We give details of the higher-gap arguments.

**The band $p<d<2p$.** For $h\in L$, the polynomial in $T(X)$ in (7) has degree at most
$$
       \left\lfloor(\delta-1)(p+1)/p\right\rfloor < p
$$
since $\deg D=\delta(p-1)$ and $\deg h\le d-2$. As $T(X)^l=(-1)^l X^l(1-X^{p-1})^l$, one obtains
$$
 q_{p-1+k}(h)=(\delta-k)q_k(h)\qquad(1\le k<p-1).
 \tag{15}
$$
For $h=1$ the degree bound improves to $\lfloor(\delta-1)(p-1)/p\rfloor<p-1$, so (15) holds also at $k=0$ for that input.

At $d=p+2$, $w=p+1$ and $v_p(c_0)=1$. By (9) and (15),
$$
 v_p(B_{p-1,0})=p-1,\qquad v_p(B_{p,0})\ge p+1.
$$
Indeed $q_{p-1}(1)=\delta q_0(1)\ne0$, whereas $q_p(1)=(\delta-1)q_1(1)=0$. If $r\ge2$ the two sides of (11) at $j=1,v=1$ have incompatible valuations, proving the first assertion. This also applies at $p=3,d=5$.

Now $p+3\le d<2p$, so $c_0$ is a unit and $1\le t<\delta-1$. If $r>t$, (12) with $j=t$ would force $q_{p-1}(1)=0$, contrary to (15) and $p\nmid d$. Hence $r\le t$. For (13) use (12) with $j=t-k$, followed by (15). In this application $k\ge1$ by $r\le t$. If $d$ is even, then $t<\delta-1<p$ so $\delta-k$ is always a unit in the range in question. For $r=t$ all rows of indices $1,\ldots,r-1$ in (7) therefore vanish on $L\cap A$.

For the last step, the vanishing of one normalized row gives one extra digit. It does **not** in general give $r-i$ extra digits in row $i$. For $r=t=2$ this is sufficient. In that case (9) and $q_1(L\cap A)=0$ give
$$
       B(L\cap A)\subseteq \mathbf Z_p 1+p^2(L\cap A),\qquad
       R_0(L\cap A)\subseteq p^2\mathcal T^0 .
$$
The ordinary contraction in the descent argument proves (14). The case $d=p+3$ has $t=2$, so this finishes that endpoint. For larger $r=t$ we use a separate argument.

**The cases $d=2p,2p+1$.** Take $h=1$ in (7). For $d=2p$ the degree in $T(X)$ is at most $p-2$. Put $M=p(p-1)=\deg D$. In the polynomial $\sum_b D(X+b)$ the coefficient of $X^{p(p-2)}$ is $-[X^{M-1}]D$. Indeed powers of the translating digit contribute only at positive multiples of $p-1$, and $\binom{M-1}{p-1}=1\bmod p$. The leading coefficient of $D$ is a unit and its next coefficient is that unit times $\frac12\sum_a a(a-1)$ by the product formula. Thus $q_{p-2}(1)\ne0$ if this sum is nonzero. Then $q_{2p-3}(1)=2q_{p-2}(1)\ne0$ by the same expansion as (15). But $w-2=2p-3$, $b_0=w-1$ and $c_0$ is a unit, contradicting (12) at $j=1$ if $r\ge2$.

At $d=2p+1$ the degree bound is still $p-2$. Thus
$$
 q_{2p-2}(1)=\binom{\delta+1}2 q_0(1)=\tfrac38 q_0(1)\ne0
$$
for $p\ge5$. Again $c_0$ is a unit and (12) at $j=1$ gives a contradiction if $r\ge2$.

## 6. A symmetry condition on the low indices and the branch $d=p+4$

**Proposition.** Assume $p+3\le d<2p$ and let $t=d-p-1$. If $I\cap[0,t]$ is stable under $k\mapsto t-k$, then (14) holds. In particular this applies whenever $r=t$.

Here $I$ is the set of leading degrees in §4. Since $t<g=\lfloor(d-1)/2\rfloor$, $h(k)=k$ for $0\le k\le t$. By Hodge symmetry these low indices in $I$ are exactly the Hodge degrees of $A$ in $[0,t]$. The additional symmetry in the proposition is a condition on that short list, distinct from the given symmetry of the whole list about $w/2$. When $r=t$ the short list is $\{0,t\}$.

In particular for $d=p+4$ the gap is at most three by §5. Gap one is automatic, gap two is treated by the quotient determinant argument in [the companion proof](quotient.md), and this proposition covers gap three.

### 6.1. A simultaneous normalization of the upper rows

Let $D_*=w-1$, $g=\lfloor(d-1)/2\rfloor$, and use the self-dual lattice of [the lattice argument](lattice.md), §§1–3. The basis indexed by $J$ is $b_i=z^i$ for $i<g$, and $b_i=C e_{D_*-i}$ for $i>D_*-g$. Denote its matrix of transfer by $B^\natural$ and its form by $\Gamma^\natural$. In this basis the opposite diagonal entries of $\Gamma^\natural$ are units, with all entries at $i+j<D_*$ zero. For odd $d$ all opposite diagonal entries are one. We have
$$
    M=\operatorname{diag}(p^{-i})B^\natural\ \text{ integral},\qquad
    \rho_i(f)=(M f)_i\bmod p\quad(f\in L^\natural).
$$
Inputs in matrix expressions use coordinates in this basis. For $i<g$, $\rho_i(f)=q_i(f)$. For high indices with $p\nmid c_i$, the same downward substitution gives $\rho_i(f)=q_i(f)/c_i$, since higher coordinates have strictly higher valuations and (9) here has $b_0=w$.

For $f\in L^\natural$ the polynomial in $T(X)$ in (7) has degree $<g$. For even $d$ this claim needs a refinement of the estimate for arbitrary $h\in L$. The low monomials have degree at most $g-1$, so the bound follows by summing translates. For each of the other basis vectors it follows from (8). In detail the low bound is
$$
           (\delta-1)(p-1)+g-1<gp
$$
for odd $d$, while for even $d$ it equals $gp-1$. The bound in (8) is at most $g-1$ in both cases. In particular there is no contribution of degree $g$ from the polynomial in $T$ even when that degree occurs on the ambient monomial lattice.

Put $n=p-1$, so $D_*=n+t$, $t<g$ and $g\le n$. It follows that
$$
 \rho_i=0\quad(i\text{ high},\ i<n),\qquad
 \rho_{n+k}=(-1)^{k+1}\rho_k\quad(0\le k\le t)
 \tag{16}
$$
whenever the corresponding $c_i$ is a unit. Indeed $D_*<2n$, and the normalized raw correction in row $n+k$ is $(\delta-k)q_k$. The coefficient $c_{n+k}$ reduces to $(-1)^k(k-\delta)$. All high $c_i$ are units for even $d$. For odd $d$, write $t=2m+1$. The only exceptional high index is $i_*=n+m+1=p+m$.

To recover this row, use
$$
       M^t\Gamma' M=p\Gamma^\natural,\qquad
       \Gamma'=p^{-D_*}\operatorname{diag}(p^i)\,
                         \Gamma^\natural\,\operatorname{diag}(p^i).
$$
This is (6) in the new basis. The matrix $\Gamma'$ is integral and reduces to the opposite diagonal alone. Thus for odd $d$ one has the polynomial identity $\sum_{k=0}^t\rho_k(f)\rho_{D_*-k}(f)=0$ in the input coordinates over $\mathbf F_p$. We used the vanishing for high indices below $n$, and $2$ is a unit. Inserting (16) at all known indices gives
$$
            \rho_m(f)\big(\rho_{i_*}(f)-(-1)^{m+2}\rho_{m+1}(f)\big)=0 .
$$
Indeed the fully substituted sum cancels in pairs since $t$ is odd. If $\rho_m$ is nonzero, this proves (16) in the missing row as well.

**Nonvanishing in odd dimension.** We give an elementary argument for every $m$ here. When $d=p+4$ there is also a short check. In that case $m=1$ and $z^p-z\in L^\natural$, since all leading coefficients of the basis through degree $p$ are units. By (7), $\rho_1(z^p-z)=-q_0(1)\ne0$.

In general $d=p+2m+2<2p$ and $0\le m<p-1$. Every integral polynomial of degree $<p+m=i_*$ belongs to $L^\natural$, by triangularity and the leading coefficients. Over $\mathbf F_p$ put
$$
                  W(X)=\frac{D(X)}{(X^p-X)^{m+1}} .
$$
For any polynomial $f$, the sum of the finite residues of $W f\,dX$ is $(-1)^{m+1}q_m(f)$. Indeed at $X=b+u$ the denominator becomes $(-u)^{m+1}(1-u^{p-1})^{m+1}$. Since $m<p-1$, the residual coefficient is $(-1)^{m+1}[u^m]\,(Df)(b+u)$, and (7) gives the assertion. The sum is also the coefficient of $X^{-1}$ in $W f$ at infinity.

If $\rho_m$ vanished, applying this to $f=X^j$ for $0\le j<p+m$ would give
$$
        W(X)=Z(X)+O(X^{-p-m-1}),\qquad Z\in\mathbf F_p[X].
$$
All zeros and poles of $W$ over the affine line lie in $\mathbf F_p$. Hence $R=T W'/W$ is a polynomial of degree at most $p-1$. The polynomial $T Z'-R Z$ has negative degree at infinity by the displayed estimate, so vanishes. Consequently $Z/W\in\mathbf F_p(X^p)$, as follows by differentiating in the basis $1,X,\ldots,X^{p-1}$ over $\mathbf F_p(X^p)$.

For $b\ne0$, the two orders of $D$ at $b,-b$ sum to $d$. For each complementary pair the two interval lengths in the factors of $D$ add to $p-1$, and a half parameter contributes one to this sum of orders. Thus the two orders of $W$ sum to $p$. Each order is at most $d-m-1=p+m+1<2p$, and $0$ is a pole. A finite pole of $Z/W$ must come from a zero of $W$ of order at least $p$, since the pole order of a rational function in $X^p$ is divisible by $p$. There is at most one such pole per opposite pair, of order at most $p$. The denominator of $Z/W$ therefore has degree at most $p(p-1)/2$. But $\deg W=p(p-1)/2-m-1$, so $1-Z/W$ vanishes at infinity to order at least $p(p+1)/2$. This forces $Z=W$, contrary to the pole at zero. Thus $\rho_m$ is nonzero, which completes (16).

### 6.2. A determinant calculation at the gap

Let $H=\operatorname{diag}(p^{h(i)})$ in the indices of $J$, and $E_{ij}$ the elementary matrices. By (16),
$$
 R=p^n\sum_{k=0}^t(-1)^{k+1}E_{n+k,k},\qquad
 B^\natural=(1+R) H M_1,\qquad
 M_1\in\mathrm{GL}_{2g}(\mathbf Z_p).
 \tag{17}
$$
Indeed $R^2=0$, and $(1-R)B^\natural$ has the requisite row divisibilities. The determinant valuation is $\sum_{i\in J}h(i)$ by (6) and the symmetry of $J$. This proves invertibility after normalization.

Let $Z$ have as columns a lattice basis of $A^\natural=A\cap L^\natural$. Its maximal minors are integral with at least one unit, by saturation. Let $a=\dim A$. The leading indices $I$ of §4 are unchanged by the triangular basis change. Combining the two symmetries, for $0\le k\le t$ one has
$$
              k\in I\quad\Longleftrightarrow\quad
              t-k\in I\quad\Longleftrightarrow\quad n+k\in I .
$$
In particular $t\in I$. We can suppose $2\le r\le t$, as the gap-one conclusion is automatic. Set $h(S)=\sum_{i\in S}h(i)$ for an index set. The minimum valuation of the $a$-row minors of
$$
                 H^{-1}(1-R)Z
$$
is exactly $-h(I)$. Indeed this matrix is $M_1 Z (B|_A)^{-1}$ with the restricted action expressed in the columns of $Z$. Unimodularity preserves primitivity and $v_p\det(B|_A)=h(I)$ by weak admissibility for $\Phi$ and $B=p^w\Phi^{-1}$.

Expand each minor. A nonzero term starts from a minor $Z_S$ and moves a subset $W$ of indices $k\in S\cap[0,t]$ to $n+k\notin S$, multiplying by $p^n$ per move up to a sign. After row scaling its valuation is
$$
                  v_p(\det Z_S)-h(S)-|W|,
$$
since $h(n+k)-h(k)=n+1$. We claim
$$
                         h(I)-h(S)\ \ge\ |W|.                   \tag{18}
$$
Every nonzero minor has $S$ componentwise at most $I$ in increasing order, by the degree flag. Thus for $1\le j\le D_*$ the integers
$$
       u_j=\#\{s\in S:s<j\}-\#\{i\in I:i<j\}
$$
are nonnegative. Extend $h(i)=i+\mathbf1_{i\ge e}$ across any omitted index. The left side of (18) equals $\sum_{j=1}^{D_*}(h(j)-h(j-1))u_j$. For $k\in W\setminus I$, $k\in S$ and $k\notin I$, so $u_{k+1}\ge1$. For $k\in W\cap I$, $n+k\in I$ and $n+k\notin S$, so $u_{n+k}\ge1$. The former indices are $\le t$ since $t\in I$, and the latter are $\ge n>t$. These indices are all distinct. This proves (18).

Some expanded term must attain $-h(I)$. Thus for such a term $\det Z_S$ is a unit and (18) is an equality. Necessarily $0\in S$, since $1\in A$. Furthermore every other index of $S$ is at least $r-1$. Indeed if $1\le l\le r-2$ belongs to $S$, then $u_j\ge1$ throughout $l+1\le j\le r$, since $I$ has no index in $[1,r-1]$. Equality forces $j-1\in W$ for every such $j$, so both $l$ and $l+1$ are in $S$. This gives $u_{l+2}\ge2$, contradicting equality.

Suppose now $r-1\in S$. Then $u_r\ge1$ forces $r-1\in W$. Set $j_0=n+r-1$. We have $j_0\notin S$ by the move and $j_0\notin I$ by the two symmetries. Moreover $u_{j_0}=0$, since $j_0$ is neither a low index $k+1$ with $k\in W\setminus I$ nor a high index $n+k$ with $k\in W\cap I$. Equality in (18) leaves no other positive $u_j$.

Thus the number of indices of $S$ below $j_0$ equals the dimension of the subspace of $A$ with degree less than $j_0$. Projection to those indices is injective on this subspace because all other selected coordinates are above $j_0$ and $Z_S$ is invertible. Consequently coordinate $j_0$ on $A$ depends only on the selected coordinates above $j_0$. Its coefficients in this expression are integral, since $Z_S$ is unimodular. On $B A^\natural$ each of these higher coordinates has valuation at least $j_0+1$. Hence $\rho_{j_0}=0$ on inputs from $A^\natural$, and (16) gives $\rho_{r-1}=0$ there as well.

The coordinates in $S$ are integral coordinates for $A^\natural$ since their minor is a unit. On $B A^\natural$ all of them except index zero are divisible by $p^r$, using this last vanishing if $r-1\in S$ and the normalized row bound of the lattice argument. Consequently
$$
               B A^\natural\subseteq\mathbf Z_p1+p^r A^\natural .
$$
The tail is in $p^w\mathcal T^0$ by (9). The integral contraction of the descent argument with initial vector $1$ and evaluations $\mathcal L_N$ proves (14), as required.

## 7. A lattice index controlling every layer

Return to an arbitrary odd $p$ and the setting of §4, with $\dim A=a\ge4$. Use the monomial coordinates of §§1–5. Write $Z$ for a matrix whose columns form a basis of $L_A=L\cap A$ beginning with $1$. Define
$$
 \Delta_A=\min_S v_p(\det Z_S),\qquad
      |S|=a,\quad 0\in S,\quad S\setminus\{0\}\subseteq[r,w-1].
$$
This index is finite. Indeed $I$ is an eligible set, since $r\le g-1$ by Hodge symmetry and the missing middle degrees. Also
$$
 2v_p(\det Z_I)=v_p\det(\Gamma|_{L_A})+\sum_{i\in I}v_p(c_i).
$$
This follows in an adapted lattice basis by multiplying the opposite diagonal entries in (6). An adapted basis exists by saturation of intersections with the degree flag. In particular the right side records the total valuation of the pivot determinant twice, even when the form on the monomial lattice has denominators.

Let $m_0$ count the upper parameters divisible by $p$, and put
$$
 b=b_0,\qquad H_i'=\sum_{j=0}^{i-1}\min(j,b-r),\qquad
             L_0=\max(0,\Delta_A-m_0).
$$
Here $b\ge g>r$ by (9) and $\lfloor\log_p d\rfloor\le w-g$. At every layer and for every $N$ the error in (14) has valuation at least $rs-L_0$. For a fixed $N$, the sharp congruences for all layers are equivalent to their restriction to $s\ge1$ with $H_s'<L_0$. In particular $\Delta_A\le m_0$ suffices, and if $\Delta_A=m_0+1$ the first layer suffices.

**Proof.** Use the restricted block
$$
 \widehat U_A(v,f)=(Bv,R_0v+p^d S_0 f),\qquad S_0 f(z)=\phi_0(pz)f(pz)
$$
on $L_A\oplus\mathcal T^0$ and the map $J_0(v,f)=v+\mathcal Df$. Then $U J_0=J_0\widehat U_A$. Write $\mathscr A_A=\det(1-T\widehat U_A)$ and, for an integral functional $L'$ on $\mathcal T^0$, put
$$
 E_i(L')=[T^i]\mathscr A_A\, L'(1-TU)^{-1}1 .
$$
These are cofactors of the restricted block with the first row replaced by $L'J_0$. Each term contains $i$ output rows other than the initial row, along with this integral row. We have
$$
                   v_p E_i(L')\ge ir+H_i'-\Delta_A\qquad(i\ge1).
 \tag{19}
$$
To prove this, choose $S$ attaining the minimum for $\Delta_A$ in the definition above. For output in $A$, recover the coordinates in the basis $Z$ using $Z_S^{-1}$. Outside the first row this inverse has zero first column. All its minors have valuation at least $-\Delta_A$ by the complementary-minor formula. Thus when recovering several rows at once, the loss is paid just once by Cauchy–Binet. The output rows in the original coordinates indexed by $j\in S\setminus\{0\}$ are divisible by $p^{\min(j,b)}$ by (9). The tail rows have valuation at least $b$. The sum of any $i$ such weights, with no repeated original row, is at least $ir+H_i'$. This proves (19) first for the finite minors and then for the convergent cofactor, since the tail rows tend uniformly to zero.

For $M=\lceil N/p\rceil$ the functional
$L'=(\mathcal L_M U-\mathcal L_N)/p^{m_0}$ is integral. Indeed the omitted digits in the final block are all positive, so their rising factorials supply the $m_0$ factors. The elementary resolvent identity now gives
$$
 E_i(\mathcal L_N)=E_{i+1}(\mathcal L_M)-F(M)[T^{i+1}]\mathscr A_A
                                         -p^{m_0}E_i(L').
$$
The middle term has valuation at least $ir$ by the slope bound outside the unit root. Since $H_i'$ tends to infinity, downward induction from (19), simultaneously in $N$, gives
$$
       v_p E_i(\mathcal L_N)\ge ir-\max(0,L_0-H_i')\qquad(i\ge1).
$$
Finally $\mathscr A_A/(1-\gamma T)$ is an integral formal unit after $T\mapsto T/p^r$. Division gives the claimed loss for the error series. If the normalized errors are integral through the last index with $H_s'<L_0$, multiplying by this same formal unit gives the required integrality of the normalized numerator through that index. Higher coefficients already satisfy it. This proves the equivalence.

## 8. Arithmetic checks

Run [kernel.py](kernel.py) with Python 3.10 or newer, using python -B kernel.py. The [log](kernel.txt) has 25 examples at $p=3,5,7,11,13$, including nine in the band $p+3\le d<2p$. Each integer in an orbit tuple contributes all reduced fractions in $(0,1)$ of that denominator. The program checks (1)–(2) by rational polynomial evaluation, (4) modulo $p^{w+4}$, the full row formula (8) through index $w-1$, and the projected-row comparison in (10). In the band it also solves in the triangular lattice basis and checks (16) and invertibility in (17). The field low_defects records the $j$ with $\Phi h_j\notin p^{w-j}L$. These defects on the specified vectors do not imply failed truncation congruences.

For precision, interpolate on $N=2(w+12)$ integral nodes from the exact ratios $A_{pk+b}/A_k$, retaining $v_p((N-1)!)$ guard digits for Newton interpolation. Since the rows of $U$ have valuation at least the row index, reduction modulo the monic node polynomial introduces an error in $p^N$ in each retained row. In (5) the loss at index $i$ is at most $\lfloor i/2\rfloor+\lfloor\log_p(2i)\rfloor$. The test $p^{N/2-w-4}>2N$ therefore suffices for the retained and the omitted rows, since $x/2-\log_p(2x)$ increases for $x\ge N$. The triangular basis change in the band can lose at most one digit, as at most one high diagonal coefficient is divisible by $p$, to order one. This leaves enough precision to divide rows by $p^i$ and test two further digits. The computations check normalizations and signs and do not establish an extreme factor by themselves.

The separate flags check enumerates the symmetric low pivot sets and compatible minor indices in §6.2 for all pairs $p=5,7$ in the band and for $p=11,d=16,18,19$. It uses the largest possible set of moves from a given minor, since reducing that set strictly decreases the right side of (18). There are 34 pivot sets, including 18 with $r<t$, and 47,984 minor index sets. Of the 408 equality cases, 136 use the index $r-1$. These counts are combinatorial and make no claim that the corresponding subspaces occur geometrically.
