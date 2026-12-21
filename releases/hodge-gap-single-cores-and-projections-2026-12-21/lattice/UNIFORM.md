# A singular family at every prime at least thirteen

This is a construction inside the [local hypotheses](../../hodge-gap-deletions-at-five-2026-12-21/framework.md) at a single odd prime $p\ge13$. We use the stable-image argument and notation of [the singular calculation](SINGULAR.md) §§1–2 with $13$ replaced by $p$. The hypergeometric argument is $+1$, lower entries are all one. The use of an actual polarized stable extreme summand and the stated comparison is essential.

**Theorem.** For each $p\ge13$ one can choose positive base counts $C_m$ divisible by $p-1$, for all denominators $2\le m<p$. For arbitrary nonnegative integers $u_m$, set
$$
                 c_m=C_m+p(p-1)u_m
$$
and use $c_m$ copies of $O_m$ with no other orbits. The lists are ordinary. Their initial normalized digit squares of sizes 2, 3 and 4 are all singular modulo $p$. Yet outside one affine hyperplane on $u\bmod p$ any actual extreme summand must have $r=1$. The hyperplane is explicit and its complement occupies a proportion $(p-1)/p$ of these lifts.

There is also a variant with higher-order necessary conditions, described in §4. This theorem does not assume regularity of the prime. It does not classify arbitrary orbit counts.

## 1. Five independent rows

Use the list $\mathcal B_m$ of all $j/m$ for $1\le j<m$, so $\mathcal B_m=\sum_{b\mid m,\ b>1} O_b$. This is an integral triangular change of generators. For an arbitrary list write $f(X)=\phi_0(X)$, $g(X)=\phi_1(X)$ as in the [digit formula](../../hodge-gap-deletions-at-five-2026-12-21/framework.md). In the first three positive degrees modulo $p$, the factor $(1-X^{p-1})^{-d/2}$ has no effect. Define $q_p(m)=(m^{p-1}-1)/p$ and
$$
        K=\frac1p\sum_{i=1}^{p-1}i^{-2}\pmod p,\qquad
        G_b(m)=m^b\sum_{j=1}^{m-1}j^{-b}-(m-1),\quad b=1,2,3 .
$$
All evaluations here are exact in the indicated local rings. The five rows on columns $\mathcal B_m$ are
$$
        L(m)=-m q_p(m),\qquad T(m)=m^3-m,\qquad G_1(m),G_2(m),G_3(m).
$$
They add on lists. Through degree three over the residue field their meaning is
$$
 \log f(X)=L X-\frac{K T}{6}X^3,\qquad
 \log\frac{g(X)}{g(0)f(X)}=G_1 X-\frac{G_2}2 X^2+\frac{G_3}3 X^3 .
                                                               \tag{1}
$$
The log denotes its truncation on series of constant one. The second formula follows by direct expansion of $(X+j/m)/(1+X)$ for each parameter. The quadratic coefficient on the left of the first formula vanishes by pairing complementary parameters, since $\sum_{i=1}^{p-1}i^{-2}=0\bmod p$.

Here is an elementary verification of the two remaining coefficients. The residues of $j/m$ as $j=1,\ldots,m-1$ are exactly $\lceil hp/m\rceil$ for $h=1,\ldots,m-1$, since $m\lceil hp/m\rceil-hp$ runs through those $j$. The digit-zero formula gives, for $b=1,3$,
$$
 b[X^b]\log f
  =\sum_{h=1}^{m-1}\sum_{i\le\lfloor hp/m\rfloor}i^{-b}
  \equiv-\sum_{i=1}^{p-1}\lfloor mi/p\rfloor\,i^{-b}\pmod p .
$$
Indeed the multiplicity of $i$ in the double sum is $m-1-\lfloor mi/p\rfloor$, and the full power sum is zero modulo $p$. Put $r_i=mi-p\lfloor mi/p\rfloor$. These $r_i$ permute $1,\ldots,p-1$. Comparing their product with $(p-1)!$ modulo $p^2$ gives $\sum\lfloor mi/p\rfloor/i=m q_p(m)\bmod p$. Comparing the sums of their inverse squares modulo $p^2$ gives $\sum\lfloor mi/p\rfloor/i^3=K(m^3-m)/2\bmod p$. This proves (1).

To prove independence, take columns
$$
             \mathcal B_{mn}-m\mathcal B_n-n\mathcal B_m .
$$
The first row vanishes by the product rule for Fermat quotients. For the other four rows take $(m,n)=(2,2),(2,3),(2,4)$ followed by $(3,3)$ or $(2,5)$. The two rational determinants in absolute value are
$$
      \frac{985392315727}{1210104000000},\qquad
      \frac{13613259472793}{7351381800000}.
$$
The numerators are coprime and denominators have no prime greater than ten. Thus these columns span the four remaining coordinates over every indicated prime. The missing row is nonzero at $m=p-1$ since $q_p(p-1)\equiv1\bmod p$. This proves rank five.

## 2. Choosing the list and the surviving graph

Choose any $s\in\mathbf F_p$ and impose
$$
                 (L,T,G_1,G_2,G_3)=(2,s,-4,8,-40).              \tag{2}
$$
By §1 this is possible in the orbit counts modulo $p$. Choose positive representatives divisible by $p-1$. In particular $C_{p-1}\ge p-1$, so every digit $b\ge2$ costs at least $p-1$ in the scaled Tate algebra, by $1/(p-1)\equiv-1\bmod p$. Also $g(0)\equiv1$. From (1) obtain, modulo $(p,X^4)$,
$$
 \begin{aligned}
  f &=1+2X+2X^2+B X^3,\\
  g &=1-2X-2X^2+(B-8)X^3,\qquad B=(8-Ks)/6 .
 \end{aligned}
$$
Thus $q_0=2$, $q_1=q_2=0$, $q_3=2B-8$ on reduction, with $Q_{ij}=p^{-i}[T^i]U(T^j)$ and $q_i=Q_{i0}$. In the first three columns, row 1 is zero modulo $p$ and row 3 minus $(q_3/2)$ times row 0 equals twice row 2. This proves the singularity of all three asserted squares.

Put
$$
 x=q_1/p,\qquad a=(Q_{11}-q_1/2)/p,\qquad
 \delta=(Q_{12}-2Q_{11}+q_1/2)/p \pmod p .
$$
On varying $u$, $\delta$ is affine with linear part $G_1/2$ applied to the direction. Indeed for the two active shifts $Q_{12}-2Q_{11}+q_1/2$ equals $-2+([X]f-[X]g)/2$. The changes in $[X]f,[X]g$ divided by $p$ are $-L,-(L+G_1)$ of the direction modulo $p$. The shift-one constant is unchanged modulo $p^2$ by adding $p(p-1)$ copies, and $L,G_1$ here denote the rows on those copies before scaling. In particular the coefficient on $u_2$ is $1/2$.

On the lattice with basis $e_1=T,e_2=T^2,e_j=pT^j$ for $j\ge3$ the operator $S=p^{-2}cUJ$ has the *same* reduction (2) of [the singular calculation](SINGULAR.md). In particular $\lambda(T^j)=1/2\bmod p$ for $j\ge1$. The centering in row three subtracts $q_3/2$, giving the two entries $-4,-8$ even for $q_3\ne0$. On $\delta+2\ne0$ its stable image has basis $e_1,f_2=e_2+2e_3$ with invertible restriction
$$
                B_0=\begin{pmatrix} a&2a+\delta+2\\-2&-4\end{pmatrix}.
$$
The first vector is cyclic. Therefore a gap $r\ge2$ would force $\pi(v/p^2)=0$ by the stable-image lemma there. On reduction $v/p^2$ has only the two possible entries $x e_1+q_3 e_3$. The projection of $e_3$ has coordinates $B_0^{-1}(1,0)^t$. Hence
$$
                 \big(\pi(v/p^2)\big)_2\equiv \frac{q_3}{\delta+2}.
$$
Take $s=0$. Then $q_3=-16/3\ne0$. This proves the theorem and explicitly identifies the omitted hyperplane as $\delta=-2$.

## 3. Further first-digit restrictions

On the omitted hyperplane let $a\ne4$. Then the stable image on reduction is a single line generated by $a e_1-2 f_2$, on which the eigenvalue is $a-4$. The stable left quotient normalized to send $e_1$ to 1 sends $f_2$ to 2 and $e_3$ to $1/(a-4)$ modulo $p$. The same lemma therefore requires
$$
                      x+q_3/(a-4)=0\pmod p.
$$
In fact $a+\delta=(g(0)-1)/p\bmod p$ is constant throughout these lifts by the two-shift formula. Thus $a$ is constant on this hyperplane. The linear parts of $x$ and $\delta$ are independent by (1) and the formulas for changing $[X]f,[X]g$. Consequently if this extra test applies it cuts the remaining fraction by another factor $p$. When $a=4,\ \delta=-2$ the displayed stable image vanishes.

## 4. The nonlinear variant

When $K\ne0$ choose $s=-16/K$ instead. This makes $B=4$, so $q_3=0\bmod p$. Put $y=q_2/p,z=q_3/p,w=q_4\bmod p$. For $c_{p-1}\ge n+4$, all the higher-digit calculations in [the singular calculation](SINGULAR.md) §§2–3 apply on $\delta+2\ne0$, replacing 13 by $p$ and $2$ in the numerator of (4) by $2w$. Indeed $w$ is fixed on reduction, since $4<p$ and all discarded digits contain $p-1$ or more zero factors. The four affine rows $x,y,z,\delta$ have independent linear parts. To check this directly, the variations of $f,g$ after division by $p$ modulo $(p,X^4)$ are
$$
   -f\,\ell,\qquad -g(\ell+\rho),\qquad
   \ell=L X-(K T/6)X^3,\qquad
   \rho=G_1 X-(G_2/2)X^2+(G_3/3)X^3
$$
applied to the direction. The rows $x,\delta$ see independent $L,G_1$, $y$ additionally sees $G_2$ with coefficient $1/2$, and $z$ additionally sees $G_3$ with coefficient $-1/3$. Independence follows from §1. The reduction of the necessary residual pair is
$$
                x,\qquad \frac{\delta y+z+2w}{\delta+2}.
$$
Within the open set exactly the proportion $p^{-2n}$ passes the two congruences to depth $n$. In the Taylor proof there, $|\nu|-\sum_jv_p(\nu_j!)\ge |\nu|(1-1/(p-1))$ replaces the estimate for 13 and still suffices. Integer representatives meeting the lower bound can be chosen for every class. The count concerns just these necessary tests.

## 5. Calculation

Run `python -B uniform.py` from this directory. The [script](uniform.py) verifies the two four-by-four rational determinants, constructs positive counts by solving five-by-five systems, checks the two digit expansions by direct primitive products, and measures the change in $\delta$ from rational ratios at $0,p$ for the primes from 13 through 47. No prime enumeration enters the proof.
