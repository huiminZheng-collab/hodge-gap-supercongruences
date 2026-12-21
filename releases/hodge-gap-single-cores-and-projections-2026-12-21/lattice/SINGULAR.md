# Higher digits when the first normalized squares fail

This note assumes the [local geometric setting](../../hodge-gap-deletions-at-five-2026-12-21/framework.md) at $+1$, a stable polarized extreme summand $A$, and the ordinary unit line. Write $W=A^\perp$. We use the unit functional and stable image construction in [the earlier two-seed argument](../../hodge-gap-all-orders-at-five-2026-12-21/shared-line.md). The point here is that if the complementary seed generates the stable image, the second seed gives a vector of *exact* vanishing conditions. We propagate their nonlinear dependence on the multiplicities.

The graph lemma in [TWIST.md](TWIST.md) already extends to integral $D$ for which just the first $k-1$ columns are independent modulo $p$. Indeed $DN=0$ forces a strictly upper triangular $N$ to vanish, since every such column has last coordinate zero. All the unit pivots needed for the contraction $W(Y)$ and the proof about $E'$ are among the first $k-1$ columns. This observation applies once a slope quotient with such a $D$ has been obtained. One must still construct that quotient. Below we use another chart, valid even when the initial three-by-three determinant loses two digits.

## 1. An exact condition from a stable image

Let $Z=T\mathbf Z_p\langle T\rangle$, $c f=f-f(0)$, $J f=f-\lambda(f)$, $\lambda(1)=1$ and $\lambda U=\gamma\lambda$ for the unit root. Write $v=cU1$. Take any lattice $L$ commensurable with $Z$ on which
$$
             S=p^{-h}cUJ,\qquad 1\le h<d
$$
is integral. Let $I$ denote the eventual image of $\bar S$ and suppose that $T\in L$ and the iterates of its reduction eventually span $I$. Equivalently its projection to $I$ is cyclic there. The norm limit $e=\lim S^{m!}$ is the integral projector onto the unit part. Indeed on every finite precision $S$ has finite image, so the factorial powers stabilize. The image $eL$ is finite free, with reduction $I$ by saturation and completeness.

**Lemma.** If $r\ge2$ then $e v=0$.

To see this apply the map $\Psi=\Pi UJ$ of the two-seed argument, which satisfies $\Psi S=p^{-h}B\Psi$. Under the gap assumption $\Psi T\in W$ and $\Psi v\in A$. Projection by $e$ preserves both preimage conditions by continuity. Since $eT$ is cyclic on $eL$ by reduction, all of $\Psi(eL)$ lies in $W$. The map $\Psi$ is injective on the rational span of $eL$. Indeed $\Psi f=0$ gives $UJ f=\mathcal D b$ with bounded $b$, so $JS^n f=p^{d(n-1)-hn}\mathcal D V^{n-1} b\to0$, using $U\mathcal D=p^d\mathcal D V$ with $V$ integral. Thus $S^n f\to0$, impossible on the unit part unless $f=0$. Now $A\cap W=0$ gives the claim.

When already $\operatorname{im}\bar S=I$ and its restriction to $I$ is invertible, lift $I$ to a direct summand of $L$ and write matrices in this decomposition. Then
$$
 H=(S_{11}+H S_{21})^{-1}(S_{12}+H S_{22}),\qquad \pi=(I_{\dim I},H)
$$
exists by contraction, since both bottom blocks are divisible by $p$. The quotient is invertible over the integers and the kernel contracts by a digit. In particular $\pi e=\pi$ by passing to factorial powers on the quotient, so $\pi v=0$ is necessary. All these facts use only rational splitting of the actual pure part.

## 2. A family at thirteen

Take $p=13$ and complete primitive orbit counts on denominators $2,\ldots,12$, with no others. Use
$$
 c_m=C_m+156u_m,\qquad
 C=(36,1260,162,10,4,14,0,0,0,0,0)
$$
with $u$ integral and $c_m\ge0$. These lists all have $d\ge5$. At precision $n\ge1$ impose $c_7\ge n+4$ for the finite test. Digits $b\ge2$ can then be dropped modulo $p^{n+4}$ since $6/7=-1\bmod13$ and the weight of $O_7$ on each such shift belongs to $p\mathbf Z_p\langle T\rangle$. Here $U$ denotes the actual transfer when applying the lemma. Tildes below would denote the model using only 0 and 1. All finite calculations use the two-shift model and agree with the actual necessary tests at the stated precision.

Write $Q_{ij}=p^{-i}[T^i]U(T^j)$ and $q_i=Q_{i0}$. The leading five rows and columns at $u=0$ are
$$
  Q\equiv
 \begin{pmatrix}
 93&92&92&92&92\\
 0&104&26&118&41\\
 0&24&139&164&113\\
 104&152&31&12&6\\
 79&112&143&29&52
 \end{pmatrix}\pmod{169}.
$$
Their reduction is constant for all $u$ by the $156$-th power and the binomial theorem in degrees below 13. Thus $q_0\equiv2$, $q_1,q_2,q_3\equiv0$, $q_4\equiv1\bmod p$, and the normalized leading squares of sizes $2,3,4$ are singular. This does not assert that *every* larger square is singular.

Define the following residues in the prime field:
$$
 x=q_1/p,\quad y=q_2/p,\quad z=q_3/p,\quad
 a=(Q_{11}-q_1/2)/p,\qquad
 \delta=(Q_{12}-2Q_{11}+q_1/2)/p .
$$
They are affine functions of $u$ with constant vector $(0,0,8,8,12)$ and rows in denominator order
$$
 \begin{pmatrix}
 11&0&11&9&7&5&5&1&3&12&7\\
 10&8&3&8&12&5&1&1&9&12&2\\
 12&7&6&9&9&3&4&6&3&6&10\\
 6&2&7&6&0&11&0&4&5&0&4\\
 7&11&6&7&0&2&0&9&8&0&9
 \end{pmatrix}.                                                    \tag{1}
$$
Here and in the rest of the proof we use the two-shift lifts for expansions on $\mathbf Z_p^{11}$. The rows $x,y,z,\delta$ on columns $2,3,4,5$ have determinant $10\bmod13$.

Use $h=2$ in §1 and let $L$ have basis $e_1=T$, $e_2=T^2$, $e_j=pT^j$ for $j\ge3$, completed in the coefficient norm. Since $\lambda(T^j)\equiv Q_{0j}/q_0\equiv1/2$ for $j\ge1$, the rows of $S$ in this basis reduce to
$$
 \begin{pmatrix}
 a&2a+\delta&1&2&3&\cdots\\
 -2&-4&0&0&0&\cdots\\
 -4&-8&0&0&0&\cdots\\
 0&0&0&0&0&\cdots\\
 \vdots&&&&&
 \end{pmatrix}.                                                    \tag{2}
$$
Indeed the centered normalized coefficients are $Q_{ij}-q_i\lambda(T^j)$. The first two entries of row one need division by $p$, which is justified by the displayed initial square. For $j\ge3$ one uses $Q_{1j}\equiv j-2\bmod p$ from the shifts $0,1$, as the coefficient of $X$ in the shift-one weight is $-2$ and its constant is 1 on reduction. Rows from degree four on vanish on reduction.

Assume $\delta+2\ne0$. The image in (2) is $I=\langle e_1,f_2=e_2+2e_3\rangle$ with invertible restriction
$$
             B_0=\begin{pmatrix} a&2a+\delta+2\\-2&-4\end{pmatrix}
$$
of determinant $2(\delta+2)$. The first vector is cyclic because $-2$ is nonzero. Use this lift of $I$ with complement $e_j$ for $j\ge3$ and $\pi$ of §1. Put
$$
             Y_1=(\pi(v/p^2))_1,\qquad Y_2=(\pi(v/p^2))_2/p .       \tag{3}
$$
These functions are integral. Indeed $v/p^2$ has first entry $q_1/p$ and all the others are in $p\mathbf Z_p$. On the complement, the first two entries in the tail of $v/p^2$ are $p(z-2y),p q_4$ modulo $p^2$ and all higher ones vanish there. The corresponding columns of $\bar H$ are $B_0^{-1}(1,0)^t$ and twice that column. Thus
$$
       \overline{Y_1}=x,\qquad
       \overline{Y_2}=\frac{\delta y+z+2}{\delta+2}.                  \tag{4}
$$
This is quadratic before dividing by the unit. Dropping both tail columns would give just $y$. In particular the base point $u=0$ has $x=y=0$ but $\overline{Y_2}=10$, excluding $r\ge2$. At $u_3=11$, all other entries zero, both residues in (4) vanish, but $(Y_1,Y_2)\equiv(13,143)\bmod169$.

## 3. Exact proportion at every precision

**Proposition.** For $n\ge1$ restrict to $\delta+2\ne0$ and $c_7\ge n+4$. Among residue classes of $u\bmod13^n$ on this open set, precisely the proportion $13^{-2n}$ passes
$$
                       Y_1=Y_2=0\bmod13^n .
$$
Every actual gap at least two must pass. Each class considered has representatives satisfying the integer inequalities, since nonnegative multiples of $13^n$ may be added to coordinates. No assertion about existence of actual summands on passing classes follows.

**Proof.** First consider shifts 0 and 1. To justify arbitrary-precision lifting, all entries of $U$ divided in row $i$ by $p^{\min(i,3)}$ are restricted analytic functions of $u$ with integral coefficients. They have constant reductions and after subtracting the constant their quotients by $p$ have affine reductions. Indeed the multi-index $\nu$ finite differences at zero of these divided entries have valuation at least $|\nu|$ by [the difference argument](TWIST.md) §3 with $k=4$, since each count varies by $156$. Only the row bound of that argument is used. In passing from binomial polynomials to monomials one loses at most $\sum_j v_p(\nu_j!)\le|\nu|/12$. For $|\nu|\ge2$ this leaves at least two digits. This also proves the asserted affinity in (1), so evaluating at zero and the eleven unit vectors suffices.

The left functional $\lambda$ is computed by iterating $\ell\mapsto\ell U/\ell U1$ with $\ell(1)=1$. Row zero gives the unit denominator and all other rows cost a digit, so this is contractive, including in the integral coefficient norm. Consequently all entries (2) before reduction are integral analytic, using the one extra division in row one as just proved. The vector $v/p^2$ after the basis change, and its entries other than the first divided once more by $p$, have the same property by the row bounds and $q_2,q_3\equiv0$. In the contraction for $H$, all inversions are of matrices with unit determinant on $\delta+2\ne0$. They are analytic on each residue ball. More explicitly all operations preserve the Taylor rule
$$
 F(u+p^s b)\equiv F(u)+p^s\,d\bar F(u)b\pmod{p^{s+1}}\qquad(s\ge1)
$$
when the reductions are retained as formal polynomials or rational expressions, before imposing any identities particular to functions on the finite field. This holds for the input power series by integral coefficients and follows for inverses by multiplying out. In the fixed point equation for $H$, both bottom blocks have zero formal reduction, so the derivative of its reduction is that of $B_0^{-1}\bar S_{12}$. The rule passes to uniform limits. Therefore the derivatives of (3) are exactly those of the expressions in (4) modulo $p$. In forming $Y_2$, divide the high coordinates of the input vector by $p$ before applying $\pi$, as its second row annihilates the first basis vector.

Discarding higher shifts changes no result modulo $p^n$ in (3). Their raw entries have valuation at least $c_7$. The largest total division of a row in (3) costs four digits, in $S$ at most three digits. Unit inversions, normalized iteration for $\lambda$ and the fixed point for $H$ preserve these comparison precisions. Hence the lemma imposes the claimed equations on all actual integer points.

The first four selected rows of (1), namely $x,y,z,\delta$, are independent. Thus at depth one there are $(p-1)p^8$ solutions, out of $(p-1)p^{10}$ classes on the open set. Indeed for each $\delta\ne-2$ one may choose $y$ freely, set $x=0$ and determine $z$. The derivative rows are independent everywhere since the coefficient of $dz$ in $d\overline{Y_2}$ is the unit $1/(\delta+2)$. Each passing class has exactly $p^9$ lifts at the next depth. This proves the formula and also exhibits the limitation of this test: its nested two-shift equations admit many $p$-adic lifts. The lower bound on $c_7$ is imposed separately at each requested depth.

## 4. Reproduction

Run `python -B singular.py` and `python -B check_singular.py` in this directory. The [first implementation](singular.py) uses direct Pochhammer samples and the full digit transfer, then checks the Jacobian in all eleven directions at four successive depths. For the requested precision $n$ it retains degrees through $n+4$ and uses row precision $n+2+\min(i,3)$. Discarded rows cost at least $n+5$ before normalization. The [separate check](check_singular.py) first computes the complete orbit from factorials and division over proper divisors, then solves an ordinary Vandermonde system at the six nodes $0,\ldots,5$ modulo $13^6$. This suffices for the first five normalized rows modulo $169$. It checks (1) and the rank minor. The all-depth count follows from the proof.
