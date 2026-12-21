# Reflection at odd primes and all layers for the all-half family at seven

Take \(d\ge3\) upper parameters all \(1/2\), lower parameters all one, the point \(+1\), and an odd prime \(p\). Use
\[
 A_n=\left(\frac{\binom{2n}{n}}{4^n}\right)^d,\quad
 F(N)=\sum_{n=0}^{N-1}A_n,\quad
 E_{N,s}=F(Np^s)-\gamma F(Np^{s-1}).
\]
Assume \(F(p)\) is a unit. For gap statements impose the [local geometric hypotheses](../hodge-gap-ternary-reflection-2026-12-20/README.md) §1, including the comparison, the pure part with its opposite flag pairing, and an actual stable extreme subspace \(A\) containing \(1\), with first positive Hodge degree \(r\). The eigenvalue \(\gamma\) is the ordinary unit root of the transfer of [descent](../hodge-gap-descent-at-one-2026-12-20/descent.md).

**Results.**

* At every odd prime the all-half family satisfies \(v_p(E_{N,s})\ge2s\) for all \(N,s\ge1\). The transfer proof of this estimate uses only ordinarity. For \(p\ge5,\ d\ge7,\ p\mid d\) the explicit finite-field sum in §3 gives a prime-independent sufficient condition for \(r\le2\).
* At \(p=7\) ordinarity is equivalent to even \(d\). For every ordinary \(d\ge7\) we have \(r\le2\). For every ordinary \(d\ge3\) we have \(v_7(E_{N,s})\ge rs\) at all positive layers and multipliers.

The choice of the centered variable and the two simultaneous orbits follows the [all-half argument at five](../hodge-gap-all-orders-at-five-2026-12-21/five-half.md). The reflection formulas below keep the sign at all odd primes. Intertwining reflection directly with the difference operator gives an exact stable-image injection, with no bound on the basis scalings required. The last two sections use the specific low rows at seven.

## 1. Reflection with the sign retained

Put \(h=(p-1)/2\), \(y=z+1/4,\ Y=py,\ X=pz=Y-p/4\). Write \(P(X)\) for the zeroth digit weight of a single half and
\[
 H_j(X)=P(X)(X+1/2)_j/(X+1)_j,\quad
 Ug(z)=\sum_{j=0}^{p-1}H_j(pz)^d g(pz+j).
\]
The ordinary unit ball is \(\mathcal O=\mathbf Z_p\langle z\rangle\). Let \(Jg(z)=g(-1/2-z)\), \(J'g(z)=g(1/2-z)\), and
\[
 \mathcal Df=z^d f(z)-(z+1/2)^d f(z+1),\qquad
 S_0 f=P(pz)^d f(pz).
\]
The digit recursion and its reflection give
\[
 \frac{P(X+p)}{P(X)}=\frac{(X+1/2)_p}{(X+p/2)(X+1)_{p-1}},
 \qquad P(-X-p/2)=(-1)^h H_h(X).
\]
Indeed the ratio of the two sides in the second identity is \(p\)-periodic by substitution of the first identity. It is constant by continuity on \(p\mathbf Z_p\). At \(X=-p/4\) the numerator factors of \((X+1/2)_h\) are the negatives of the reversed denominator factors of \((X+1)_h\). Cancelling the digit factors now gives
\[
 H_j(-X-p/2)=(-1)^hH_{h-j}(X)\quad (0\le j\le h).
\]
The other digits have nonunit weight on \(p\mathbf Z_p\). The first \(h+1\) weights at \(X=0\) pair modulo \(p\) with sign \((-1)^{hd}\). Thus ordinarity forces \(hd\) even.

For \(j>h\) set \(L_j(X)=H_j(X)/(X+p/2)\), integral as a formal series. With \(j'=p+h-j\) we have
\[
 H_j(-X-3p/2)=(-1)^h H_{j'}(X)\frac{X+p}{X+p/2},\qquad
 L_j(-X-3p/2)=(-1)^{h+1} L_{j'}(X).
\]
For the first identity use \(P(-X-3p/2)=(-1)^hH_h(X+p)\) and the ratio for \(P(X+p)\) above. The remaining quotient is
\((X+j'+1)_j/(X+j'+1/2)_j\) before cancellation. The identities extend across the cancelled factors.

Take \(\mathcal O_+=\mathbf Z_p\langle y^2\rangle\), \(P_+=(1+J)/2\), and \(C=P_+U\) on the even subspace. The first \(h+1\) terms of \(Ug\) are even in \(y\) for \(g\in\mathcal O_+\), since the input in that coordinate is \(Y+j-h/2\). The rest sum to \((z+1/2)^d M_g(z)\), where
\[
 M_g(z)=p^d\sum_{j>h} L_j(pz)^d g(pz+j),\qquad
 M_g(-3/2-z)=(-1)^dM_g(z).
\]
Consequently, on the even subspace,
\[
 U g=Cg+\mathcal D Rg,\qquad Rg=-M_g(z-1)/2\in p^d\mathcal O.
 \tag{1}
\]
On the entire algebra, direct substitution and digit telescoping give
\[
 J\mathcal D=(-1)^{d+1}\mathcal D J',\quad
 U\mathcal D=p^d\mathcal D S_0,\quad
 P_+ U\mathcal D=p^d\mathcal D P' S_0,\quad
 P'=(1+(-1)^{d+1}J')/2.
 \tag{2}
\]
In particular \(P'S_0\) preserves the integral ball.

Let \(\lambda(1)=1,\ \lambda U=\gamma\lambda\) be the normalized integral unit functional. It exists by contraction of normalized dual iteration because \(U\) has constant image modulo \(p\) and \(U1\) reduces to a unit. Equation (2) gives \(\lambda\mathcal D=0\) by iteration, hence \(\lambda C=\gamma\lambda\) on even functions. Define
\[
 Z=y^2\mathcal O_+,\quad cf=f-f|_{y=0},\quad J_0f=f-\lambda(f),
 \quad T=cCJ_0,\quad v=cC1 .
\]
Then \(J_0 T=CJ_0\) on \(Z\) and \(J_0v=(C-\gamma)1\). Every row of degree \(i\) of \(C\) has order at least \(i\), by the digit bounds and translation. In particular \(T Z\subset p^2 Z\) and \(v\in p^2 Z\). If \(Y_0^+=1\) and \(Y_s^+=J_0 T^{s-1}v\) for \(s\ge1\), (1) gives
\[
 Y_s=(U^s-\gamma U^{s-1})1
 =Y_s^++\mathcal D\sum_{j=0}^{s-1}(p^d S_0)^{s-1-j}R Y_j^+ .
 \tag{3}
\]
Each tail summand has order at least \(d(s-j)+2j\ge2s\). Thus \(Y_s\in p^{2s}\mathcal O\). Applying \(\mathcal L_N f=\sum_{n<N}A_n f(n)\) proves the first assertion.

## 2. The stable images of the two orbits

Suppose \(d\ge7,\ r\ge3\). Let \(W=A^\perp\) inside the pure part. The low degrees through two are present since \(\lfloor(d-1)/2\rfloor\ge3\). By the opposite flag pairing and symmetry of the degrees the orthogonal projection of \(y^2\) to \(A\) lies on the top line. The unit root occurs on \(A\) and is simple. Since \(\lambda\mathcal D=0\), its restriction to the polynomial quotient is a unit functional and kills \(W\). Hence
\[
 J_0 y^2\in W .
\]
Write \(B=\Pi U\) on the finite polynomial space and \(\Psi=\Pi UJ_0\) on \(Z\otimes\mathbf Q_p\). These maps are bounded by [descent](../hodge-gap-descent-at-one-2026-12-20/descent.md) (3). There \(\Pi U\mathcal D=0\) and \(\Pi U^2=B\Pi U\), so (1) implies
\[
 \Psi T=B\Psi,\qquad \Psi y^2\in W,\qquad \Psi v=B(B-\gamma)1\in A.
 \tag{4}
\]

Let \(S=T^\ell/p^\sigma\), where \(\ell\ge1,\ \sigma<d\ell\), preserve a complete lattice in a closed invariant subspace, with the lattice norm equivalent to the inherited Gauss norm. All lattices below scale monomials by bounded powers of \(p\), possibly in compressed coordinates. Let \(M\) be the eventual image of \(\bar S\) modulo \(p\). The row bounds imply compactness, so that \(M\) has finite dimension. If vectors in the two preimages in (4) generate stable reduced spans of dimensions \(b_W,b_A\), then
\[
                       b_W+b_A\le\dim M.                   \tag{5}
\]
The spans may include forward iterates and images under integral operators commuting with \(S\) and preserving the two preimages.

Indeed the image of \(S\) modulo every power of \(p\) is finite. Powers \(S^{n!}\) converge in operator norm to a commuting idempotent \(E\) lifting the stable projection. Its image lattice is free of rank \(\dim M\) by successive lifting of a reduced basis and completeness. The operator \(S\) is invertible there and \(E\) preserves the two closed preimages.

Here is the injection step. If \(\Psi g=0\), write \(UJ_0g=\mathcal D f\) by polynomial division after smoothing. Then for \(m\ge1\), (2) yields
\[
 J_0 T^m g=C^m J_0g
     =p^{d(m-1)}\mathcal D(P'S_0)^{m-1}P'f .
 \tag{6}
\]
This uses \(P_+\mathcal D=\mathcal D P'\) also in the first step. Taking \(m=n\ell\) and dividing by \(p^{n\sigma}\) shows \(J_0 S^ng\to0\). Applying \(c\) gives \(S^ng\to0\), impossible for a nonzero vector in the image of \(E\). Thus \(\Psi\) is injective there. The lifted spans are disjoint over \(\mathbf Q_p\) because \(W\cap A=0\). Their rational ranks bound their respective reduced ranks separately. This proves (5).

## 3. A uniform first-row test

For positive even \(i,j\) write \(v_i=[y^i]v\), \(D_{ij}=p^{-i}[y^i]Ty^j\). In the unscaled variable use
\[
 Q_{ij}=[Y^i]\sum_{b=0}^h H_b(Y-p/4)^d (Y+b-h/2)^j,\qquad Q_i=Q_{i0}.
\]
Use \(Q_{0j}\) and \(Q_0\) with the same convention. By (1), for \(i<d\),
\[
 v_i\equiv p^i Q_i\bmod p^d,\qquad
 D_{ij}\equiv Q_{ij}-Q_i Q_{0j}/Q_0
                 \pmod {p^{\min(2,d-i)}} .
 \tag{7}
\]
For the second relation use \(\lambda(y^j)\equiv Q_{0j}/Q_0\bmod p^2\), since all positive even rows of \(C\) vanish at this precision.

If \(D_{22}\) is a unit, \(T/p^2\) on \(Z\) has reduced image the line \(y^2\) and is invertible on it. Whenever a scaling of \(v\) is integral with reduction a nonzero multiple of \(y^2\), (5) gives a contradiction. In particular this applies when \(Q_2\not\equiv0\bmod p^2\), using \(v/p^2\) or \(v/p^3\).

For \(p\ge5,\ p\mid d\), put \(t=v_p(d)\). Each retained digit \(H_b(Y-p/4)\) is a unit series. Modulo \(p\) it equals
\[
 (1-Y^{p-1})^{-1/2} \prod_{i=1}^h(1+(Y+b)/i)
\]
by the single-half case of descent (8). This formula also follows by the unit product for \(P\) and the \(b\) translation factors. The \(d\)-th power has zero coefficients in degrees one and two modulo \(p\), so \(D_{22}\equiv Q_0\ne0\bmod p\). Dividing the quadratic coefficient by \(d\) gives the degree-two logarithm of the unit-normalized digit modulo \(p\), as \((d-1)/2\equiv-1/2\). Thus
\[
 \frac{Q_2}{d}\equiv
 -\frac12\sum_{b=0}^h\binom{h+b}{h}^{d}\sum_{j=1}^h\frac{1}{(j+b)^2}
 \pmod p.                                                  \tag{8}
\]
For even \(i\ge4\), \(v_p(v_i)\ge t+4\) since \(v_p\binom dn\ge t-v_p(n)\), \(i-\lfloor\log_p i\rfloor\ge4\), and \(d\ge t+4\) in the range \(d\ge7,\ p\ge5,\ p\mid d\). If (8) is nonzero, \(v/p^{t+2}\) reduces to a unit multiple of \(y^2\). Therefore \(r\le2\) by (5). For \(p-1\mid d\) the sum in (8) simplifies to \(-\sum_{j=1}^h1/j\), because the multiplicity of \(j+b=n\) is \(\min(n,p-n)\). This condition does not require an enumeration of orders.

## 4. Seven and the first two digits

Now \(p=7\). Odd \(d\) fails ordinarity by the sign in §1. In even orders \(F(7)\equiv2(1+4^d)\ne0\bmod7\) since \(4\) has order three. The large-prime result of descent suffices for \(d\le7\). Assume \(d\ge8\) even and \(r\ge3\). When \(7\mid d\), (8) becomes \(4\cdot4^d\ne0\bmod7\), which excludes this case.

Set \(a(Y)=P(Y-7/4)\) and \(b(Y)=H_1(Y-7/4)\). Modulo \((49,Y^7)\) the two series have consecutive coefficients
\[
 a=(8,31,43,41,42,28,4),\qquad b=(46,37,47,41,21,35,16).
\]
For \(a\) use the product over indices prime to seven through \((7^t-1)/2\) of \(1+X/i\), then shift \(X=Y-7/4\). At precision 49 the initial block through 24 is multiplied by \((7^{t-2}-1)/2\) copies of the full block through 48. Taking \(t=5\) suffices before shifting through degree seven, since a change of exponent divisible by \(7^3\) preserves binomial coefficients of indices at most seven modulo 49. Terms of degree eight and above do not contribute to degree at most six after shifting. The formula for \(H_1\) gives \(b\). By reflection one obtains
\[
 Q_{ij}=2[Y^i]\left(a(Y)^d(Y-3/2)^j+b(Y)^d(Y-1/2)^j\right)
 \quad(i,j\ \text{even}).
\]
For degrees up to six these expressions have periods \(42\) modulo seven and \(294\) modulo 49 by factoring off the unit constants and using the binomial theorem. Formula (7) is valid modulo 49 for every row used below.

The [two computations](half_rows.py) and [tables](half_rows.txt) give the following exhaustive cases for \(7\nmid d\).

* Outside \(4,6,8,30,38\bmod42\), both \(Q_2,D_{22}\) are units. Use §3.
* At \(30,38\bmod42\), \(Q_2,D_{24},D_{42}\) are units and \(D_{22}\equiv0\bmod7\). On \(\langle y^2,7y^4,7y^6,\ldots\rangle\) the reduction of \(T/7^3\) has image in its first two coordinates and acts there by
\[
                  \begin{pmatrix}D_{22}/7&D_{24}\\D_{42}&0\end{pmatrix}.
\]
This is invertible. Both \(v/49\) and \(y^2\) reduce to cyclic vectors, contradicting \(2+2>2\) in (5).
* At \(6,8\bmod42\), \(D_{22}\) is a unit and \(Q_2\) is nonzero modulo 49 except at \(6,260\bmod294\), so §3 again applies outside those two exceptions.
* At \(4\bmod42\), \(D_{22},D_{24},Q_2\) vanish modulo seven, \(D_{42}\) is a unit, and \(D_{22}/7,Q_2/7\) are both units except at \(172,214\bmod294\). On
\[
    L=\langle y^2,7y^4,49y^6,49y^8,\ldots\rangle
\]
the operator \(T/7^3\) reduces to the first column with entries \((D_{22}/7,D_{42},0,\ldots)^t\). When both indicated units occur, \(v/7^3\) and \(y^2\) have unit first coordinate and give two nonzero projections to the same stable line, contradicting (5).

## 5. The four remaining progressions

The required rows modulo 49 are

| \(d\bmod294\) | \(Q_2\) | \(Q_4\) | \(D_{22}\) | \(D_{24}\) | \(D_{42}\) | \(D_{44}\) | \(D_{26}\) | \(D_{46}\) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 172 | 0 | 44 | 7 | 14 | 8 | 0 | 7 | 22 |
| 214 | 14 | 37 | 0 | 21 | 22 | 7 | 21 | 1 |
| 6 | 0 | 21 | 48 | 20 | 14 | 28 | 48 | 7 |
| 260 | 0 | 14 | 11 | 24 | 42 | 28 | 42 | 21 |

At \(214\) take \(L\) above and \(L'=\langle y^2,y^4,49y^6,49y^8,\ldots\rangle\). The table and row bounds give
\[
 TL\subset7^4L',\qquad TL'\subset7^3L.
\]
In the first divided step the second output is \(D_{42}\) times the first input modulo seven. In the second divided step the first output is \((D_{24}/7)\) times the second input, and all outputs beyond the second vanish modulo seven. Thus \(S=T^2/7^7\) on \(L\) reduces to an operator with image in the first two coordinates acting there by a triangular matrix with both diagonal entries \((D_{24}/7)D_{42}=3\bmod7\). The operator \(T/7^3\) also preserves \(L\) and acts on these coordinates by \((x,y)\mapsto(0,D_{42}x)\). Both \(y^2\) and \(v/7^3\) lie in the first two coordinates modulo seven with unit first coordinate. Each seed paired with its image under \(T/7^3\) generates two dimensions in the stable image of \(S\). This violates (5).

For \(172\) use \(T/7^3\) on \(L\), and for \(6,260\) use \(T/49\) on \(Z\). Each has one-dimensional stable image, with nonzero projection of \(y^2\). Write \(\mu T=\eta\mu\) for the left functional on that line, normalized by \(\mu(y^2)=1\) and extended by zero on the complementary kernel of the stable projection. It is integral on the indicated lattice because the projection of \(y^2\) generates its image lattice. We must have \(\mu(v)=0\), since otherwise the two projections have nonzero intersecting rational span, contrary to (4) and the injectivity in §2.

Drop the first coordinate by \(\pi\). On \(\ker\mu\) the inverse is \(J_2g=g-\mu(g)y^2\). The new operator \(T'=\pi TJ_2\) has entries \(7^iD'_{ij}\), where
\[
 D'_{ij}=D_{ij}-\mu_jD_{i2},\qquad \mu_j=\mu(y^j),\quad i,j\ge4 .
\]
The two seeds \(v'=\pi v,\ u'=\pi(T-\eta)y^2\) have entries \(v_i,\,7^iD_{i2}\), respectively, and their images under \(\Psi J_2\) are in \(A,W\). Use the compressed lattice
\[
                  K=\langle y^4,7y^6,49y^8,49y^{10},\ldots\rangle .
\]

At \(172\) the original normalized map reduces to its first column, so \(\mu_4\) is integral and \(7\mu_j\) is integral for \(j\ge6\). Put \(u=\eta/7^3\), a unit with \(u\equiv D_{22}/7\bmod7\). The equation
\[
 u\mu_j=D_{2j}/7+7\mu_4D_{4j}
        +\sum_{i\ge6}7^{i-3}\mu_iD_{ij}
\]
shows \(\mu_4\equiv2\bmod7\) and \(\mu_6\) integral. Thus \(D'_{44}\equiv5\bmod7\), the sixth column is integral after row normalization, and later columns lose at most one digit. The map \(T'/7^4\) on \(K\) reduces to the first diagonal entry alone. Both \(v'/7^4,u'/7^4\) have unit first coordinate there, contradicting (5).

At \(6,260\), every \(\mu_j\) is integral, with \(\mu_4\equiv D_{24}/D_{22}\equiv1,6\bmod7\), respectively. We obtain \(D'_{44}/7\equiv2,3\bmod7\) and \(D'_{46}\equiv0\bmod7\). The map \(T'/7^5\) on \(K\) reduces to its first column, with unit first entry. Both \(v'/7^5,u'/7^5\) are integral in \(K\) with unit first coordinates. This gives the last contradiction to (5).

Thus \(r\le2\) for all ordinary \(d\ge7\) at seven. Together with (3) and the already established large-prime case this proves every asserted all-layer bound.

## 6. Independent arithmetic check

Run the standard-library program half_rows.py with Python 3.9 or later and assertions enabled. In addition to the unit products in §4, it evaluates all seven original digit weights using the exact binomial ratios at the nine nodes \(z=0,\ldots,8\), then interpolates in \(y=z+1/4\). The coefficients above degree eight are multiples of \(7^9\). Reduction modulo the monic node polynomial preserves this divisibility. Values modulo \(7^{10}\) allow the single guard digit for \(8!\). Thus dividing the recovered row \(i\le6\) by \(7^i\) gives at least the required precision. Taking even indices effects \(P_+\). The two implementations agree on the whole four-by-four square of even rows and columns through degree six modulo 49 for all 147 even representatives \(8\le d\le300\). No geometric gap is inferred from the arithmetic data alone.
