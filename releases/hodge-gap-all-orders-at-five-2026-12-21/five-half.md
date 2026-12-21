# The all-half family at five by two simultaneous orbits

Take $p=5$, argument $+1$, all $d\ge3$ upper entries $1/2$, and lower entries one. Put $A_n=((1/2)_n/n!)^d$, $F(N)=\sum_{n<N}A_n$. Assume ordinarity and the local geometric hypotheses of [descent](../hodge-gap-descent-at-one-2026-12-20/descent.md) §1, including the actual stable extreme subspace $A$ containing the top line, the comparison with the polynomial transfer and the indicated pairing. Write $r$ for its first positive Hodge degree and $\gamma$ for the unique unit eigenvalue. We use the pairing kernel and its opposite-degree property as in [the small-prime pairing note](../hodge-gap-small-primes-2026-12-20/kernel.md) §4.

**Theorem.** For every ordinary $d\ge7$ one has $r\le2$. In all ordinary orders $d\ge3$,
$$
                  F(N5^s)-\gamma F(N5^{s-1})\in5^{rs}\mathbf Z_5
                           \qquad(N,s\ge1).                     \tag{1}
$$
The gap statement is local. It makes no simplicity assertion about a global motive. No integral orthogonal projection is assumed.

## 1. Reflection on the series

Use the Tate ball $\mathcal O=\mathbf Z_5\langle z\rangle$, $y=z+1/4$, $Y=5y$, $X=5z=Y-5/4$. Let $\mathcal O_+=\mathbf Z_5\langle y^2\rangle$, $Jg(z)=g(-1/2-z)$, and
$$
 \mathcal D f=z^df(z)-(z+1/2)^df(z+1).
$$
Write $P(X)$ for the zeroth weight of **one** half, $H_j(X)=P(X)(X+1/2)_j/(X+1)_j$. Thus $Ug(z)=\sum_{j=0}^4 H_j(5z)^d g(5z+j)$. By the initial digit rule,
$$
 \frac{P(X+5)}{P(X)}
 =\frac{(X+1/2)(X+3/2)(X+7/2)(X+9/2)}
 {(X+1)(X+2)(X+3)(X+4)}.
$$
The ratio $P(-X-5/2)/H_2(X)$ is unchanged by $X\mapsto X+5$ by this formula. It is constant by continuity on $5\mathbf Z_5$, and one at $X=-5/4$. Hence
$$
 H_j(-X-5/2)=H_{2-j}(X)\quad (0\le j\le2).
$$
Likewise, putting $L_j(X)=H_j(X)/(X+5/2)$ for $j=3,4$, one has
$$
 L_j(-X-15/2)=-L_{7-j}(X).
$$
For example $P(-X-15/2)=H_2(X+5)$, and cancellation of the rising factorials gives the last identity. These identities hold as equalities of analytic functions by evaluation on the disk.

For $g\in\mathcal O_+$ the first three terms of $Ug$, in the centered coordinate, are therefore
$$
       A(Y)g(Y-1)+B(Y)g(Y)+A(-Y)g(Y+1),
 \quad A(Y)=P(Y-5/4)^d,\quad B(Y)=H_1(Y-5/4)^d.                  \tag{2}
$$
Here $A(Y),B(Y)$ name scalar series only. In particular $B(Y)$ is even. In the original coordinate the last two terms are $(z+1/2)^d M_g(z)$, with
$$
 M_g(z)=5^d\sum_{j=3,4}L_j(5z)^d g(5z+j).
$$
The preceding formulas give $M_g(-3/2-z)=(-1)^d M_g(z)$. The sign cancels the sign from $(-z)^d$ upon reflection. Thus for **both parities** of $d$,
$$
 C=(1+J)U/2\ \text{on }\mathcal O_+,\qquad
 Ug=Cg+\mathcal D Rg,\qquad Rg=-M_g(z-1)/2\in5^d\mathcal O,
 \qquad U\mathcal D=\mathcal D S_0,\quad S_0 f=5^dP(5z)^d f(5z).
                                                                    \tag{3}
$$
The last identity is digit telescoping. Consequently $C$ agrees with (2) modulo $5^d$. In addition, row $i$ of $C$ in the centered basis is divisible by $5^i$, by the corresponding full digit bound and translation.

Let $\lambda$ be the integral left unit functional of $U$ with $\lambda(1)=1$. It exists by contraction on such functionals since $U$ has constant image modulo five and $\gamma\equiv2+3^d\bmod5$ is a unit. In particular ordinarity is equivalent to $d\not\equiv1\bmod4$. By (3), $\lambda\mathcal D=0$ and $\lambda C=\gamma\lambda$. Set
$$
  Z=y^2\mathcal O_+,\quad cf=f-f|_{y=0},\quad J_0 g=g-\lambda(g),
  \qquad T=cCJ_0,\quad v=cC1.
$$
Then $J_0 T=CJ_0$ and $J_0 v=(C-\gamma)1$. These formulas and (3) give
$$
 Y_s^+=J_0T^{s-1}v=C^s1-\gamma C^{s-1}1,\qquad
 Y_s=U^s1-\gamma U^{s-1}1=Y_s^++\mathcal D\sum_{j<s}S_0^{s-1-j}RY_j^+,
                                                                    \tag{4}
$$
for $s\ge1$, with $Y_0^+=1$. All the positive rows in the even series have order at least two. Hence $\operatorname{ord}(Y_s)\ge2s$ for every $s$, where order denotes the minimum coefficient valuation. Applying $\mathcal L_N f=\sum_{n<N}A_n f(n)$ proves (1) whenever $r\le2$.

## 2. An obstruction from the same stable image

Suppose now $d\ge7$ and $r\ge3$. Write $B_{\rm fin}=\Pi U$ on the polynomial quotient $H$ of descent. The orthogonal complement $W=A^\perp$ in the pure part is stable, intersects $A$ trivially, and has the complementary leading degrees. This last statement follows by triangular pairing of the opposite leading indices of $A$ as in the pairing note §4. All degrees through two occur in the pure part since $\lfloor(d-1)/2\rfloor\ge3$. Thus the absence of positive leading indices below three in $A$ implies
$$
                y^2-\lambda(y^2)\,1\in W.
$$
In fact the polynomial lies in $\mathbf Q_5 1+W$ and $\lambda$ kills $W$ by uniqueness of the unit root. The restriction of $\lambda$ to the finite space is its unit functional since $\lambda\mathcal D=0$.

On $Z\otimes\mathbf Q_5$ define the bounded map
$$
           \Psi g=\Pi U J_0g.
$$
Boundedness uses digit smoothing before polynomial division, as in descent (3). We have
$$
       \Psi T=B_{\rm fin}\Psi,\qquad \Psi v\in A,\qquad \Psi y^2\in W. \tag{5}
$$
Indeed $UJ_0g=CJ_0g+\mathcal D RJ_0g$, and $\Pi U$ kills the latter difference by (3) and overconvergence of $S_0$. The same reasoning gives $\Pi U^2=B_{\rm fin}\Pi U$. In particular $\Psi v=B_{\rm fin}(B_{\rm fin}-\gamma)1$. All spaces below use preimages under this same map.

**Stable-image test.** Suppose $S=T^\ell/5^\sigma$ preserves a lattice $\mathcal L\subseteq Z$, possibly in a closed invariant subspace. We also use this notation for the restriction written in integral coordinates. Assume:

* $S$ is compact and $\mathcal L$ is complete in its lattice norm.
* Every primitive vector in $\mathcal L$ has Gauss order at most $b$, where $b<d-\sigma$.
* $S$ respects the preimages of $A$ and $W$, which follows from (5).

Let $U_*$ be the stable image of $\bar S$ on $\mathcal L/5\mathcal L$. If each preimage contains integral vectors whose reductions generate stable images of dimensions $a_*,w_*$ under $\bar S$, necessarily
$$
                      a_*+w_*\le\dim_{\mathbf F_5}U_*.            \tag{6}
$$
One may also use other integral operators commuting with $S$ and respecting the preimages to generate the candidate vectors.

To prove this, $S^{n!}$ converges in operator norm to an idempotent $P_*$. Indeed modulo each $5^m$ the image of $S$ is finite by compactness. Large factorial powers stabilize on the finite set and project onto its eventual image, where $S$ acts bijectively. Thus $P_*\mathcal L$ is a direct summand with reduction $U_*$ and $S$ acts invertibly on it. This summand is free of rank $\dim U_*$ by lifting a basis and using completeness. The idempotent preserves both closed preimages.

The key point is that $\Psi$ is injective on this summand. Suppose $\Psi g=0$ for a primitive $g\in P_*\mathcal L$. Then $UJ_0g=\mathcal D f$ for some $f$ in the rational Tate algebra by the definition of the quotient. Thus $5^{-m\sigma}U^{m\ell}J_0g\to0$ by (3). On the other hand the variation of (4) with input $J_0g$ gives
$$
  5^{-m\sigma}U^{m\ell}J_0g
  =J_0 S^m g+
  5^{-m\sigma}\mathcal D \sum_{i<m\ell} S_0^{m\ell-1-i} R J_0 T^i g.
$$
For $i=\ell t+u$ with $0\le u<\ell$, one has $T^i g\in5^{t\sigma}Z$. Every summand in the error therefore has order at least $d-\sigma$ after scaling, since $m\ell-i\ge m-t$. But $S^m g$ remains primitive and $J_0$ preserves Gauss order on $Z$. This contradiction proves injectivity. A nonzero kernel vector could always have been divided down to a primitive one. The projected preimages now have trivial intersection even over $\mathbf Q_5$. Independent reductions in either one give independent lifts separately, proving (6).

All lattices below use finitely many bounded powers of five on the centered monomials. The row bounds imply compactness. In a kernel obtained by removing the coordinate $y^2$, the original series is recovered by adding a multiple of $y^2$. In that case the largest exponent among the remaining basis scalings is still an upper bound for the Gauss order of a primitive vector.

## 3. Arithmetic at the first rows

Write $v_i=[y^i]v$, $D_{ij}=5^{-i}[y^i]Ty^j$ for positive even indices. Define
$$
 Q_{ij}=[Y^i]\{2A(Y)(Y-1)^j+B(Y)Y^j\},\quad Q_i=Q_{i0},
 \qquad l=\frac{2A(0)}{2A(0)+B(0)}.
$$
Since $C$ has constant image modulo $25$, (2) gives $\lambda(y^j)\equiv l\bmod25$ for positive even $j$. Thus for $i<d$
$$
 v_i\equiv 5^i Q_i\bmod5^d,\quad
 D_{ij}\equiv Q_{ij}-\lambda(y^j)Q_i\bmod5^{d-i}.               \tag{7}
$$
In particular replacing $\lambda(y^j)$ by $l$ is valid to precision 25 and to precision 125 if $5\mid Q_i$, provided $d-i$ is large enough.

Here are reproducible coefficients for all the tables. As power series modulo $(125,Y^9)$,
$$
\begin{aligned}
 P(Y-5/4)&\equiv121+94Y+48Y^2+40Y^3+43Y^4+57Y^5+4Y^6+85Y^7+41Y^8,\\
 H_1(Y-5/4)&\equiv113+18Y^2+94Y^4+34Y^6+33Y^8.
\end{aligned}
$$
For example use the product over unit indices through $(5^t-1)/2$ in descent (8). Modulo 125 take the initial block through 62 and repeat the full block through 124 a total of $(5^{t-3}-1)/2$ times, omitting indices divisible by five in both blocks. Coefficients through degree ten stabilize by $t=8$, since changing the exponent by a multiple of $5^5$ changes each binomial coefficient of positive index through ten by a multiple of 125. This precision suffices before shifting by $-5/4$, and $H_1(X)=P(X)(X+1/2)/(X+1)$. The checks in five_half_rows.py also recover the same rows independently by interpolation on the digit ratios. In these finite calculations, degree $i$ coefficients modulo $5^j$ depend on $d$ modulo $4\cdot5^{j+\lfloor\log_5 i\rfloor}$ for $i\ge1$, by factoring out the unit constant and using the binomial theorem. For each table we use only the indicated low-degree precision.

For $d\ge7$ the first table gives residues modulo five.
$$
\begin{array}{c|rr|rrrr}
d\bmod20 &Q_2&Q_4&D_{22}&D_{24}&D_{42}&D_{44}\\\hline
0 &0&0&3&2&0&3\\
2 &2&3&4&3&0&3\\
3 &0&4&0&0&4&2\\
4 &0&4&0&0&0&1\\
6 &0&3&1&1&0&0\\
7 &3&4&2&3&0&0\\
8 &2&2&1&2&0&0\\
10&0&0&1&2&0&1\\
11&3&2&0&2&3&3\\
12&1&2&1&3&2&3\\
14&2&3&4&1&2&4\\
15&0&0&4&2&0&4\\
16&2&4&0&3&2&2\\
18&1&3&0&3&1&0\\
19&4&2&4&3&4&2
\end{array}                                                       \tag{8}
$$

When $Q_2D_{22}\ne0\bmod5$, use $S=T/25$ on $Z$. Its stable image modulo five is the single line $y^2$, and both $y^2$ and $v/25$ project to nonzero vectors on that line. This contradicts (6).

When $5\mid d$, let $t=v_5(d)$. The coefficient $Q_2$ has valuation exactly $t$. Indeed in the normalized single-half series $P(Y-5/4)/P(-5/4)$ the linear and quadratic coefficients reduce to $-1,3$, respectively. The quadratic coefficient of its $d$th power divided by $d$ therefore reduces to $3-1/2=0\bmod5$. For the normalized middle series the linear coefficient is zero and the quadratic one is $1\bmod5$. Hence $Q_2/d\equiv3^d\bmod5$. For each even $i\ge4$, $v_i$ has valuation at least $t+4$, by $v_5\binom dj\ge t-v_5(j)$, $i-\lfloor\log_5 i\rfloor\ge4$, and $d\ge t+4$. Thus $v/5^{t+2}$ reduces to a nonzero multiple of $y^2$, giving the same contradiction.

For $d\equiv11,16,18\bmod20$, use $S=T/5^3$ on
$$
               \mathcal L=\langle y^2,5y^4,5y^6,\ldots\rangle .
$$
Here and below such spans denote completed integral spans. The reduction has image in the first two coordinates. On them it acts by
$$
 \begin{pmatrix}D_{22}/5&D_{24}\\D_{42}&0\end{pmatrix}\bmod5.
$$
This is invertible, and both $y^2$ and $v/25$ reduce to cyclic vectors by (8), giving $2+2>2$ in (6).

## 4. The three remaining progressions

For $d\ge7$ with $d\equiv3,4,6\bmod20$ we have $d\ge23$. In the following table the first five data columns are modulo 25, the last three modulo five.
$$
\begin{array}{c|rrrrr|rrr}
 d\bmod100&Q_2&D_{22}&D_{24}&D_{42}&D_{44}&D_{26}&D_{62}&D_{46}\\\hline
3 &20& 5&20&19&22&0&2&1\\
23& 5& 0&20&19&22&0&0&1\\
43&15&20&20&19&22&0&3&1\\
63& 0&15&20&19&22&0&1&1\\
83&10&10&20&19&22&0&4&1\\
4 &20&10&15&10&11&4&0&0\\
24& 0& 5&15&10&11&4&0&0\\
44& 5& 0&15&10&11&4&0&0\\
64&10&20&15&10&11&4&0&0\\
84&15&15&15&10&11&4&0&0\\
6 & 0& 1&21&10&15&3&0&0\\
26&20& 6& 6&20&15&3&3&0\\
46&15&11&16& 5&15&3&1&0\\
66&10&16& 1&15&15&3&4&0\\
86& 5&21&11& 0&15&3&2&0
\end{array}                                                       \tag{9}
$$

For $d\equiv26,46,66,86\bmod100$, repeat the rank-one argument on $T/25$ with $v/5^3$ in place of $v/25$.

For $d\equiv3,4,43,64,83,84\bmod100$ use
$$
        \mathcal L_1=\langle y^2,5y^4,25y^6,25y^8,\ldots\rangle .
$$
The reduction of $T/5^3$ has only its first column, with first two entries $(D_{22}/5,D_{42})$ and all others zero. The first entry is a unit. Both $v/5^3$ and $y^2$ have unit first coordinate. This contradicts (6).

For $d\equiv23\bmod100$ set $\mathcal L_2=\langle y^2,y^4,25y^6,25y^8,\ldots\rangle$. The rows of (9) give
$$
      T\mathcal L_1\subset5^4\mathcal L_2,\qquad
      T\mathcal L_2\subset5^3\mathcal L_1.
$$
In the first step after division the second coordinate modulo five is $D_{42}$ times the first input. In the second step the first coordinate is $(D_{24}/5)$ times the second input. The other input columns in that row vanish modulo five, and all output coordinates beyond the second vanish in the second step. Thus $S=T^2/5^7$ on $\mathcal L_1$ has image modulo five in the first two coordinates and acts on them by a triangular matrix with both diagonal entries $(D_{24}/5)D_{42}\ne0$. The commuting operator $T/5^3$ also preserves $\mathcal L_1$, and on these two coordinates modulo five sends $(u,v)$ to $(0,D_{42}u)$. Consequently $y^2$ and $v/5^3$, each paired with its image under $T/5^3$, give dimension two each, contradicting (6).

For $d\equiv44\bmod100$ take $S=T/5^4$ on $\mathcal L_1$. The row-six first-column entry in this basis is $D_{62}=0\bmod5$, and the image modulo five lies in the first two coordinates. On these it acts by
$$
      M=\begin{pmatrix}x&3\\2&1\end{pmatrix},\qquad x=D_{22}/25\bmod5.
$$
The two seeds reduce to $(1,0)$ and $(1,4)$ for $y^2$ and $v/5^3$ respectively. If $x\ne1$, $M$ is invertible and the first seed alone gives dimension two, while the second gives at least one. If $x=1$, the matrix has rank one with nonzero trace, and neither seed is in its kernel. Both alternatives violate (6).

## 5. Removing a unit line before the second test

The surviving progressions modulo 100 are $6,24,63$. For the first use $S_1=T/25$ on $Z$, and for the other two use $S_1=T/5^3$ on $\mathcal L_1$. In all three cases $S_1$ reduces to a rank-one operator whose only possible nonzero **row** is the first in the first case and whose only possible nonzero **column** is the first in the other cases. The first diagonal entry is a unit. Thus the stable image has dimension one and $y^2$ already projects nontrivially to it.

Let $\mu$ be the integral left unit functional on the indicated lattice with $\mu(y^2)=1$, writing $\mu T=\eta\mu$ over $\mathbf Q_5$. It exists by lifting the unique rank-one stable projection of §2, whose annihilator is exactly $\ker\mu$. In particular $\mu(v)=0$, since otherwise $v$ and $y^2$ would give two nonzero vectors on the same characteristic-zero line under that projection, contrary to (5) and injectivity of $\Psi$ there.

Let $\pi$ drop the $y^2$ coordinate. On $\ker\mu$, its inverse is $J_2g=g-\mu(g)y^2$. The restriction of $T$ becomes $T'=\pi TJ_2$, with entries
$$
            D'_{ij}=5^{-i}[y^i]T'y^j=D_{ij}-\mu_j D_{i2},
 \qquad \mu_j=\mu(y^j),\quad i,j\ge4.
$$
The new two seeds, written in the compressed coordinates, are
$$
            v'=\pi v,\qquad u'=\pi(T-\eta)y^2.
$$
Their coordinate $i$ is respectively $v_i$ and $5^iD_{i2}$. They come from vectors in $\ker\mu$ whose images under $\Psi$ lie in $A$ and $W$ respectively. In (6) for the compressed coordinates the map is $\Psi J_2$.

For $d\equiv6\bmod100$, $\mu_j$ is integral and $\mu_4\equiv D_{24}/D_{22}\equiv1\bmod5$. Thus $D'_{44}\equiv5\bmod25$ and $D'_{46}\equiv0\bmod5$. On
$$
             \langle y^4,5y^6,25y^8,25y^{10},\ldots\rangle
$$
the operator $T'/5^5$ reduces to the first column with unit first entry, by the row bounds. Both $v'/5^4$ and $u'/5^5$ have unit first coordinate by (8)–(9). This contradicts (6).

For $d\equiv24,63\bmod100$, the congruence of the normalized functional on $\mathcal L_1$ gives $\mu_4\in\mathbf Z_5$ and $5\mu_j\in\mathbf Z_5$ for $j\ge6$. The eigenfunctional equation gives
$$
 0=D_{2j}-\mu_jD_{22}+\sum_{i\ge4} 5^{i-2}\mu_i(D_{ij}-\mu_j D_{i2})
                                     \qquad (j\ge4).              \tag{10}
$$
In particular $\mu_4\equiv(D_{24}/5)/(D_{22}/5)\bmod5$.

For $d\equiv24\bmod100$, $D_{42}$ is divisible by five so all $D'_{4j}$ are integral and $D'_{44}$ is a unit. On $\langle y^4,5y^6,5y^8,\ldots\rangle$ the operator $T'/5^4$ reduces to the first diagonal entry only. Here the possible loss of one digit in the higher columns is compensated by the input scaling. The vectors $v'/5^4$ and $u'/5^5$ again have unit first coordinates and belong to the indicated lattice, giving the same contradiction.

## 6. The last congruence class

Here $d\equiv63\bmod100$. We have $\mu_4\equiv3\bmod5$, and $\mu_6$ is integral by (10) since $D_{26}\equiv0\bmod5$ and $D_{22}/5$ is a unit. Dividing $\mu(v)=0$ by $25$ now gives
$$
                     Q_2+25\mu_4 Q_4\equiv0\bmod125 .
$$
For $d=63,163,263,363,463$ modulo 500 the values of $Q_2$ modulo 125 are respectively $100,25,75,0,50$. Since $Q_4\equiv4\bmod5$, only $d\equiv263\bmod500$ remains.

We give the small rows needed here with their individual precisions. Formula (7) gives
$$
\begin{array}{c|rrrr|l}
  &2&4&6&8&\text{modulus}\\\hline
 2&40&20&35&13&125\\
 4&19&22&6&0&25\\
 6&1&13&0&19&25\\
 8&3&19&8&0&25
\end{array}                                                       \tag{11}
$$
The higher precision for row two uses $Q_2\equiv0\bmod5$. In (10) at $j=4$ the term of index four already vanishes modulo 125 since $D_{44}-\mu_4D_{42}\equiv0\bmod5$. At $j=6$ we divide by five, using integrality of $\mu_6$. At $j=8$ we reduce directly modulo five. The results are
$$
                 \mu_4\equiv13\bmod25,\qquad
                 \mu_6\equiv4\bmod5,\qquad 5\mu_8\equiv1\bmod5.
$$
Consequently $D'_{44},D'_{64}\equiv0\bmod25$, $D'_{46}\equiv0\bmod5$, $D'_{84}\equiv5\bmod25$, and $5D'_{48},D'_{66},D'_{86}\equiv1\bmod5$.

Use the lattice
$$
        \mathcal L_3=\langle y^4,5y^6,5^3y^8,5^4 y^{10},5^4 y^{12},\ldots\rangle .
$$
The operator $T'/5^6$ is integral there. Its reduction is zero outside the first four rows and first three columns, with the upper left three-by-three block
$$
                         \begin{pmatrix}
                           x&b&1\\
                           0&1&0\\
                           1&1&0
                         \end{pmatrix}.                         \tag{12}
$$
Indeed the possible single-digit losses in columns of degree at least eight are absorbed by the scalings. Row ten may receive a nonzero entry from the first column. The first three rows evolve independently. This matrix has stable image of dimension three because the displayed block is invertible and all later columns vanish. The seeds $v'/5^4$ and $u'/5^4$ both reduce to nonzero multiples of the first basis vector since $Q_4,D_{42}\equiv4\bmod5$. Each projects to a cyclic span of dimension at least two in the stable image. In the first three coordinates the first vector and its image under (12) are independent for every $x,b$, and invertibility preserves that independence. This violates (6) since $2+2>3$, finishing the contradiction for $d\ge7$.

## 7. Orders below seven

The large-prime part of geometric descent applies for $3\le d\le5$. For $d=6$ we can argue directly. The case $r\le2$ follows from (4). If $r\ge3$, geometric descent tested on each integral coefficient functional yields $\operatorname{ord}(Y_s)\ge rs-O(1)$ with a uniform constant. The operator $T/25$ still has the rank-one stable image of §5, and $\mu(v)=0$ follows here from this asymptotic bound alone. Indeed if $\mu(v)\ne0$, then $Y_s^+$ has order $2(s-1)+v_5(\mu(v))$ for all sufficiently large $s$, as follows by iterating $T/25$ on the complement of its stable projection, where it contracts by at least five. The error in (4) has strictly higher order for large $s$, since each fixed earlier term grows with slope six and every later term gains four digits per step. This is impossible.

The rows through degree four in the $d\equiv6\bmod100$ case of (9) are still valid with the displayed precisions at $d=6$ by (7). Thus $v'\in5^4\langle y^4,5y^6,25y^8,\ldots\rangle$ and $T'/5^5$ preserves the indicated lattice. Hence $Y_s^+\in5^{5s-1}\mathcal O_+$, with normalized reduction a multiple of $y^4-y^2$ since $\mu_4\equiv1\bmod5$ and $\lambda(y^4-y^2)\equiv0\bmod5$. For $n$ with $A_n$ a unit its last digit is $0,1,2$ and $y=n+1/4$ reduces to $-1,0,1$. Thus $\mathcal L_N$ gains the missing digit on this particular remainder for every $N$. The tail of (4) already has order at least $5s$. This proves (1) since $r\le d-1=5$.

These arguments use the original digit transfer and an actual geometric factor in the given realization. The finite residue computations describe necessary actions on the same two orbits. They do not assert that a geometric summand can be reconstructed from a congruence class.

## 8. Arithmetic reproduction

Run **python -B five_half_rows.py** with assertions enabled. The tables are in [five_half_rows.txt](five_half_rows.txt). The second implementation within that script interpolates the original weights by evaluating the ratios
$$
 \left(\frac{\binom{2(5n+j)}{5n+j}}{4^{5n+j}}
       \frac{4^n}{\binom{2n}{n}}\right)^d
$$
at integers $0\le n<12$, with $0\le j<5$. The coefficients of $U$ beyond degree 11 vanish modulo $5^{12}$. Reduction by the monic polynomial of the nodes preserves integrality, so ordinary interpolation yields the low coefficients to that precision. It uses two guard digits for the denominator of $11!$. Taking the even centered rows performs the projection defining $C$. For the independent estimate of $\lambda(y^j)$ it uses $(Cy^j)(0)/(C1)(0)$ in the centered coordinate, valid modulo 25 by the row estimates. The same computation checks the order-six small rows actually used in §7. The calculations have not been formally verified.
