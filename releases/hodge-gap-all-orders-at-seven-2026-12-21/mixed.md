# A row rank test at odd primes and mixed lists at seven

This note uses the [geometric and ordinary hypotheses](../hodge-gap-ternary-reflection-2026-12-20/README.md) §1 at \(+1\) and the [digit transfer and comparison](../hodge-gap-descent-at-one-2026-12-20/descent.md), §§1–3. Upper parameters in \((0,1)\) are complete primitive rational orbits, all denominators are prime to \(p\), and the lower parameters are one. We assume an actual stable extreme subspace \(A\) containing \(1\) with its induced filtration, the opposite flag pairing and the stated weak admissibility and polarization. Let \(r\) be its first positive Hodge degree.

**Theorem.** Take \(p=7,\ d>50\) with no deletions and at least one orbit other than \(1/2\). If \(r\ge3\), then for every \(N,s\ge1\)
\[
                    v_7(F(N7^s)-\gamma F(N7^{s-1}))\ge rs .
\]
In fact \(r\ge7\) requires all three retained multiplicities \(k,x,y\) of §2 to be divisible by seven. The repeated case gives the full conclusion at every gap. The all-half case is in [half.md](half.md). The earlier [bounded-order theorem](../hodge-gap-projection-at-one-2026-12-20/README.md) applies at seven for \(d\le50\). This note leaves the nonrepeated mixed case of gap two separate.

## 1. Propagating the complementary space by row rank

Work first at any odd \(p\). On \(\mathcal O=\mathbf Z_p\langle z\rangle\), let \(U\) be the digit operator, \(\lambda U=\gamma\lambda,\ \lambda(1)=1\) its normalized integral unit functional, \(Jg=g-\lambda(g)\), \(cg=g-g(0)\), \(Z=z\mathcal O\). Existence of \(\lambda\) follows by normalized dual iteration since \(U\) has constant image modulo \(p\) and \(F(p)\) is a unit. Set
\[
 T=cUJ,\quad v=cU1,\quad q_{ij}=p^{-i}[z^i]Uz^j\bmod p,\qquad
 C_{ij}=p^{-i}[z^i]Tz^j\bmod p=q_{ij}-q_{i0}q_{0j}/q_{00}\quad (i,j\ge1).
\]
Row \(i\) is divisible by \(p^i\). The map \(\Psi=\Pi UJ\) on \(Z\otimes\mathbf Q_p\) satisfies
\[
 \Psi T=B\Psi,\quad \Psi z^j=BJz^j\quad(1\le j<d-1),\quad
 \Psi(Z\otimes\mathbf Q_p)=H_0:=H\cap\ker\lambda.
\]
Indeed \(\lambda\mathcal D=0\) by iterating digit telescoping. On the finite space \(H\) this gives \(\lambda B=\gamma\lambda\). Smoothing and the block identities of descent (3) give \(\Pi U^2=B\Pi U\), and \(JT=UJ\). The vectors \(Jz^j\) in the displayed range span \(H_0\), and \(B\) is invertible there. Put \(W=A^\perp\) in the pure part, and \(g=\lfloor(d-1)/2\rfloor\). The unit root is simple and on \(A\), so \(W\subset H_0\). The opposite flag pairing implies \(Jz^j\in W\) for \(1\le j<\min(r,g)\), as in [the stable-image argument](../hodge-gap-all-orders-at-five-2026-12-21/shared-line.md).

**Row rank lemma.** Fix \(2\le R\le\min(r,g)\) and \(n\ge R-1\) with \(n+1<d\). Suppose that for every \(j=R,\ldots,n\),
\[
                \operatorname{rank} C_{\{R,\ldots,j\},\{1,\ldots,j-1\}}
                       =j-R+1.                                      \tag{1}
\]
Then every positive slope of \(B\) on \(A\) is at least \(n+1\).

To prove this, construct \(w_i\in Z\cap\Psi^{-1}W\) with
\[
              w_i=z^i+\sum_{t>i}p^{t-i}b_{ti}z^t,\qquad b_{ti}\in\mathbf Z_p
\]
for all \(1\le i\le n\). Use \(w_i=z^i\) through \(i=R-1\). Suppose the vectors through \(j-1\) are available. In rows \(R,\ldots,j\) the columns \(Tw_i\) after row normalization reduce to (1) since \(w_i\equiv z^i\bmod p\). A unit full minor permits an integral linear combination whose normalized rows are **exactly** zero on \(R,\ldots,j-1\) and one at \(j\). Subtract the actual lower coefficients in degrees \(1,\ldots,R-1\) using the original monomials. Division by \(p^j\) gives \(w_j\) with the claimed tails. All steps stay in the rational preimage of \(W\) by stability.

For any \(f\in Z\), eliminate the first \(n\) coefficients of \(Tf\) successively by subtracting integral multiples of \(p^i w_i\). The tail bounds preserve all later row divisibilities. Thus
\[
                   TZ\subset \Psi^{-1}W+p^{n+1}Z.
\]
The image of \(Z\) in \(H_0/W\) under \(\Psi\) is a full lattice, by boundedness and the spanning assertion. On this lattice \(B\) is divisible by \(p^{n+1}\). The positive part \(A\cap H_0\) injects into \(H_0/W\), proving the lemma. This avoids estimating any denominator of an orthogonal projection.

**Consequence for cofactors.** Write \(m_i=\det(q_{uv})_{0\le u,v\le i}\) and \(Y_s=(U^s-\gamma U^{s-1})1\) for \(s\ge1\). Let \(H_*\) be any established lower bound on positive slopes on \(A\) with \(H_*<d\). Initially one may take \(r\), and (1) permits \(n+1\). Whenever \(m_i\ne0\), for any integer \(1\le t\le H_*\) one has
\[
 \operatorname{ord}Y_s\ \ge\
    ts-\binom t2+\max\{0,ti-i(i+1)/2\}.                          \tag{2}
\]
Here \(\operatorname{ord}\) denotes minimum coefficient valuation. Indeed the leading principal minor realizes the row polygon at index \(i+1\), all other principal minors there costing more. Including the unit root, the first \(i+1\) slopes sum to \(i(i+1)/2\). Their total positive-slope saving \(\sum (t-\alpha)_+\) is at least the indicated maximum. Only slopes below \(t\) contribute, and these all occur on \(H/A\). In descent (4)–(6) the integral output can be any coefficient functional. The unrestricted cofactor has Gauss order at least \(-\binom t2\) at scale \(t\) by the positive-row bound. Division by \(P_{H/A}\) is entire and gives this saving by multiplicativity of the Gauss norm. The remaining determinant with the unit root removed is integral with constant one at that scale, so its formal inverse preserves the bound.

In particular \(m_{t-1}\ne0\) or \(m_t\ne0\) gives \(ts\) without loss. Put \(X_s=U^s1,\ f_s=X_s/X_s(0)\) with \(f_0=1\). Since \(X_s(0)\) is a unit,
\[
              X_s(0)(f_s-f_{s-1})=Y_s-f_{s-1}Y_s(0).              \tag{3}
\]
Every lower bound in (2) applies also to the left-hand normalized differences.

## 2. The low rows at seven

An orbit of denominator \(m>7\) would include \(7/m\). Thus with no deletions all orbit denominators lie in \(2,\ldots,6\). Let the multiplicities of those orbits be \(k,n_3,n_4,n_5,n_6\) and write
\[
       x=n_4+n_5+n_6,\qquad y=n_3+n_5 .
\]
The residue counts at \(2,6\) are both \(x\), at \(3,5\) both \(y\), and at \(4\) equal \(k\). In particular \(d=k+2x+2y\) and \(x+y>0\).

Let \(P_a(Z)=\prod_{i=1}^{a-1}(1+Z/i)\) and \(D=P_4^k(P_2P_6)^x(P_3P_5)^y\) over \(\mathbf F_7\). The normalized columns equal
\[
          \sum_{i\ge0} q_{ij}X^i
          =(1-X^6)^{-d/2}\sum_{b=0}^6 D(X+b)(X+b)^j               \tag{4}
\]
by the digit product of descent (8). Through degree six any translated unit has 42nd power one. If \(x\ge7\), only digits zero and one contribute and their constants are \(1,c=4^k5^x\bmod7\). Hence \(k,x,y\bmod7\) and \(c\) suffice, represented by \(0\le k,y<7,\ 7\le x<49\), as \(5\) generates \(\mathbf F_7^\times\). If \(x<7\) and \(y\ge7\), only digits \(0,1,2\) contribute. The constants of \(P_3P_5\) there are \(1,1,-1\). Use \(x\) fixed and \(0\le k<42,\ 7\le y<21\). When \(x,y<7\), \(d>50\) forces \(k>26\), so only \(0,1,2,3\) contribute. Fix \(x,y\) and represent \(k\) by \(7,\ldots,48\). These representatives are used for (4) through degree six only.

First suppose some multiplicity among \(k,x,y\) is nonzero modulo seven. Put \(R=\min(7,r)\), \(R\ge3\). Compute the largest \(n\le6\) for which (1) holds, and \(H_*=n+1\). Write \(f\) for the least positive \(i\le6\) with \(q_{i0}\ne0\). The [finite check](mixed_scan.py) finds \(f\) always exists on ordinary nonrepeated representatives. As \(Y_1\) has unchanged positive rows, \(\operatorname{ord}Y_1\le f\).

For each unit minor \(m_i\), \(0\le i\le6\), use \(t=\min(i+1,H_*)\) in (2). A valid first-layer lower bound from that minor is
\[
  D_i=\begin{cases}
       i+1,&i<H_*,\\
       H_*-\binom{i-H_*+1}{2},&i\ge H_*.
      \end{cases}
\]
If some \(D_i\ge R\), then (2) gives \(Rs\) for every \(s\). If \(r>7\) this instead gives a contradiction already at \(s=1\), since \(f\le6\). If some \(D_i>f\) the same contradiction applies. The numbers of remaining representatives for \(R=3,4,5,6,7\) are respectively \(8,8,10,10,10\). Only the two classes below have \(x\ge7\) or \(y\ge7\). All recorded tuples in this section refer to the preceding residue representatives.

* At \((k,x,y)=(4,45,3)\) we have \(H_*\ge4,\ m_6\ne0,\ q_{10}C_{31}\ne0\). Formula (2) at \(t=4,\ s=2\) gives order at least five. But \(v/7\equiv q_{10}z\bmod7\) and \(cY_2=Tv\) has cubic coefficient \(7^4 q_{10} C_{31}\bmod7^5\), a contradiction.
* At \((3,7,6)\) we have \(R\ge5\), \(q_{40}=6\), and the original counts obey \(k=3,x=0,y=6\bmod7\), \(4^k5^x=5\bmod7\). Apply (1) again starting at \(R=5\), now through degree ten. Through this degree unit factors after removal of their constants depend only on multiplicities modulo 49, and the prefactor in (4) needs only \(d\bmod7\). If \(x\ge14\), only digits zero and one contribute, with fixed constants, so use \((k,x,y)=(3+42a,301+42b,6+42c)\) with \(0\le a,b,c<7\). If \(x=7\), digit two can contribute. All higher digits vanish since \(x+y\ge13\). We have \(k\equiv0\bmod3\) from \(4^k=1\), and \(P_3P_5\) at two has constant \(-1\). Use \((k,x,y)=(3+21a,7,6+7c)\) with \(0\le a,c<14\). In these two runs the first unit \(m_i\) for \(7\le i\le10\) has distribution

| original \(x\) | \(i=7\) | \(i=8\) | \(i=9\) | \(i=10\) |
|---|---:|---:|---:|---:|
| \(\ge14\) | 294 | 49 | 0 | 0 |
| \(7\) | 168 | 14 | 0 | 14 |

In every case (1) holds through that \(i\). Therefore \(t=i+1\) in (2) gives \(\operatorname{ord}Y_1\ge i+1\), contrary to \(q_{40}\ne0\).

## 3. Small pair counts and a single remaining variable

In the other cases use the following table. The column \(H\) is a common lower bound on \(H_*\) over all residual thresholds at that tuple. The listed \(m\) satisfies \(m_m\ne0\). The last column lists an eliminating layer for each split, ordered first by increasing \(n_5\), then by increasing \(n_6\).

| \(k_0\) | \(x\) | \(y\) | \(m\) | \(H\) | layers |
|---:|---:|---:|---:|---:|---|
|43|3|0|0|3|4,3,7,5|
|44|0|1|1|5|4|
|44|0|2|2|5|2|
|44|1|0|1|5|4,4|
|44|2|1|0|3|3,3,3,3,3|
|45|0|1|0|3|7|
|45|0|3|0|3|4|
|47|0|1|0|3|5|
|48|0|1|3|5|1|
|48|1|0|3|5|1,1|

Write \(k=k_0+42j\) with \(j\ge0\). For each layer \(s\) put \(t=\min(H,m+s)\), \(D_s=ts-\binom{t-m}{2}\). By (2)–(3), \(f_s-f_{s-1}\) must vanish modulo \(7^{D_s}\). The largest precision tested is \(D_s=18\). Digits four and higher have weight of order at least \(k\ge43\) and may be omitted. On each remaining digit, the half weight in the scaled variable is a unit constant modulo seven, hence raising it to the 42nd power gives one modulo 49.

Consequently the shortened differences modulo \(7^{D_s}\) are integer-valued polynomials of degree at most \(b=\lfloor(D_s-1)/2\rfloor\) in \(j\). Indeed each term of index \(i\) in the binomial expansion gains at least \(2i\) digits. Products preserve this estimate in the binomial basis by integral finite differences, and unit normalizations do so by geometric expansion about \(j=0\). This applies to a composition along an entire digit word. Only coefficient indices below \(D_s\) matter by row divisibility.

The [digit calculation](mixed_digits.py) recovers each individual scaled weight from exact rational ratios at \(0,\ldots,D_s-1\). Above that degree the coefficients vanish at precision \(D_s\). The remainder modulo the monic polynomial of the nodes preserves divisibility. Using \(v_7((D_s-1)!)\) guard digits in Lagrange interpolation covers the node denominators. The program computes the normalized differences at \(j=0,\ldots,b\) for the shortened operator. It then uses forward differences in the binomial basis throughout.

To check a progression \(j=l+v j'\), evaluate each polynomial at \(j'=0,\ldots,b\). If all values of all equations vanish, the entire progression survives. If one equation has constant nonzero leading residue after dividing by the minimum power of seven of its sampled values, the progression is impossible by the same forward differences. Otherwise split into the seven next digits. This is exhaustive: once \(v\) is a multiple of \(7^{D_s+v_7(b!)}\), all polynomial values are constant modulo \(7^{D_s}\) on the progression. The [recorded computation](mixed_scan.txt) finds no survivors at the indicated individual layers for all 19 splits. This proves the nonrepeated part.

## 4. Repeated multiplicities and all larger gaps

Let \(e=\min(v_7(k),v_7(x),v_7(y))\ge1\), with \(v_7(0)=+\infty\), and \(L=7^e\). For every digit the unscaled weight modulo seven belongs to \(\mathbf F_7[[X^L]]\) by (4) and Frobenius. In rows and columns \(0,\ldots,L-1\) the normalized matrix is upper triangular with diagonal \(q_{00}\). Thus every \(m_i\) for \(i<L\) is a unit. If \(r\le L\) use (2) at \(t=r,\ i=r-1\). To exclude \(r>L\), assume it holds. Then
\[
                  \operatorname{ord}Y_1\ge L,\qquad
                  \operatorname{ord}Y_2\ge2L+1                       \tag{5}
\]
using \(i=L-1,\ t=L,L+1\), respectively.

Let \(V(X)\) denote the unscaled sum of the digit weights, \(V(7z)=U1\). Only its positive coefficients are tested. Let \(\ell_{m,b}\) denote the formal logarithm of the unscaled weight of the orbit of denominator \(m\) on digit \(b\), divided by its own constant before taking the logarithm. Use this notation only on unit digits. Degrees one through five are integral. The aggregate logarithms are linear combinations with the multiplicities, and exponentiation through these degrees has unit denominators.

If \(x=0\), only the half and the orbit of denominator three occur. Only digits \(0,1,2\) matter in degrees up to three modulo \(7^{e+1}\), since the other weights lie in \((7,X)^y\) with \(y\ge7^e\). Their constants reduce to \(1,c=4^k,t=3^k6^y\), with \(t=\pm c\). The degree-two and degree-three rows of the logarithm matrices for the two columns \(2,3\) on these three digits are
\[
 \begin{pmatrix}0&0\\5&6\end{pmatrix},\qquad
 \begin{pmatrix}2&5\\5&0\end{pmatrix},\qquad
 \begin{pmatrix}2&1\\2&4\end{pmatrix}\pmod7 .
\]
The determinant of their sum weighted by \(1,c,t\) is \(c(1+2c)\ne0\) since \(c\in\{1,2,4\}\). Nonlinear exponential terms vanish modulo \(7^{e+1}\), so some coefficient in degrees two or three has order exactly \(e\). Hence \(\operatorname{ord}Y_1\le e+3<L\).

Now let \(x>0\) and write
\[
   Z_0=(k,y,x,7n_5,7n_6)^t,\qquad
   f=\min(e,1+v_7(n_5),1+v_7(n_6)).
\]
For \(b=0,1\) let \(M_b\) have rows of degrees \(1,\ldots,5\) and columns
\[
 \ell_{2,b},\quad\ell_{3,b},\quad\ell_{4,b},\quad
 (\ell_{5,b}-\ell_{3,b}-\ell_{4,b})/7,\quad
 (\ell_{6,b}-\ell_{4,b})/7.
\]
The last two columns are integral by the equality of the corresponding residue products modulo seven. The two-digit contribution through degree five is
\(\exp(M_0Z_0)+c\exp(M_1 Z_0)\), writing vectors as series without constant term. Here \(c\) is the exact aggregate constant on digit one, reducing to \(4^k5^x\bmod7\). Ordinarity gives \(c\bmod7\in\{1,2,3,4,5\}\). By exact digit interpolation through degree five modulo \(7^3\), the [arithmetic check](mixed_digits.py) gives
\[
 M_0\equiv\begin{pmatrix}
 10&17&30&43&8\\0&0&0&0&0\\5&20&45&5&15\\0&0&0&0&0\\32&11&27&43&12
 \end{pmatrix},\qquad
 M_1\equiv\begin{pmatrix}
 11&44&17&39&5\\23&26&3&47&6\\40&7&35&48&6\\33&41&8&13&9\\48&1&31&8&12
 \end{pmatrix}\pmod{49}.
\]
For \(J_i=M_0+iM_1\) the determinants for \(i=1,\ldots,5\) are \(42,8,39,17,15\bmod49\). For \(J_1\) a right kernel generator and a left kernel generator modulo seven are
\[
       v_0=(1,-1,1,0,0)^t,\qquad h_0=(1,2,1,6,4).
\]

Suppose \(f\ge2\). Digits two and higher belong to \((7,X)^x\), so vanish through degree five modulo \(7^{f+2}\), since \(x\ge7^e\). The nonlinear terms also vanish at this precision. All five multiplicities are divisible by seven, so \(c\equiv1\bmod7\) implies \(c\equiv1\bmod49\). Therefore \(\det(M_0+cM_1)\) has order at most one. The adjugate shows that some coefficient of \(V\) through degree five has valuation at most \(f+1\), whence \(\operatorname{ord}Y_1\le f+6<L\).

Suppose instead \(f=1\). The first five positive coefficients of \(V\) vanish modulo 49 by (5). Digits beyond one and nonlinear terms vanish at this precision since \(x\ge7\). Thus \(c\equiv1\bmod7\) and \(Z_0/7\equiv K v_0\bmod7\) for \(K\ne0\). In particular \(e=1,\ L=7\), and all five counts are divisible by seven, giving \(c\equiv1\bmod49\).

Put \(g_1=v/7^7\). Its reduction has degree at most seven. Since \(Tg_1=(Y_2-Y_2(0))/7^7\in7^8 Z\), the first six normalized rows kill \(\bar g_1\). Column seven there is zero because \((X+b)^7\equiv X^7+b\) and the weights are series in \(X^7\). The first six-square is invertible. Thus **all coefficients in degrees one through six of \(g_1\) vanish modulo seven**, regardless of its seventh coordinate. This distinction matters for \(x=7\), when digit two can contribute to \(q_{70}\). In particular the first five positive coefficients of \(V\) vanish modulo \(7^3\).

Now the digits beyond one vanish through degree five modulo \(7^3\) as well. This holds immediately for \(x\ge14\). If \(x=7\), all orbit counts are multiples of seven, so each omitted weight is a seventh power with nonunit base constant. In degrees one through five the binomial coefficient supplies the additional digit. Divide the exponential expansion by 49 in the positive degrees and apply \(h_0\). The linear part gives \(3K\bmod7\), since \(h_0 J_1 v_0\equiv21\bmod49\). The two first-order logarithms after division by seven are opposite modulo seven. The quadratic contribution is \(K^2 h_0 [ (2X+2X^3+6X^5)^2]_{1:5}=0\bmod7\), since \(M_0 v_0\equiv(2,0,2,0,6)^t\bmod7\). Higher powers vanish. This forces \(3K=0\bmod7\), a contradiction.

Hence \(r\le L\) in all repeated mixed cases. Equation (2) now gives \(\operatorname{ord}Y_s\ge rs\). Finally \(\mathcal L_NY_s=F(N7^s)-\gamma F(N7^{s-1})\) with integral \(\mathcal L_N\) for every \(N\). This proves the theorem.

**Reproduction.** Run “python -B mixed_scan.py” here with Python 3.9 or later and assertions enabled. The script and [mixed_digits.py](mixed_digits.py) use the standard library. The output is [mixed_scan.txt](mixed_scan.txt). The proof uses the stated geometric assumptions and the previous bounded-order theorem. There is no claim of formal verification.
