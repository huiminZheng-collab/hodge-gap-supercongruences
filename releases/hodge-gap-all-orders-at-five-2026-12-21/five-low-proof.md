# Quinary low rows for three and four deletions

Assume the realization, ordinary unit root and extreme factor hypotheses of [the descent note](../hodge-gap-descent-at-one-2026-12-20/descent.md), with argument $+1$ and $p=5$. The upper residues $0,1,2,3,4$ have multiplicities $a,a,t,k,t$. Here $k$ counts **all** residue-three entries. Let $x_2,x_3,x_4$ denote the multiplicities of the free orbits of denominators $2,3,4$. Write $\nu$ for the $a$ entries of residue zero. The retained parameters are all except $\nu,1-\nu$.

**Proposition.** For $a=3,4$ one has $v_5(E_{N,s})\ge rs$ for every positive multiplier and layer. The proof includes finite arithmetic checks. It also proves the assertion for $a=2,t=0$.

## 1. Consequences of the cofactor

Use $e$ for evaluation at zero, $cf=f-ef$, $Jg=g-\lambda(g)$ on $Z=z\mathbf Z_5\langle z\rangle$, $T=cUJ$ and $v=cU1$. Then $Y_s=(U^s-\gamma U^{s-1})1=JT^{s-1}v$ for $s\ge1$ has the same Gauss order as $cY_s$. For $1\le R\le r$ let $\ell_R$ denote the negative Gauss valuation of $P_{H/A}(u/5^R)$. The proof in descent.md §§3,5 applies to all integral continuous output functionals. With $\mathscr A(u)=\det(1-uU)$ and $H_j=j(j+1)/2$ it gives
$$
 \operatorname{ord} Y_s\ge Rs-\binom R2+\ell_R,\qquad
 v_5([u^{j+1}]\mathscr A)\ge Rj-\ell_R.                             \tag{1}
$$
The second inequality uses that the negative Gauss valuation of $\mathscr A(u/5^R)$ is $R+\ell_R$.

Put $D_{ij}=5^{-i}[z^i]Uz^j$ for $i,j\ge0$ and $q_{ij}=D_{ij}\bmod5$. The first $a$ rows modulo five are triangular with diagonal one, since positive digits vanish to order at least $a$ in the unscaled variable modulo five. Thus the first $a$ slopes are $0,\ldots,a-1$. For $a\le R\le r$ put $\xi_R=\ell_R-\sum_{i=1}^{a-1}(R-i)\ge0$, since slopes $1,\ldots,a-1$ are absent from the extreme factor. Then
$$
 \operatorname{ord}Y_s\ge Rs-\binom{R-a+1}2+\xi_R,\qquad
 v_5([u^{j+1}]\mathscr A)-H_j\ge\sum_{i=a}^j(R-i)-\xi_R
 \quad(j\ge a).                                                   \tag{2}
$$
The [tail argument](../hodge-gap-descent-at-one-2026-12-20/challenge/small-extension.md) §4 recovers a deficit at most $a$. In its notation $m_0=a$ and (2) gives $K\le\binom{r-a+1}2$ when $r\ge a$. For $r\le a$ the [centered-iterate result](../hodge-gap-all-orders-at-three-2026-12-21/jordan-and-iterates.md) §1 suffices. Thus it remains to handle $r\ge a+3$ for $a=3,4$, and $r\ge4$ for $a=2$.

Let $M_j=(q_{ih})_{1\le i,h\le j}$. If $\det M_j\ne0$, the coefficient of degree $j+1$ of $\mathscr A$ attains the row bound $H_j$, because row zero is $(1,0,\ldots)$ modulo five. Thus $r\ge j+1$ forces $\operatorname{ord}Y_1\ge j+1$ by (1) with $R=j+1$. In particular $q_{10},\ldots,q_{j0}$ vanish. Likewise if $r=j$, formula (1) gives $\operatorname{ord}Y_s\ge js$.

## 2. Zero $t$ and the first screen

For $2\le a\le4$ the [orbit enumeration](quinary_moments.py) in [the preceding note](quinary-gap.md) covers every required nonfree denominator. Only $6,12$ have $t=0$ among the positive-cost types of cost at most four, each of cost one. Choose $j$ copies of denominator $12$ and $a-j$ of denominator $6$. The only remaining multiplicity is $x_2$ and $k=2j+x_2$.

For $a=3,4$, assume $r\ge a$. Test $w_i(5z)\equiv0\bmod5^{a(i+1)}$ for $w_i=(cU)^i1$, $i=1,2,3$, $z=1,\ldots,5$, using (1) of the preceding note. For $a=2$, assume $r\ge4$ and test $f_i-f_{i-1}\equiv0\bmod5^{4i-3}$ at the same five arguments $z$, $i=2,3,4$, where $f_i=U^i1/e(U^i1)$. This follows from (2) since $f_i-f_{i-1}=(Y_i-f_{i-1}eY_i)/e(U^i1)$.

For final precision $W$, test the full operator at all $x_2\ge0$ with $x_2+2j<W-a$ and otherwise omit digits three and four, whose valuations are at least $a+k$. On the three retained digits all half factors are units, constant modulo five. In the zeroth digit the single half has expansion $1+5\cdot4z\bmod25$ by the harmonic sum $1+1/2$.

When the exponent changes by $\delta=4d5^l$, the first centered difference changes by $5^{l+1}dz\bmod5^{l+2}$, and the $i$th centered iterate by $5^{l+i}dz\bmod5^{l+i+1}$. On $Z$ the centered map is $g\mapsto5z[z]g\bmod25$, and the operator change on $Z$ is divisible by $5^{l+2}$. For clarity, put $R_U(f)=Uf/e(Uf)$. The same variation formula holds for $\Delta_i=f_i-f_{i-1}$ because
$$
 \Delta_{i+1}=\frac{cU\Delta_i-cf_i\,e(U\Delta_i)}{e(Uf_i)} .
$$
Indeed $\Delta_1$ has the stated leading variation by evaluating $R_U(1)$, and $\operatorname{ord}\Delta_i\ge i$ by contraction. The displayed linear operator on $\Delta_i$ reduces to $5z[z]$ modulo 25. Its change on $Z$ under the exponent shift has order at least $l+2$: the normalized inputs change by order at least $l+1$ by contraction, $eU$ on $Z$ has order at least two, and varying the denominator by order $l+1$ multiplies a numerator operator already of order one. This proves the variation by induction. Evaluation of the centered iterates at $5z$ gains a further digit. Thus checking the five next lifts at every step covers all high exponents. The [centered test](five_zero_t.py) and [two-deletion test](five_zero_two.py) leave no class at the final depth, including the finite small exponents.

For $t\ge1$ use descent.md (8) with $d=2a+2t+k$,
$$
 q_{ij}=[X^i]\,(1-X^4)^{-d/2}\sum_{b=0}^4 D_0(X+b)(X+b)^j,\qquad
 D_0(X)=\prod_{h=1}^4(1+X/h)^{n_h},\quad
 (n_1,n_2,n_3,n_4)=(a+2t+k,a+t+k,a+t,a).
$$
The [screen](five_rows.py) requires $q_{i0}=0$ through $i<a$ for $i>0$ and applies the principal-minor test through $j=a+2$, using the seed entries only through degree four. Here assume $r\ge a+3$. Use representatives $0,1,2$ exactly and $3,\ldots,22$ for larger counts modulo 20. Indeed after removing the leading triangular block, the zero digit in the minors needs only degrees through two, and positive digits contribute $X^a$. A translated unit has twentieth power one modulo $X^5$. Extra zeros beyond degree two need no further count at the positive digits. The additional sixth minor when $a=3$ below needs degrees through three after the same reduction, and digits two and later already vanish there since $t\ge4$.

Both $a=3,4$ leave the following primary classes $(t,k)$,
$$
        (5,5),(10,0),(10,20),(15,15),(20,10).
$$
They have $t\ge5$, $t\equiv k\equiv0\bmod5$ and $t+k\equiv2\bmod4$. At $a=3$ there are four additional classes
$$
        (4,8),(9,3),(14,18),(19,13).                              \tag{3}
$$
All four have $\det M_6\ne0$, proving the desired conclusion at $r=6$.

## 3. The secondary classes

If $r\ge7$ in (3), then $v\equiv0\bmod5^7$. Use the scaled $P(z)=\phi_0(5z)$ and $Q_b,C,L_i,H$ of the preceding quinary note. Digits $b\ge2$ cost at least $3+t\ge7$. Thus every nonconstant coefficient of $\log U1$ vanishes modulo $5^7$. Write $Q_i^*=[z^i]Q_1$ and $h_i=5^{-3}[z^i]H$. The odd logarithm calculation and expansion of $\log(1+5^3Q_1)$ give
$$
 C\equiv0\bmod25,\quad Q_2^*=Q_4^*=Q_6^*=0\bmod125,\quad
 Q_5^*+h_5L_5=0\bmod125,\quad Q_3^*+h_3L_3=0\bmod25.
$$
Also $Q_1$ is a constant unit times
$$
 \Pi_*(z)(1+5z)^{-d}\prod_{\alpha\not\equiv0}(1+5z/\alpha),
 \qquad \Pi_*(z)=\prod_\nu(z+\nu/5).
$$
Since $k\equiv a\bmod5$, the factor following $\Pi_*$ is one modulo 25. Thus $[z^2]\Pi_*\equiv0\bmod25$, leaving seven nonfree lists.

[The secondary calculation](five_secondary.py) imposes the displayed conditions. For each class vary $x_2$ and $x_3+x_4$ modulo 100 subject to (3), and $x_3$ modulo 25. This fixes $Q_1\bmod125$ because normalized free units have constant term one and their other coefficients cost a factor of five. The constant terms have the same reduction at denominators three and four, so transferring 25 copies between them preserves their product modulo 125. The linear conditions modulo 25 are unchanged. For $L_5\bmod125$ every orbit contributes a multiple of five. The successive counts for the linear, even, fifth and third tests are $3500,200,40,0$.

## 4. A changed column on the primary classes

Assume the primary classes, $a=3,4$ and $r\ge a+3$. Let $\mu=\prod_{\rm retained}\alpha$, so $\mu\equiv3^{t+k}\equiv-1\bmod5$. Use the **unscaled** variable $X$ in normalized rows and put
$$
 \Pi(X)=\prod_\nu(X+\nu),\qquad
 G(X)=1+\prod_\nu\left(1-\frac{\nu^2}{(1+X)^2}\right)
              \prod_{\rm retained}\frac{X+\alpha}{X+1}.
$$
Write $\mathcal U f$ for the series with $Uf(z)=(\mathcal U f)(5z)$. Combining digits zero and one gives
$$
                 \mathcal U\Pi(X)=\phi_0(X)\Pi(X)G(X)                 \tag{4}
$$
up to higher digits whose row $i$ costs at least $a+t-i$ when this is positive. Indeed each deleted pair contributes $(X+\nu)(X+1-\nu)$ and its second input supplies $X+1+\nu$. Replacing column $a$ by $\Pi$ is a unit triangular change in any principal minor containing indices $0,\ldots,a$.

Modulo five one has $\phi_0(X)\equiv1\bmod X^5$ and $G(X)\equiv0\bmod X^5$. These follow by grouping the retained residues and using that $t,k$ are multiples of five. Digits $b\ge2$ are absent through degree $a+4$ modulo five. The initial seed has $q_{a0}=-1$, so $\operatorname{ord}Y_1=a$. Taking $R=a+2$ in (2) gives $\xi_R\le1$. Hence the Fredholm coefficients of degrees $a+2,a+3$ must have at least two digits above the row bound.

In the coefficient of degree $j+1$, the initial index set $0,\ldots,j$ gives the normalized leading determinant. Through one additional digit the only other set is $0,\ldots,j-1,j+1$. For $j=a+1,a+2$ both contain column $a$ and all earlier columns. The changed column of the latter determinant vanishes modulo five by (4). In the initial determinant it is divisible by five throughout. After division of that column by five its entries at indices $i<a$ vanish modulo five because $\Pi\equiv X^a\bmod5$. In rows $i=a,\ldots,j$ and columns $a+l$, $l\ge1$, the reduced entries are
$$
                    [X^{i-a}]\big(X^l-(1+X)^l\big).
$$
Thus the last row vanishes outside the changed column after the low block is eliminated. The other columns have consecutive leading entries $-1,-2,\ldots,-(j-a)$, all units. By (4), $[X]G$ and $[X^2]G$ vanish modulo 25. Equivalently
$$
 E_i=\sum_{\rm retained}(\alpha^{-i}-1)
       +\sum_\nu\big((1-\nu)^{-i}+(1+\nu)^{-i}-2\big)
      \equiv0\bmod25 \quad(i=1,2).                               \tag{5}
$$
This follows from the formal logarithmic derivative of $G-1$ in degrees below five.

Write $z_j=[z^j]\Pi_*(z)$. For $V_i=w_i/5^{ai}$ we have $[z^2]V_i\equiv0\bmod5^{a-2}$ and
$$
 V_2=c\left(P(z)\left(5^{-a}V_1(5z)+\sum_{b=1}^4 Q_b(z)V_1(5z+b)\right)\right).
$$
The bracket is integral. In its quadratic coefficient the positive-digit contribution vanishes modulo five by the first even condition on $Q_1$ and the factor of five in the shift. Consequently $[z^2]V_1\equiv0\bmod5^{a-1}$. Using (5), the even part of $P$, and expanding the product following $\Pi_*$ in §3 through the quadratic term gives
$$
         z_2+(-5a+25z_{a-1})z_1+25\binom{a+1}2 z_0
                    \equiv0\bmod5^{a-1}.                         \tag{6}
$$
Here the retained sum of inverse excesses vanishes modulo 25 by (5), and the deleted complements contribute $5z_{a-1}$ to it modulo 25. The quadratic coefficient uses the same calculation modulo five for inverse squares.

The [primary calculation](singular_five.py) starts from all 170 and 613 nonfree lists respectively. Equation (6) leaves eight and five. Impose $C\equiv0\bmod25$, $L_3\equiv0\bmod5$ when $a=4$, and (5). These depend only on $x_2,x_3+x_4\bmod25$ and $x_3\bmod5$, since denominators three and four have the same residues. Take all such choices consistent with $k,t\equiv0\bmod5$ and restore the constant phase of $\mu$ by $t+k\equiv2\bmod4$. Each row has one class left. In every class the calculation verifies
$$
      k\equiv t\equiv0\bmod25,\qquad \mu\equiv-1\bmod25,\qquad
      E_3\equiv E_4\equiv0\bmod25.                                 \tag{7}
$$
No free exponent bound is used. An exponent change by 25 preserves a unit modulo 125 up to its fourth-root-of-unity factor. For the product $\mu$ that factor is fixed by $t+k\bmod4$.

## 5. One more digit from the second transfer

By (7), $G$ vanishes modulo 25 through degree four. Both $G$ and $\phi_0-1$ vanish modulo five through degree 24, by grouping the factors with exponents $k,t$ now divisible by 25. Put $g=v/5^a$ and $b=Tg/5^a$. The centered-iterate result shows that $g,b\in Z$ and that their coefficients in degree $i<a$ have valuation at least $a-i$. Indeed $Tg,Tb$ are divisible by $5^a$ and $Tf\equiv P(z)f(5z)\bmod5^a$ on $Z$.

Writing $u=[z^a]g\equiv-1\bmod5$, one has
$$
               g\equiv u\Pi+5a z^{a+1}\pmod{25}.
$$
The higher rows follow from the row bounds and $q_{a+1,0}=a$. For the lower ones, only row $a-1$ requires proof. Its normalized output under $T$ on $g$ is $5[z^{a-1}]b\equiv0\bmod25$. The output on $\Pi$ for $U$ vanishes there modulo 25 by (4), and the normalization correction involving $\lambda(g)$ vanishes since $\lambda(Z)\subset5^a\mathbf Z_5$. The input $5az^{a+1}$ contributes zero there modulo 25. Since the normalized diagonal entry is a unit, the claimed congruence follows.

Equation (4) and $q_{a,a+1}=-1$ give $[z^a]b\equiv-5a\bmod25$. Since $a=3,4$, $\operatorname{ord}Y_2\le2a+1$. At $R=a+3$, (2) now gives $\xi_R\le1$. Thus the Fredholm coefficients at indices $j+1$ with $j=a+1,a+2,a+3$ need at least three extra digits above $H_j$. In fact the lower bounds in (2) are respectively four, five and five extra digits.

Repeat the column calculation of §4 through two additional digits. At one extra row weight the changed column is zero modulo 25 through $a+4$ by (4), (7). At two extra row weights both possible index sets contain column $a$ and all earlier columns when $j\ge a+2$, with largest index at most $a+5$. In these sets the changed column vanishes modulo five. When $j=a+1$ the two-extra-weight set omitting $a$ ends in columns $a+1,a+2$. Its reduced determinant is zero since the last row on these two columns vanishes and all earlier rows of index $<a$ vanish on them. Thus the initial determinant again suffices. Divide the changed column by 25. In row $a+i$, $1\le i\le3$, it reduces to $[X^i]G/25$ modulo five. Indeed terms using a lower coefficient of $\Pi$ gain one digit per index of decrease, and degrees four and five of $G$ are divisible by 25 and five respectively. Consequently
$$
                      E_1,E_2,E_3\equiv0\bmod125.                  \tag{8}
$$

For $a=4$ add $C\equiv0\bmod125$. For $a=3$ the linear coefficient of $w_1(5z)$ gives $C\equiv-25z_1\bmod125$, since the linear coefficient of $P$ is $-5C$ and $Q_1\equiv-\Pi_*\bmod5$. The [primary calculation](singular_five.py) takes every lift to $x_2,x_3+x_4\bmod125$ and $x_3\bmod25$. These determine all the required sums because the orbit contributions for three and four agree modulo five. No case survives for $a=4$. For $a=3$ there is one remaining row, $(9,14,18)$ with representative $(98,7,13)$ for the three free counts, where the split is determined only modulo 25.

## 6. The last row

Here $a=3$. All deductions about the third iterate below retain the hypothesis $r\ge6$. A representative of the congruence classes need not meet that hypothesis. See the [separate second-row contradiction](AUDIT.md) for another exclusion. The representative has $k=100,t=25$ before adjusting the fourth-root-of-unity part of the product. An example of free counts with the required phase is $(223,7,13)$. One has
$$
 \Pi_*(z)\equiv7+37z+30z^2+z^3\bmod125,\qquad
      \mu\equiv24,\quad G(0)\equiv50\bmod125 .
$$
In computing $\mu$ restore $t+k\equiv2\bmod4$. Changing the split by 25 between denominators three and four preserves $\mu\bmod125$, and changes by 125 in the other counts leave only the indicated phase. Equation (6)'s quadratic expression with its constant factor restored gives $[z^2]Q_1\equiv100\bmod125$ by direct multiplication. In fact the factor multiplying $\Pi_*$ has constant value $-1\bmod5$, and the quadratic expression is a multiple of 25. By the even part of $P$, $[z^2]g\equiv100\bmod125$ as well.

Write $g_j=[z^j]g$, $b_j=[z^j]b$. We claim
$$
 g\equiv g_3\Pi+g_4z^4+g_5z^5\bmod125,\qquad
 g_3\equiv-1,\quad g_4/5\equiv3,\quad g_5/25\equiv-6\bmod5.           \tag{9}
$$
The last congruences use $\phi_0\equiv1\bmod(5,X^6)$, the first digit reducing to $-X^3/(1+X)^3$. Both the first and second coefficients of $\Pi$ are divisible by 25. The second coefficient of $g_3\Pi$ agrees with $100\bmod125$. For the first, the normalized row one of $Tg$ equals $25 b_1$, zero modulo 125 by the low bound for $b$. The same row on $U\Pi$ vanishes modulo 125 by (4), while columns four and five of row one have valuation at least two. The $\lambda(g)$ correction vanishes at this precision. The diagonal unit in row one gives (9).

Now
$$
 b_3/5\equiv-3,\qquad b_4/125\equiv12\bmod5,\qquad
                  b_j\equiv0\bmod625\quad(j\ge5).                \tag{10}
$$
For the fourth row, $[X^4]\mathcal U\Pi\equiv0\bmod125$ by (4), (8). Also $D_{44}\equiv0\bmod25$. Indeed $X\Pi\equiv X^4\bmod25$ and the first two digits give
$$
 \mathcal U(z\Pi)=\phi_0(X)\Pi(X)\big((X+1)G(X)-1\big),
$$
whose fourth coefficient vanishes modulo 25 since $[X]\phi_0\equiv0\bmod25$. Thus only $g_5$ in (9) contributes to $b_4/125\bmod5$, with $q_{45}=-2$. For row five use $[X^5]\mathcal U\Pi\equiv0\bmod25$ and $q_{54}=0$. For row six use $q_{63}=0$. The later rows follow from the row bounds. This proves (10).

Put $d'=Tb/125$. By (2) at $R=6$ and $s=3$, $d'$ is divisible by 125. We obtain
$$
             b\equiv b_3\Pi+b_4z^4\bmod625.                       \tag{11}
$$
To check the low rows, the normalized rows one and two of $Tb$ vanish modulo 625 since $Tb=125d'$. For $U(b_3\Pi)$ the same follows by (4), as $b_3$ costs one digit, the low coefficients of $\Pi$ cost at least two, and $G$ costs at least two through degree two. The term $b_4z^4$ also vanishes there to this precision. The $\lambda(b)$ correction costs four digits because $b\in5Z$. The constant coefficient of $b_3\Pi$ is divisible by 625. The normalized first two rows and columns have unit determinant, so (10) gives (11).

Finally, (4) and (11) imply
$$
 \frac{[z^3]d'}{125}\equiv
        \frac{b_3}{5}\frac{G(0)}{25}-\frac{b_4}{125}
              \equiv-6-12\equiv2\bmod5 .
$$
Thus $\operatorname{ord}Y_3=12$, forcing $\xi_6=0$ in the notation of (2), where this subscript denotes the *slope surplus* at $R=6$. The Fredholm coefficient of degree four must then have at least three digits above $H_3$. Its initial determinant instead has exactly two, by replacing column three by $\Pi$ and using $G(0)\equiv50\bmod125$. The one-extra-weight set omits column three, but its last column is four, with $D_{44}\equiv0\bmod25$. Its earlier entries in that column vanish modulo 25 since all coefficients of $\Pi$ of degree below three are divisible by 25, and the positive digits carry this factor. The two-extra-weight sets are $\{0,1,2,5\}$ and $\{0,1,3,4\}$. In the former column five vanishes modulo five by $q_{55}=0$ and triangularity at the low rows. In the latter column three vanishes modulo five through row four. No other determinant can change the result. This contradiction proves the proposition.

## Reproduction

Use Python 3 with assertions enabled in this directory. The scripts use the standard library and the orbit functions of the preceding quinary calculation.

~~~text
python -B five_zero_t.py
python -B five_zero_two.py
python -B five_rows.py
python -B five_secondary.py
python -B singular_five.py
~~~

These research notes have not been formally verified.
