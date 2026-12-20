# A criterion in every order from the negative elementary divisors

Use the setting of [the common reductions theorem](collision.md), but **drop** its full row integrality assumption. We continue to work at an odd prime. As there, $L=L^\natural$, $T=\operatorname{diag}(p^i)$ and $M=T^{-1}B$. To distinguish the notation of [the corrected lattice](skew.md), denote the integral unimodular matrix in that paper by $M_0$ and its correction by $R_0^*$. We retain $R$ for the common reduction of two factors. Write the low and high row blocks of $M_0$ as $U_-$ and $U_+$, respectively. Then
$$
       M=\begin{pmatrix}1&0\\ S&p\end{pmatrix}M_0,\qquad
       S_{ik}=p^{k-i}(R_0^*)_{ik}\quad (i\ge e,\ k<g).                  \tag{1}
$$
The identity matrices in the two diagonal blocks are implicit. In particular $U_-\bmod p$ has rank $g$. The low normalized rows are the digit rows $q_i$ on the chosen input basis. Either the original basis or the exactly paired basis of the corrected lattice note works, since the latter basis change adds low columns to high columns and preserves the flag.

## 1. Statement

Define subspaces of $\bar L=L/pL$ for all integers $j$ by
$$
 K_j=\{x\bmod p:x\in L,\ Mx\in p^jL\}.
$$
This condition asks for a lift. Without integral $M$ it cannot simply be applied to arbitrary representatives. We have
$$
            K_1=\ker\overline{U_-},\qquad K_j^\perp=K_{2-j}.
$$
Set $b=\sum_{j\ge2}\dim K_j$. This number equals the sum of absolute values of the negative elementary divisor exponents of $M$.

**Theorem.** Let $A,W$ be the two stable subspaces in the common reductions theorem and $R=\bar A\cap\bar W$. For $X=A,W$ use $E_X,k_X,u_X$ as defined by the weighted minors there. In arbitrary dimension,
$$
 k_X\le u_X\le \tfrac12\dim(R\cap K_1)
                 +\sum_{j\ge2}\dim(R\cap K_j)\le k_X+b.                  \tag{2}
$$
If
$$
                             R\cap K_2=0,                               \tag{3}
$$
then $R\subset K_1$, the leading index formulas (7) of the common reductions theorem hold, and **all conclusions of [the first-layer theorem](first-layer.md) hold** under its remaining assumptions. In particular this gives precision at least $rs-1$ and an equivalence with the first layer for each positive multiplier separately, even when $M$ has denominators. We give an explicit version of (3) depending only on digit rows and the proposed gap in §4.

In fact it is enough that $R\cap K_2(X)=0$ for **either one** of the factors, where $K_2(X)$ requires a lift inside that factor as defined below.

Without any test, for a factor as in the first-layer theorem and $m_0=\#\{a\in\alpha:a\equiv0\bmod p\}$, the error at layer $s$ has valuation at least
$$
                 rs-\max(0,1+b-m_0).                                  \tag{4}
$$
The bound may be combined with the earlier descent loss. The estimate is useful when the dimension of the exceptional part is small compared with the gap. It need not improve the earlier estimate in every order.

## 2. A filtration of the kernel

Use the perfect pairings $\Gamma$ and $\Gamma'=p^{-D}T\Gamma T$ on source and target, so that $M^t\Gamma'M=p\Gamma$. Let $n_i$ be the elementary divisor exponents of $M$ on $L$, including negative exponents. These satisfy the multiset equality $\{n_i\}=\{1-n_i\}$ by the pairing identity. Reduction of a source basis for elementary divisors shows that $\dim K_j=\#\{i:n_i\ge j\}$. If $x,y$ lift elements of $K_j,K_{2-j}$ with the stated divisibilities, their pairing is divisible by $p$. The dimensions give equality of orthogonal complements. Thus $K_1$ is maximal totally isotropic, and (1) and the rank of $\overline{U_-}$ give the stated kernel. The count for $b$ follows as well.

For $X=A,W$ put $a_X=\dim X$ and define
$$
 K_j(X)=\{x\bmod p:x\in L_X,\ Mx\in p^j L\}
        \subseteq\bar X\cap K_j,\qquad L_X=L\cap X.
$$
The sum of the elementary divisor exponents of $M:L_X\to L\cap T^{-1}X$ is $a_X/2+u_X$ by the maximal minor calculation of the common reductions theorem. This calculation remains valid with negative exponents. Counting those exponents by levels gives
$$
 \frac{a_X}2+u_X
   =\dim K_1(X)+
       \sum_{j\ge2}\big(\dim K_j(X)+\dim K_{2-j}(X)-a_X\big).
$$
For $Y$ the other factor, $\bar Y=\bar X^\perp$. Thus
$$
 \dim(\bar X\cap K_{2-j})-a_X
                  =\dim(\bar Y\cap K_j)-\dim K_j .
$$
The contribution in parentheses is at most $\dim(R\cap K_j)$ by taking the sum of the two intersections in $K_j$. The same dimension formula at $j=1$ gives
$$
          2\dim(\bar X\cap K_1)-a_X\le\dim(R\cap K_1).
$$
Finally the adapted columns and the opposite-diagonal Gram argument of the common reductions theorem give $u_X\ge k_X$ and $\dim R\le2k_X$ without any hypothesis on $M$. This proves (2).

For the stronger variant, the contribution in parentheses is at most $\dim(K_j(X)\cap R)$, by adding $K_j(X)$ to $\bar Y\cap K_j$ in $K_j$. Also $u_A=u_W$ even without integral $M$. To see this, write $G_X$ for the Gram matrix of $L_X$ in the source form and $G'_X$ for that of $L\cap T^{-1}X$ in the target form. Taking determinants of the similitude on $X$ gives $2u_X=v_p(\det G_X)-v_p(\det G'_X)$. For either ambient unimodular pairing, the two complementary saturated subspaces have the same Gram determinant valuation. Indeed the map to the integral dual of one given by pairing is surjective by saturation and has kernel the other, so this valuation is the length of the quotient by their sum.

If $R\cap K_2(X)=0$ on one side, all its higher intersection bounds are zero and every inequality between $k_X$ and $\dim R/2$ is an equality. Since $u_A=u_W$ and $\dim R/2\le k_Y\le u_Y$, the same equalities follow on the other side. It follows that $u_X=k_X$, $R\subset K_1$, and the proof of (7) there applies. Note that (3) concerns a smaller subspace than $K_1$, where there may still be common reductions.

## 3. Controlling the low rows in the presence of denominators

Assume (3) or its one-sided variant. As before let $v_i$ be adapted lattice bases of $L_X$ with leading coefficient $p^{e_i}$, $\epsilon_i=[e_i>0]$. Then
$$
       v'_i=p^{i-\epsilon_i}T^{-1}v_i
$$
give lattice bases of $L\cap T^{-1}X$ by $u_X=k_X$. Clear the coordinates of lower unit pivots in each basis column as in the common reductions note. In the extreme factor then subtract a multiple of 1 to arrange $\lambda(v_i)=0$ for $i>0$. This does not change the following adjacent entries for bad columns in that factor since its first positive pivot is at least two. It suffices to treat $r\ge2$.

In the reduction of $v'_i$ the coefficient in position $i$ is $[e_i\le1]$ and the only other possible entry is in position $i-1$. For $e_i>0$, a nonzero entry in that second position implies $i-1\notin I_X$ by (7) of the common reductions note and the clearing of unit pivots. If $e_i\ge2$ it must be nonzero by independence. Select the row
$$
                   s_i=i-[e_i\ge2].
$$
These selected indices are strictly increasing. In those rows the matrix of the $v'_i$ is upper triangular with unit diagonal. At row $s_i$ and column $j>i$ its entries have valuation at least
$$
            \max(1,j-i-1)\ \ge\ \lceil(j-i)/2\rceil .                   \tag{5}
$$
Indeed the basic bound is $j-\epsilon_j-s_i$. When $j=i+1$, an entry at $i$ must vanish modulo $p$ by the adjacent-position observation. The same bound $\lceil(j-i)/2\rceil$ holds for the inverse by multiplying along strictly increasing paths.

For actual indices define
$$
  c_i=\begin{cases}
   0&i<g,\\
   \lceil(i-g)/2\rceil&i\ge g,\ d\text{ odd},\\
   \lfloor(i-g)/2\rfloor&i>g,\ d\text{ even}.
  \end{cases}
$$
In each high row $i$ of (1), $v_p(S_{ik})\ge-c_i$. In fact formula (8) and estimate (6) of the [correction proof](skew.md) bound each summand after scaling by $m+b'-v_p(\alpha_{i+m})$, using $b'$ for the summation index denoted $b$ there. For odd $d$, $v_p(\alpha_{i+m})=v_p(2(i+m-g)+1)\le\lceil(i+m-g)/2\rceil$. For even $d$ use $v_p(i+m-g)\le\lfloor(i+m-g)/2\rfloor$. These inequalities follow from $3^{\lceil x/2\rceil+1}>2x+1$ for $x\ge0$ and $3^{\lfloor x/2\rfloor+1}>x$ for $x>0$, by induction in steps of two. Hence (1) gives, for $x\in L_X$,
$$
             v_p((Mx)_i)\ge -c_i+[x\bmod p\in R].                      \tag{6}
$$
For the extra digit, $U_-x$ is divisible by $p$ since $R\subset K_1$, and the other term is $pU_+x$. This applies to every such lift.

Writing $Mx=\sum m_i(x)v'_i$ now gives $v_p(m_i(x))\ge -c_i+[x\bmod p\in R]$. Indeed use the inverse bound (5) on the selected rows and $c_{s_j}\le c_j\le c_i+\lceil(j-i)/2\rceil$. Thus the row weights on the actual factor in (2) of the first-layer proof may be replaced by
$$
                              i-\epsilon_i-c_i .                         \tag{7}
$$
For $i=r,r+1$ there is no change, as $r+1\le g$. For every $i\in I_A$, $i\ge r+2$, the new weight is at least $r+1$. The only apparent exception is $d$ odd, $r=g-1$, $i=g+1$. That index is impossible since its opposite is $g-2$, strictly between zero and $r$ when $r\ge2$. For even $d$ the first high index $g+1$ has $c_{g+1}=0$.

This proves every row estimate used in the first-layer proof, including the gain on the common reductions at the possible exceptional pair of rows. The formula for the error polynomial also follows as there because $K_1=\ker\overline{U_-}$. This proves the claimed extension.

**A two-row consequence.** Under the assumptions of this section, take $r\ge2$. If $f\ne0$ in the first-layer theorem then $r\in E_A$, and the first nonzero positive low row $q_i(1)$ has index either $r-1$ or $r$. In fact if $r\in E_A$,
$$
     \big(q_{r-1}(1),q_r(1)\big)
      =\overline{m_r(1)}\big((\bar v'_r)_{r-1},(\bar v'_r)_r\big).
$$
Thus $f\ne0$ is equivalent in this case to $q_{s_r}(1)\ne0$. This criterion concerns the polynomial. Its evaluations on the supported digits may still vanish.

To prove this, take the two indicated rows directly in $M1=\sum_i m_i(1)v'_i$. The initial column contributes zero. For $j>r$ the entries in both rows have valuation at least $\max(1,j-r-1)$, including $j=r+1$ since a nonzero adjacent entry would require $r\notin I_A$. This bound exceeds $c_j$ by the same exclusion of $j=g+1$ in the exceptional odd case above. Hence these columns drop out. The selected row of $v'_r$ is a unit. The identity $f=\overline{m_r(1)}\,\bar v_r$ for $r\in E_A$ and saturation show the equivalence. All positive rows $i<r-1$ vanish by (7) and the low digit-row bound, since $B1-\gamma$ belongs to $p^{r-1}L_A$.

## 4. Checking the hypothesis without knowing the factor

The pairing identifies $K_2$ with a subspace of the low normalized row space. More precisely let
$$
          E=\{p S y\bmod p:y\in\mathbf Z_p^g,\ p S y\in\mathbf Z_p^g\}.
$$
In the notation of (1),
$$
                     K_2=\overline{M_0}^{-1}(0\oplus E).               \tag{8}
$$
Indeed the low output of a lift in $K_2$ is $p^2y$ and the high input in $M_0$ coordinates must equal $-p S y$ modulo $p$. The converse follows by choosing these coordinates. The sign does not affect the subspace. Use the exactly paired version of (1) when evaluating (8). Then $\overline{M_0}$ is an isometry for the opposite-diagonal pairing $\Gamma_*$. In particular $K_2$ can be constructed from $\overline{U_-}$ and $S$ alone, since the pairing of $(0,v)$ against $M_0x$ uses only $U_- x$. A finite precision suffices for $E$, as adding an integral matrix to $S$ leaves it unchanged.

Under the ordinary extreme hypotheses, all low monomials of degree $<r$ lie in $L_A+L_W$ by the integral functional $\lambda$ and the flag. Thus the test
$$
      K_2\ \longrightarrow\ \mathbf F_p^r,\qquad
      v\longmapsto\big(\bar\Gamma_*(v,z^j)\big)_{0\le j<r}
                       \quad\text{is injective}                         \tag{9}
$$
implies (3), since $R$ is orthogonal to both reductions. The analogous test with additional known vectors in $L_A+L_W$ is valid as well.

Here is a closed form in the first range where denominators can arise. Put $P=p(p-1)$. For $D<2P$ let
$$
      J=\{0\le k\le D-P: 2k\equiv D\bmod p\}.
$$
Then $S$ has at most one digit of loss, $b=\#J$, and (9) is the full-row-rank test on
$$
                      (q_i(z^j))_{i\in J,\ 0\le j<r}.                   \tag{10}
$$
To see this use (8)–(10) of the correction proof before the optional symmetrization. In a block of step $q$ a summand after grouping is integral unless $m+b'<v_p(q)$ and $m+b'=q(p-1)-(i-k)$. As $D<2P$, the only possibility is $q=p$ and $m=b'=0$. Indeed for $q\ge2p$, $q(p-1)-D\ge(q-2p)(p-1)+1\ge v_p(q)$, the latter inequality following at $2p$ and for $q>2p$ from $p^{(q-2p)(p-1)+2}>q$. In the exceptional block the unit numerator occurs exactly for $i=k+P$ and $k+1-d/2\equiv0\bmod p$, by the prime-power formula there. All such $k$ are low and $i$ high. Symmetrization changes $S$ by a multiple of $p$. Thus $pS\bmod p$ is a partial permutation with nonzero entries indexed by $J$. Now (8) and the opposite diagonal send these rows to low covectors of indices $D-P-J=J$. This proves (10), and $b=\#J$ follows since $M$ has no elementary exponent below $-1$ and $\dim K_2=\#J$.

In particular **all odd orders $d\le p^2$ have integral full row normalization**. For $D\ge P$ in this range, $t=D-P$ is odd and $0\le t<p$, so the equation $2k=t\bmod p$ in $[0,t]$ would force $2k=t$. At $d=P+2$ the sole exceptional index is zero and (10) holds by ordinarity. In that even order the full normalization actually fails, but the first-layer theorem survives.

## 5. An unconditional bound on the remaining loss

Use adapted basis columns $Z$ of $L_A$ beginning with $1$. The integral columns $Z'_i=p^{i-\epsilon_i}T^{-1}v_i$ generate a sublattice of index $p^{u_A-k_A}$ in $L\cap T^{-1}A$. By (2), $u_A-k_A\le b$. To recover the coefficients in these columns, select a minor of minimum valuation. All minors of its inverse have valuation at least $-(u_A-k_A)$ by complementary minors. Write $b_A=\sum_{j\ge2}(a_A-\dim K_{2-j}(A))$ for the total negative elementary divisor loss of $MZ$ itself, where $a_A=\dim A$. Every minor of $MZ$ has valuation at least $-b_A$. Hence every minor of the matrix of coefficients of $MZ$ in $Z'$ loses at most $b_A+u_A-k_A$ digits, regardless of its size. By the exact count in §2,
$$
       b_A+u_A-k_A
       =\dim K_1(A)-a_A/2-k_A+\sum_{j\ge2}\dim K_j(A)
       \le\sum_{j\ge2}\dim K_j(A)\le b.
$$
Here $\dim K_1(A)\le a_A/2+\dim R/2\le a_A/2+k_A$. The sharper quantity $b_A+u_A-k_A$ can replace $b$ throughout (4).

Multiplying the row of index $i$ by $p^{i-\epsilon_i}$ gives the restricted transfer in the original basis. The noninitial row weights in order are at least $r-1,r,r+1,\ldots$. The tail rows have valuation at least $g\ge r+1$. Consequently, for every integral functional $L'$ on the integral Tate algebra, the degree-$j$ cofactor with evaluation $L'$ as in §3 of the first-layer proof has valuation at least
$$
             jr-1-b+\max(0,j-2) \qquad(j\ge1).
$$
Here one first expands in the tail rows and the evaluation row. The finite minor loses the indicated budget only once.

For completeness let this coefficient be $E_j(L')$ and put $H=\lceil N/p\rceil$. The omitted positive digits of the last block imply that $L'=(\mathcal L_H U-\mathcal L_N)/p^{m_0}$ is integral. The resolvent identity gives
$$
 E_j(\mathcal L_N)=E_{j+1}(\mathcal L_H)-F(H)[t^{j+1}]\mathscr A-p^{m_0}E_j(L').
$$
The middle term has valuation at least $jr$ by the slope bound outside the unit. Downward induction starting at $j\ge 3+b$ and division by the integral formal unit $\mathscr C(t/p^r)$ give (4). They also show that tests for $1\le s\le 1+\max(0,1+b-m_0)$ suffice if the loss in (4) is positive. If it is zero, no tests are needed. All these assertions keep the geometric and ordinary assumptions of the first-layer theorem.
