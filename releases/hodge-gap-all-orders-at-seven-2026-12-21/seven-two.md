# Two deletions at seven

Use the local geometric assumptions, ordinarity and notation of the [left spectrum argument](../hodge-gap-all-orders-at-five-2026-12-21/left-spectrum.md) at $p=7$. The upper list is a multiset of complete primitive rational orbits, all denominators prime to seven. The lower entries are one and the argument is $+1$. Write the multiplicities modulo seven in order as
$$
                      (2,2,t,u,k,u,t).
$$
Here $k$ counts all entries with residue four. The geometric subspace $A$ and its comparison with the actual digit transfer are required throughout.

**Proposition.** The geometric gap satisfies $r\le3$. Consequently
$$
      v_7\big(F(N7^s)-\gamma F(N7^{s-1})\big)\ge rs
                       \qquad (N,s\ge1).
$$
For $t=0$ one even has $r\le2$. There is no order cutoff in this proposition.

## 1. The operator and the necessary inequalities

Set $X=7z$, $v_*=cU1$, $T=cUJ$, $cY_s=T^{s-1}v_*$ for $s\ge1$, with $cf=f-f(0)$ and $Jf=f-\lambda(f)$. Use the normalized quantities
$$
 q_i=7^{-i}[z^i]U1,\qquad D_{ij}=7^{-i}[z^i]Tz^j\quad (i,j>0),\qquad
 C_i=(-1)^i 7^{-H_i}[x^i]\det(1-xT),\quad H_i=\binom{i+1}2.
$$
Write $m_i=\det(\bar D_{1\ldots i,1\ldots i})$, so $C_i\equiv m_i\bmod7$. All positive digits have their weights in $(7,X)^2$ in the unscaled variable. Thus $U$ reduces to evaluation at zero, $\gamma\equiv1\bmod7$ and $\lambda(f)\equiv f(0)\bmod49$ on the integral Tate ball, by normalized iteration. In particular $\bar D$ is the positive block of the normalized uncentered digit matrix. The first positive slope is one since $D_{11}\equiv1\bmod7$.

If the positive slopes on $A$ are all at least $Q$ with $1\le Q\le d$ an integer, the left spectrum argument gives
$$
 \operatorname{ord}Y_s\ge Qs-\binom Q2+\ell_Q,\qquad
 \operatorname{ord}Y_s+v_7(C_i)\ge Q(s+i)-\binom Q2-H_i,\qquad
 \ell_Q=\max_{i\ge0}\{Qi-H_i-v_7(C_i)\}.                    \tag{1}
$$
In particular $\ell_Q\ge Q-1$. Weak admissibility, the pairing and the unit root permit $Q=r$ and every smaller positive integer.

The positive-cost orbit denominators of costs one and two are respectively
$$
 \begin{array}{c|l}
 1&8,9,10,11,12,13,16,18,20,24,30\\
 2&15,17,19,22,26,27,32,34,36,40,48,60 .
 \end{array}
$$
Indeed the cost of $m$ counts the positive $j<m/7$ coprime to $m$. For $m>343$ the three choices $1,7,49$ suffice. The list is obtained by the remaining direct enumeration. There are $66+12=78$ nonfree multisets of total cost two. The free orbit denominators are $2,3,4,5,6$.

## 2. Small multiplicity at residue six

Suppose first $t=0$ and $r\ge3$. The nonfree denominators belong to $\{8,10,12\}$ and each contributes one pair of residues three and five. Thus $u\ge2$. The [odd-residue argument](odd-residues.md) §2 up to its even-coefficient calculation applies regardless of $t$ and gives $\phi_0(X)\equiv1\bmod(7,X^3)$. Indeed (1) with $Q=2,s=i=1$ and $m_1=1$ gives $\operatorname{ord}Y_1\ge2$. Positive digits belong to $49\mathbf Z_7\langle z\rangle$, and $\phi_0(0)=1$. Thus $\phi_0(7z)\equiv1\bmod49$ and its logarithm is odd. The coefficient of $X^2$ at digit one modulo seven is $b=4^k$. At digit two it is $2\epsilon b$ with $\epsilon=(-1)^{u+k}$. Each deleted pair supplies $1/2$ to the ratio and each retained pair or central entry supplies $-1$. All higher digits start in degree at least four. Hence
$$
              q_2\equiv b(1+2\epsilon),\qquad
              m_2=1+b(1+\epsilon)\quad\bmod7.
$$
Both are nonzero as $b\in\{1,2,4\}$. This contradicts (1) at $Q=3,s=1,i=2$.

For the rest assume $t\ge1$ and $r\ge4$. The odd-residue argument gives
$$
      5^t4^k=-1\quad\text{in }\mathbf F_7,\qquad
      2t+3u+3k\equiv0\bmod7,\qquad \operatorname{ord}Y_1=2 .
$$
The phase condition is $t+2k\equiv3\bmod6$ and excludes $t=2$. At $Q=4,s=1$, (1) requires
$$
                  49\mid C_3,C_4,\qquad 7\mid C_5.              \tag{2}
$$

For $t=1$ we have $u+k\equiv4\bmod7$ and $k\equiv1\bmod3$. The [small-count check](seven_small_t.py) uses the translation formula of [descent](../hodge-gap-descent-at-one-2026-12-20/descent.md) (8) through degree five. The prefactor begins with $1+O(X^6)$. Digits four and later start at degree at least $3+u+k\ge7$. The digit-three term starts in degree $3+u$. Use $u=0,1,2$ exactly or $3,\ldots,44$ for larger $u$, and $1\le k\le42$ as representatives. On every unit factor the power $42$ gives one through degree five modulo seven. The vanishing factors at digits zero through two have multiplicities independent of $u,k$. At digit three the order is either fixed or already too large.

Of the 90 representatives, $m_3,m_4,m_5$ successively eliminate $76,6,7$. Only $u=0$, $k\equiv4\bmod42$ remains. The orbit table with the retained counts gives just denominator $15$ and $k-2$ halves. At digits $0,1,2,3$ each half weight is a unit with period dividing $294$ modulo $(49,X^6)$. Digits four and higher have order at least seven in $(7,X)$, sufficient through degree five modulo 49. Centering has no effect modulo 49 in the normalized rows. In increasing order of $k=4+42j$, $0\le j<7$, the [computed pairs](seven_small_t.txt) $(C_3,C_4)\bmod49$ are
$$
              (42,7),(0,35),(7,14),(14,42),(21,21),(28,0),(35,28).
$$
This contradicts (2), completing the small cases.

## 3. The first additional slope interval

Suppose $t\ge3$. By the three independent rows of odd-residues.md §3, $7\mid t,u,k$. In particular $t\ge7$, $d\ge18$ and all uses of a left eigenvector with slope below six lie within the allowed range, including in even order. The digit weights at zero and one are
$$
       \phi_0(X)\equiv1\bmod (7,X^7),\qquad
       \phi_1(X)\equiv-X^2/(1+X)^2\bmod(7,X^9).
$$
Indeed the retained products have multiplicities divisible by seven, their phase at one is $-1$, and the deleted pairs cancel from $\bar\phi_0$. Other digits belong to $(7,X)^{2+t}$. In particular
$$
 q_2\equiv-1,\quad q_3\equiv2,\qquad
 \sum_{i=1}^6 D_{ij} X^i\equiv X^j-X^2(1+X)^{j-2}
                         \pmod{(7,X^7)}\quad(j>0).             \tag{3}
$$
For $j=1$ the right side is $X/(1+X)$, for $j=2$ it vanishes, and for $j\ge3$ it has degree at most $j-1$. The second column in fact vanishes through row eight modulo seven.

The left equation of left-spectrum.md (1) with $R=4$ now excludes $[4,5)$ by $D_{41}\equiv-1$. Thus $Q=5$ is available in (1). At $s=1$ it gives
$$
           (v_7(C_3),v_7(C_4),v_7(C_5),v_7(C_6))\ge(2,3,3,2).
                                                                    \tag{4}
$$
At $Q=4,s=2$ the bound gives $\operatorname{ord}Y_2\ge5$. Since $q_1\equiv0\bmod7$, the first output of $Tv_*$ and (3) successively imply
$$
        q_1\equiv0\bmod49,\qquad
        q_1/49+q_2D_{12}/7\equiv0\bmod7.                          \tag{5}
$$
Indeed $[z]Tv_*=\sum_{j\ge1}7^{j+1}D_{1j}q_j$, with $D_{11}\equiv1$, $D_{12},D_{13}\equiv0\bmod7$.

As a further consequence, the individual retained entries satisfy
$$
      E_l=\sum_{\alpha\ {\rm retained}}(\alpha^{-l}-1)
                 \equiv0\bmod49\qquad(1\le l\le4).                \tag{6}
$$
To see this write $\nu_1,\nu_2$ for the two entries in $7\mathbf Z_7$ and $\Pi(X)=\prod_\nu(X+\nu)$. The useful second column is the input $\Pi(z)-\Pi(0)$, a unit triangular change. Its shifted factor cancels the two denominators contributed by the deleted pairs. Up to the omitted digits, the unscaled output on $\Pi$ before centering is
$$
       \phi_0(X)\Pi(X)G(X),\qquad
       G(X)=1+\prod_\nu(1-\nu^2/(1+X)^2)
                    \prod_{\alpha\ {\rm retained}}\frac{X+\alpha}{1+X}.
$$
Here $\lambda(\Pi)\in49\mathbf Z_7$, so centering does not affect the computation modulo 49. Since $G\equiv0\bmod(7,X^7)$, the changed column through row six is $X^2G(X)$ modulo 49. In the size $l+2$ leading determinant only its last cofactor contributes modulo 49, as its first entry vanishes and the other columns have (3). The index set of weight one more has second column zero modulo seven. Hence
$$
             C_{l+2}\equiv l!\,[X^l]G
                          \equiv (-1)^l(l-1)!\,E_l\bmod49.
$$
The last equality follows by logarithmic differentiation of $G-1$ through degree three, using $7\mid E_j$ and the phase $-1$. This gives (6) from (4). The finite check below uses the determinant conditions directly.

## 4. A second interval from two different columns

Introduce residues modulo seven
$$
   g=C_2/7,\qquad \chi=(D_{44}+D_{54})/7,\qquad
   \kappa=(D_{22}-D_{21}D_{12}/D_{11})q_2/7+D_{23}q_3.
$$
All divisions are integral by (3). Eliminating input column one in the first two normalized outputs of $Tv_*$ gives
$$
      7^{-2}[z^2]Tv_*-\frac{D_{21}}{D_{11}}7^{-1}[z]Tv_*
                      \equiv 7^3\kappa\bmod7^4 .                 \tag{7}
$$
Thus $\kappa\ne0$ forces $\operatorname{ord}Y_2=5$. If also $g\ne0$, then $\ell_4\ge 8-H_2-1=4$, so (1) would force $\operatorname{ord}Y_2\ge6$.

**Interval test.** If $\chi\ne4$, then $A$ has no slope in $[5,6)$. For such a slope $\sigma$ let $b_i$ be the primitive solution of the left equation with $R=4$,
$$
       \sum_i b_iD_{ij}=\xi7^{-j}b_j,\qquad
       v_7(b_i)\ge i-\sigma,\qquad b_1=b_2=b_3=0.
$$
Reduction in the residue field of the extension gives $b_4=b_5\ne0$ from column one. In column five the left side reduces to $-3b_4$, since $D_{45}\equiv-3$ and $D_{55}\equiv0$. Thus $\sigma=5$ and $\xi/7^5\equiv-3$. In column four divide the equation by seven. The sixth term vanishes on reduction because $7\mid D_{64}$ and $v_7(b_6)\ge1$, and all later terms vanish by the valuation bound. Since $D_{44},D_{54}\equiv0\bmod7$, this forces $\chi=-3=4$ as claimed. The use of column five before column four justifies the stronger bound on $b_6$.

## 5. Two finite lifts

The [exact check](seven_two.py) uses free orbit multiplicities $x_m$, $2\le m\le6$. Given a fixed nonfree multiset with counts $t_0,u_0,k_0$, use coordinates
$$
     t=t_0+x_4+x_5+x_6,\qquad u=u_0+x_3+x_5,\qquad
     k=k_0+x_2,\qquad V=x_5,\quad W=x_6.
$$
At precision $7^h$, $h=2,3$, use the first three coordinates modulo $7^h$, the last two modulo $7^{h-1}$, always imposing $t+2k\equiv3\bmod6$. At the preceding precision the initial class is zero for $h=2$. Lift by
$$
          (7^{h-1}a,7^{h-1}b,7^{h-1}c,7^{h-2}d',7^{h-2}e'),
              \qquad a,b,c,d',e'\in\mathbf F_7 .
$$
The first test vector is $(q_1,C_3,C_4,C_5,C_6)/7\bmod7$. For the second vector use the left side of the second congruence of (5), followed by $(C_3,C_4,C_5,C_6)/49\bmod7$. Both are affine functions of the five new digits by §6. The computed coefficient matrix in both cases is
$$
       \begin{pmatrix}
       2&3&3&1&1\\
       6&1&6&4&3\\
       1&4&3&4&2\\
       4&1&0&1&5\\
       4&3&6&3&1
       \end{pmatrix}.
$$
It is invertible modulo seven. Each lift evaluates at zero and at the five unit vectors, solves the system, then verifies the resulting class afresh.

Among the 78 first lifts, the counts at $g=0,1,\ldots,6$ are $9,11,10,10,15,13,10$. On these lifts the computation gives
$$
             \chi=4g,\qquad \kappa=-g-2,\qquad C_7/7=-g\bmod7 .
$$
The last expression is integral. Equation (7) excludes all $g$ except zero and five. In both cases $\chi\ne4$, so $Q=6$ is available. At $s=1,i=7$ inequality (1) requires $v_7(C_7)\ge3$, forcing $g=0$. The nine remaining classes have $t,u,k\equiv0\bmod49$, so in particular $t\ge49$. All have $\kappa\ne0$, giving $\operatorname{ord}Y_2=5$. At $Q=6,s=2$ inequality (1) now requires
$$
      (v_7(C_3),v_7(C_4),v_7(C_5),v_7(C_6),v_7(C_7),v_7(C_8))
                        \ge(4,6,7,7,6,4).
$$
Thus the second lift is necessary. In the [order of its nine outputs](seven_two.txt) the pairs $(C_7/49,C_8/49)\bmod7$ are
$$
        (4,6),(0,3),(1,5),(2,3),(2,0),(4,5),(2,2),(3,4),(4,2).
$$
All fail. This excludes $r\ge4$. The [short-block estimate](../hodge-gap-descent-at-one-2026-12-20/challenge/small-extension.md) §4 with $m_0=2\ge r-1$ proves the all-layer conclusion.

## 6. Precision and coverage of the computation

For $h=2$ and $i\le7$ the omitted digits vanish in every necessary row, since their weight belongs to $(7,X)^{2+t}$ with $t\ge7$. For $h=3$ and $i\le8$ one now has $t\ge49$. Let $A(X)=\phi_0(X)$, $B(X)=\phi_1(X)$. For positive $j$ the centering value $\lambda(z^j)\equiv B(0)\bmod343$ follows from $\lambda\equiv\mathrm{ev}_0\bmod49$, $7\mid cUz^j$, $\gamma\equiv1\bmod7$, and $49\mid B(0)$. Thus the normalized rows at the required precisions are
$$
 D_{ij}=[X^i]\{A(X)X^j+B(X)(1+X)^j-B(0)(A(X)+B(X))\}.
$$
For each size $i$, a principal minor on indices $I$ is multiplied by $7^{\sum I-H_i}$ in $C_i$. Only the leading set and the sets of excess one or two can matter. For excess one the last index becomes $i+1$. For excess two either it becomes $i+2$ or the last two become $i,i+1$. Thus rows through eight suffice in the first stage and through ten in the second, with at least one digit saved whenever the largest index exceeds $i$.

At digits zero and one all five free orbit weights are units of $\mathbf Z_7[[X]]$. The weight for denominator five divided by the product for three and four is one modulo seven, as is the ratio for six and four, by the individual digit formula and the identical multisets of residues. Changing $V,W$ by multiples of $7^{h-1}$ at fixed totals therefore preserves the whole series modulo $7^h$. For the other changes take powers divisible by $7^h$. Their combined constant has residue one by the phase constraint, since the digit-one constants of the free orbits $4,3,2$ reduce to $5,1,4$. The combined constant is consequently one modulo $7^h$. On removing the constants, the binomial theorem gives precision $7^h$ through degree six and $7^{h-1}$ through degree ten. These statements allow negative differences using inverse units.

In a positive column, the factor $X^j$ at digit zero absorbs the possible loss in degree seven. At digit one $B\in(7,X)^2$, and the centering term carries $B(0)\in49\mathbf Z_7$. This proves precision $7^h$ through row seven and $7^{h-1}$ thereafter. At row eight and $h=3$ the same full precision holds for $j\ge2$. The only possible defect in the leading size-eight determinant is at $(8,1)$, and its cofactor vanishes modulo seven since the entire second column through row seven is zero there. Hence $C_8\bmod343$ is fixed as well. No period of the uncentered eighth row to three digits has been assumed.

For the **affine** assertions, a one-step change of the new digits uses the same powers with $h$ replaced by $h-1$. Its weight multipliers are one modulo $7^{h-1}$ through degree six. Products of two such differences vanish modulo $7^h$ since $2(h-1)\ge h$. Representatives of sums of digit changes can be multiplied this way because the discrepancies are periods just proved. Thus through degree six the weights, the matrix entries and their principal determinants are affine modulo $7^h$ with changes divisible by $7^{h-1}$. In computing $C_3,\ldots,C_6$ the extra-index terms are fixed at the requisite lower precisions. Row seven is fixed modulo $7^{h-1}$ by the positive-column gain. At $h=3$ row eight is needed there only modulo seven. In (5), the term $q_2D_{12}/7\bmod7$ is fixed during the second lift. This proves all the asserted affine dependencies.

The scripts use only the Python standard library with assertions enabled. Run python -B seven_two.py and python -B seven_small_t.py in this directory. For each primitive orbit, seven_two.py interpolates its scaled digit values $A_{7z+b}/A_z$ from $z=0,\ldots,13$ modulo $7^{15}$. The extra digit pays for the denominator $13!$. The scaled coefficients from degree fourteen onwards vanish modulo $7^{14}$ even after reduction by the monic interpolation polynomial. Dividing row $i\le10$ by $7^i$ leaves at least three digits. The finite lifting and the geometric assumptions are separate inputs to this proof.
