# Removing complementary pairs from a projection obstruction

In this note the order can be arbitrarily large at a fixed prime. Write
$$
        a=\#\{v\in\alpha:v\equiv0\bmod p\},\qquad h=d-2a .
$$
By complementarity, $h$ counts the upper parameters whose residues are different from both 0 and 1. A fraction with nonzero numerator in characteristic zero can have residue zero.

**Theorem.** In the pure realization at $+1$ with the self-dual lattice $L$ of the [introduction](README.md), take an allowed odd prime. The following hypotheses each suffice for integral orthogonal projection onto **every** actual stable subspace with symmetric induced degrees.

* $h\le p$.
* $p\in\{3,5,7\}$ and $h\le50$, with the following four possible exclusions. In the table an exclusion requires $a=0$ and all the upper parameters congruent to $1/2$ modulo $p$.

| $p$ | Excluded values of $h$ under those extra conditions |
| ---: | --- |
| 3 | 9, 27 |
| 5 | 25 |
| 7 | 49 |

All four exclusions are nonordinary. Indeed with $h=p^k$ copies of the half residue the first $p$ weights reduce to the coefficients of $(1-X)^{(p-1)/2}$ in degrees $0,\ldots,p-1$, since taking a $p^k$-th power fixes every scalar in the prime field. Their sum is zero. In particular the theorem at ordinary primes has **no exceptions** in the two displayed ranges. The second range uses a finite calculation.

More generally, a filtered self-adjoint endomorphism over $\mathbf Q_p$ commuting with $B$ and having integral diagonal in the degree flag is integral on $L$ in these ranges. Indeed the proof uses only these properties. It never assumes the elementary-divisor test $R\cap K_2=0$. Existence of a splitting is a separate question.

## 1. The matrices and the next digit

Use the exactly paired basis of [the overlap argument](overlap.md), §1, in increasing order of the actual degrees. In any order $d$ put $D=d-2$, $g=\lfloor(d-1)/2\rfloor$, $e=\lfloor d/2\rfloor$, $\eta=(-1)^{d-1}$. The low indices are $0,\ldots,g-1$, the high ones $e,\ldots,D$. The inverse pairing is $C_*=\left(\begin{smallmatrix}0&\eta J\\J&0\end{smallmatrix}\right)$ with $J$ the reversal. Low basis vectors are $z^i$. High vectors are the coefficient of $y^{D-i}$ in the polynomial kernel $C(z,y)$, with their coefficients of degrees below $g$ divided by two. We distinguish the polynomial kernel, the inverse pairing in these coordinates, and the block $C_1$ below.

Suppose there is a denominator. Multiply the endomorphism by the smallest $p^u$ making it integral, $u\ge1$, and write $X$ for the result, $N=X\bmod p$. Thus $N\ne0$ is strictly upper triangular. Write $\tau_i=X_{ii}/p\bmod p$. With $T=\operatorname{diag}(p^i)$, use blocks
$$
  p^{-1}T^{-1}XT=\begin{pmatrix}L_1&C_1 J\\0&J L_1^t J\end{pmatrix}.
$$
The low normalized rows of the actual transfer reduce to a full-rank matrix $U$ of size $g$ by $2g$. In terms of the scaled correction $F=JS$ of the overlap argument we have
$$
 \begin{aligned}
 Z_*&=L_1^tF-FL_1-FC_1F\ \text{integral},\quad Z=\bar Z_*,\quad Z^t=\eta Z,\\
 N&=C_* U^t Z U,\qquad U N=0,\qquad
              U_i^t Z U_j=0\quad(i+j\le D),                       \tag{1}
 \end{aligned}
$$
where $U_j$ means column $j$. In particular the last condition includes equality at the opposite diagonal. These are linear conditions on the scaled endomorphism.

Here is an additional condition. Let $U^+$ on monomials have columns, through degree $g-1$ in a formal variable $x$, of
$$
 \mathcal Q(f)=\phi_0(x)\sum_{b=0}^{p-1}
          \prod_{v\in\alpha}\frac{(x+v)_b}{(x+1)_b}\, f(x+b).
$$
It is enough to use any lift modulo $p^2$ of the single common prefactor $\phi_0$ with its prescribed reduction
$$
         (1-x^{p-1})^{-d/2}\prod_{v\in\alpha}
                      \prod_{j=1}^{[v-1]_p}(1+x/j).
$$
Indeed changing the lift multiplies $\mathcal Q$ by a unit congruent to one modulo $p$. On a column annihilated by $U$ this has no effect modulo $p^2$ in the indicated degrees.

For each $0\le j<g$ write $f_j$ for **any** lift of column $N_j$ in polynomials of degree $<j$, taking $f_0=0$. In the following condition vectors have rows $0\le i<g-1$, truncating the span on the right to the same rows. Put $s_i=N_{i,i+1}$. Then
$$
 \left((\tau_i-\tau_j)U_{ij}+s_i U_{i+1,j}
                    -[x^i]\mathcal Q(f_j)/p\right)_{i<g-1}
              \bmod p\ \in\operatorname{span}\{U_l:0\le l<j\}.       \tag{2}
$$
For the proof take the low rows of $BX=XB$ in column $j$, divide row $i$ by $p^i$ and work modulo $p^2$. In these rows monomial coefficients of digit transfer agree with basis coordinates of $B$ to this precision after normalization. Indeed high vectors and the division tail enter with $p^g$, and $i\le g-2$. On the right only the diagonal and first superdiagonal can contribute. On the left $Xb_j$ differs from $f_j+p\tau_j b_j$ by $p$ times an earlier integral polynomial modulo $p^2$. Divide by $p$ and reduce. This proves (2) and shows why the quotient by earlier columns removes the choice of lift. It also proves linearity, despite the division by $p$.

## 2. Keeping only a central interval

Delete $s\le a$ complementary pairs $(v,1-v)$ with $v\in p\mathbf Z_p$. Keep $c=d-2s\ge3$ parameters, with subscript $c$ denoting their matrices and $g_c=g-s$. We will sometimes keep one such pair. No assumption is made that the retained list is a union of rational orbits. Its matrices $U_c$ and $U_c^+$ are defined just by the displayed digit formula and the kernel basis at order $c$.

For a single deletion the two added factors in the prefactor modulo $p$ cancel, since their product of linear factors is $1-x^{p-1}$. Also
$$
 C_d(z,y)\equiv-zy C_{d-2}(z,y)+A(y)-(-1)^d A(z)\bmod p,\quad
 A(z)=z^{d-1}-zQ_{d-2}(z),                                         \tag{3}
$$
by substituting $Q_d(z)\equiv z(z+1)Q_{d-2}(z)$ into the two divided differences of the kernel. Here $Q_b$ denotes the parameter polynomial in order $b$. Thus each inner high basis vector equals $-z$ times its predecessor up to a constant modulo $p$. The halving of low coefficients respects this rule. Iteration gives the factor $\chi z^s$, $\chi=(-1)^s$, up to a polynomial of degree $<s$.

Modulo $p$, $\mathcal Q_d(z^s f)=x^s\mathcal Q_c(f)$. This follows by telescoping the digit products or from (5) below. In particular the first $s$ columns of $U_d$ have a lower triangular initial square with diagonal one. For column $l<s$ delete just $l$ pairs and use that a remaining pair makes the constant digit sum one. If $E$ inserts $s$ initial zero rows, and $D_\chi=\operatorname{diag}(1_{g_c},\chi 1_{g_c})$, (3) gives
$$
    U_{d,\mathrm{mid}}=E U_c D_\chi+U_{d,<s}D_0'
$$
for some $D_0'$ whose low columns vanish. The middle indices are precisely the indices at order $c$ shifted by $s$.

The first $2g-s$ columns of $U_d$ have full row rank. Otherwise a nonzero combination of its rows supported on the last $s$ columns would, after applying $C_*$ to its transpose, give a nonzero vector on the first $s$ coordinates in $\ker U_d$, since $U_d C_*U_d^t=0$. This contradicts the initial triangle. It follows that $U_c$ has full row rank. By (1), $Z_d U_{d,<s}=0$, since each such column pairs trivially via $Z_d$ with those first $2g-s$ columns. The initial triangle now implies
$$
        Z_c:=\chi E^t Z_d E\ne0,\qquad
        N_c:=C_{*,c} U_c^t Z_c U_c
                       =D_\chi N_{d,\mathrm{mid,mid}}D_\chi .           \tag{4}
$$
Indeed the columns of $U_{d,<s}$ and $E$ together span all low coordinates. The sign in (4) uses $D_\chi C_{*,c}D_\chi=\chi C_{*,c}$. In particular $N_c$ is strictly upper triangular. In the low-by-low block of $N_d$ the first $s$ rows vanish, because $U_d N_d=0$ and all the later low columns of $U_d$ vanish on these rows. The first $s$ columns vanish by triangularity and injectivity there.

If $h\le2$, the first $g$ monomial columns are already independent by the same deletion argument using $l\le g-1$ and $a\ge g$. This removes every denominator by (1), since $U_0,\ldots,U_{g-1}$ span and their index sums are below $D$. Hence we can suppose $h\ge3$.

## 3. Transfer of the second digit

For the deleted parameters write $v_l=pt_l$, put $L(z)=\prod_l(z+v_l)$ and $b_0=\sum_l t_l$. For each digit $b$ its additional product of Pochhammer ratios times $L(x+b)$ is identically
$$
       L(x)\prod_{j=1}^b\prod_l\left(1-\frac{v_l^2}{(x+j)^2}\right).
$$
The denominators are units in the integral power series ring. This proves
$$
          \mathcal Q_d(L f)\equiv\Omega(x)L(x)\mathcal Q_c(f)
               \pmod {p^2},\qquad \Omega(x)\equiv1\bmod p,              \tag{5}
$$
where $\Omega$ is the ratio of the two initial prefactors. Use full series before truncation.

Take $s>0$ and let $f$ be a lift of a low column $j$ of $N_c$ as in (2). Then $z^s f$ lifts column $s+j$ of $N_d$ by (4) and the vanishing of the outer low rows. By (1) and the shift identity, the first $g_c$ coefficients of $\mathcal Q_c(f)$ vanish modulo $p$. Since $L(z)\equiv z^s+p b_0 z^{s-1}\bmod p^2$, (5) gives
$$
 \mathcal Q_d(z^s f)/p\equiv
       x^s\mathcal Q_c(f)/p-b_0\mathcal Q_d(z^{s-1}f)
                          \pmod {p,\ x^{g-1}} .
$$
The notation means to truncate before division. The term $x^{s-1}\mathcal Q_c(f)$ drops out precisely through the stated precision. The last term lies among earlier columns. In (2) all other terms on rows $i<s$ vanish, including the term with $s_{s-1}$ since that entry is zero. After removal of the last term, the first $s$ columns cannot occur with nonzero coefficients in a representation by earlier columns, by the initial triangle. Removing $x^s$ gives exactly (2) for the retained order, with the central $\tau$ and $N_c$. This deduction uses no high-row approximation to the digit series of the retained list.

## 4. How far an outside entry can reach

Reindex the low coordinates by subtracting $s$, so that the retained low indices form $I_0=\{0,\ldots,g_c-1\}$, with the omitted ones numbered $-s,\ldots,-1$. Put $D_c=c-2$. Use the scaled correction $F'_{ij}=\chi F_{s+i,s+j}$ throughout this extended interval. By the [logarithmic formula](log-kernel.md), with $P_m$ the Laurent coefficients for the **original** parameters,
$$
 F'_{ij}=(-1)^{D_c-i}\sum_{m,b\ge0}(-p)^m p^b P_m P_b
           H(D_c/2-i+m,D_c/2-j+b).                                  \tag{6}
$$
Here $H$ is the coefficient of the two-variable logarithm with the normalization of that formula. When a summand is present,
$$
             q(p-1)=D_c-i-j+m+b,\quad q\ge1,
       \qquad v_p(\text{summand})\ge m+b-v_p(q).
$$
This is the grouped, rather than individual, denominator estimate.

Replace $L_1$ by $L'$ with indices shifted, and $C_1$ by $C'$ with indices shifted and multiplied by $\chi$. For $i,j\in I_0$ the integral expression
$$
 \sum_{k\le i} L'_{ki} F'_{kj}
       -\sum_{k\le j} F'_{ik} L'_{kj}
       -\sum_{k,l} F'_{ik} C'_{kl} F'_{lj}                            \tag{7}
$$
has reduction $(Z_c)_{ij}$. All sums start at $-s$. This follows by multiplying the original identity by $\chi$. We retain the following information.
* $L'_{ii}\equiv\tau_{s+i}\bmod p$. For $k<i$ we have $L'_{ki}=p^{i-k-1}X_{s+k,s+i}$. For $k\ge0$ the last factor reduces to $(N_c)_{ki}$. For $k<0$ it reduces to zero by §2. In particular $v_p(L'_{ki})\ge -k$ for $k<0$.
* $C'_{kl}$ has valuation at least $D_c-1-k-l$. After dividing by this power its residue for inner $k,l$ is $(N_c)_{k,D_c-l}$ by (4).

**The range $h\le p$.** Take $c=h\ge3$. For inner $i,j$ we have $F'_{ij}\in p\mathbf Z_p$, and for $k=-t<0$ we have $p^t F'_{kj}\in p\mathbf Z_p$. Indeed in (6) write $l=m+b$ in the first case and $l=m+b+t$ in the second. Then $q(p-1)\le p-2+l$. There is no term at $l=0$, and for $l\ge1$ we have $p-2+l<(p-1)p^l$, as seen first at $l=1$ and then by induction. Thus $v_p(q)<l$. These bounds kill both linear sums in (7). They also kill the quadratic term because
$$
           D_c-1-k-l\ \ge\ \max(0,-k)+\max(0,-l).
$$
This contradicts (4) and proves the first range.

**The finite central calculation.** We now assume $c\ge5$ and
$$
                            c+1<(p-1)p^3.                              \tag{8}
$$
This allows arbitrary $d$ satisfying the stated deletion rule. In either linear sum of (7) count $t=\max(0,-k)$ where $k$ is the summation index. Terms of (6) with $l=t+m+b\ge3$ give zero in the reduction of (7), since
$$
         q(p-1)\le c-2+l<(p-1)p^l
$$
by (8) at $l=3$ and induction thereafter. For $l\le2$ we have $v_p(q)\le2$. Thus for these sums we use $p^2 F'$ modulo $p^3$, omitting terms with $l\ge3$ **after accounting for the factor from $L'$**. In particular exterior indices below $-2$ are irrelevant. We may supply the first two exterior indices with arbitrary permitted coefficients even when fewer pairs have been removed, since missing terms can be set to zero.

For the quadratic term of (7), the high-row bound of the correction proof gives
$$
 v_p(F'_{ik})\ \ge\ g_c-D_c+k+[c\text{ even}].
$$
Together with the estimate on $C'$ this makes the quadratic term zero modulo $p$ for even $c$. For odd $c$ the product is integral term by term and one needs only the reductions of
$$
                 p^{g_c-1-k}F'_{ik},\qquad p^{g_c-1-l}F'_{lj}.
$$
They vanish at $g_c-1-k\ge2$ or $g_c-1-l\ge2$, respectively. Indeed for $b'=g_c-1-k\ge0$, the bound on a row at distance $b'$ above $g$ in the earlier elementary-divisor proof, §3, gives $v_p(F'_{ik})\ge-\lceil b'/2\rceil$ by symmetry. This uses only the original indices, so it applies also to the omitted coordinates. No outer entry is required because $g_c\ge2$. The program keeps up to three inner coordinates at this end, including a harmless extra zero. These entries use the same truncation of (6) with $t=0$.

To compute the retained coefficients it suffices to use $P_1$ modulo $p^2$ and $P_2$ modulo $p$. The relation $P(T)P(-T)=1$ gives $P_2=P_1^2/2$. If $Q_c(z)$ is the product over the retained parameters, then
$$
                 P_1\equiv \binom{c/2}2-[z^{c-2}]Q_c(z)\bmod p .
$$
Indeed for the original order the formula follows by comparing degree two in the Laurent equation. Adding a pair $(0,1)$ modulo $p$ increases both subtracted quantities by $c/2$ at that step. We allow all $p$ lifts of $P_1$ unless $c<p^2(p-1)$, in which case $q<p^2$ in every term retained in (6), and all those lifts have identical effect on (7) modulo $p$.

## 5. Linear system and exhaustion

The [program](center.py) uses only the standard library. In the code the local variable d is the retained order $c$, and a counts argument lists the multiplicities of pairs $(-j,1+j)$, $0\le j<(p-1)/2$. All remaining entries are half residues. The checks below use (8) and the largest retained order is 51.

For each $h=5,\ldots,50$ enumerate all complementary patterns without the pair $(0,1)$ in size $h$. Usually take $c=h$. If the pattern has only half residues and $(p,h)$ is one of the four exclusions in the theorem, either there is no such pair in the original data, the stated exclusion, or one can retain a single pair $(0,1)$ and take $c=h+2$. All other such pairs are removed. Sizes below five are covered by $h\le p$, except possibly $p=3,h=4$. In the latter case (4) would require a nonzero alternating matrix of size one, which is impossible.

Here are the precise tests.

1. Compute $U_c$ using the digit recurrence and the polynomial kernel. For $p\ge5$ an optional preliminary rank test uses the first $g_c$ monomial columns. Before multiplication by the unit prefactor, row $i$ of column $j$ equals
$$
        -\sum_{l\ge1}\binom{i+l(p-1)}i
                    [z^{i+l(p-1)-j}]D_0(z),
$$
   with $D_0$ the digit polynomial at order $c$. This follows from the power sums in $\mathbf F_p$. Its degree is $c(p-1)/2$. An invertible square excludes $Z_c\ne0$ by (1).
2. Otherwise reduce the rows of $U_c$ using pivots from left to right, so $A=B_0 U_c$ with an invertible $B_0$ and pivot columns $j_b$. Write $Z_c=B_0^t Z' B_0$. In positions starting with zero in the increasing list of the $2g_c$ columns, the only free pairs for $Z'$ have $j_b+j_l\ge2g_c$, by (1) applied at the pivots. These positions account for the omitted index at even order. Conversely entries on these pairs automatically satisfy the triangular support, since the pivot is the first nonzero position of each row. Use the indicated symmetry of $Z'$, with zero diagonal in the alternating case. The matrix $N_c$ is now an explicit linear function of those variables.
3. Multiply (7) by $p^2$ and impose equality with $p^2 Z_c$ modulo $p^3$. For $k<i$ in the first sum use
$$
       L'_{ki}=p^{i-k-1}\big((N_c)_{ki}+p y_{ki}\big)
$$
   with a free higher digit variable, interpreting $(N_c)_{ki}=0$ at negative $k$. Use the same variables in the transposed sum. Only differences through three occur and only the first two require $y$. The diagonal lifts are also free. In the quadratic term only the indicated leading digits occur. Consequently this is a **linear system modulo $p^3$**. One triangle is sufficient. The residues of the unknowns in $Z'$ may be lifted arbitrarily in the linear expressions for $N_c$, because any change by $p$ can be absorbed in $p y_{ki}$ where it matters.
4. Eliminate a unit pivot from every remaining row, keeping its equation modulo $p$ for the final reduction. When no unit pivot remains, divide both the remaining rows and the modulus by $p$, then continue. The saved equations describe all reductions, since the free coordinates can be lifted and the pivot equations solved in reverse order at their respective moduli. Project to the $Z'$ and diagonal coordinates. To permit any lift of $P_1$ take the linear span of the resulting spaces. This enlargement only weakens the test.
5. If any nonzero $Z'$ is still possible, apply (2) on this space. For each nonempty class of pairs $(-j,1+j)$ allow the sum of the first lift digits of their first entries to take all $p$ values. This suffices since each complementary pair contributes
$$
    (z-j+pt)(z+1+j-pt)
          \equiv(z-j)(z+1+j)+pt(1+2j)\pmod{p^2}
$$
   to the parameter polynomial. A pair of half residues contributes no variation at this precision. The only possible unpaired parameter is exactly $1/2$. The digit ratios are products of that polynomial at successive translates divided by unit polynomials. Thus these lift choices exhaust (2), even if the original denominators have no size bound.

The [table](center.txt) counts patterns by the reduced size $h$. The fourth column counts patterns passing to step 5. The fifth counts the parameter lifts used there, and the last counts patterns where one extra pair is retained. No nonzero $Z'$ survives. By (4) this proves the theorem.

For seven of the cases that use the second digit, [a separate implementation](check_center.py) works with the full entries of $Z$, uses the ungrouped correction formula and computes inverse images of lattices through successive digits. Its [output](check_center.txt) confirms the exclusion with independent lift conventions. The last check in the main table concerns the actual data in [the structural example](overlap-example.md). Their low square in order 60 at seven has rank 29, so the true transfer has integral projection by the earlier injectivity theorem.
