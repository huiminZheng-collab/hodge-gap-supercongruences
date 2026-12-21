# All layers at three under the geometric hypotheses at one

This is a computer-assisted deduction from the earlier local comparison and even-order theorems. The new tests constrain the gap itself. They do not require proving integral projection in all odd orders.

## 1. Statement

Take $d\ge3$ upper entries in $(0,1)$, a multiset of complete primitive rational orbits with denominators prime to $3$. All lower entries are one and the argument is $+1$. Write
$$
 A_j=\prod_{\alpha}\frac{(\alpha)_j}{j!},\quad F(N)=\sum_{0\le j<N}A_j,\quad
 a=\#\{\alpha:\alpha\in3\mathbf Z_3\},\quad h=d-2a .
$$
The deleted pairs have residues $0,1$. The $h$ retained entries have residue $2$. Assume $F(3)$ is a unit. We use exactly [the local geometric hypotheses in the earlier statement](../hodge-gap-ternary-reflection-2026-12-20/README.md), §1. In particular the ordinary open Kummer realization has transfer $B=3^{d-1}\Phi^{-1}$. There is an actual Frobenius-stable subspace $A$ of the pure part containing the top class, with the induced filtration, weak admissibility, symmetric degrees with simple endpoints $0,d-1$ and the stated polarization and comparison. Let $r$ be its first positive Hodge degree and $\gamma$ the unit eigenvalue. The Hodge degrees in this flag occur without repetitions.

**Theorem.** Under these assumptions,
$$
 F(N3^s)-\gamma F(N3^{s-1})\ \in\ 3^{rs}\mathbf Z_3
                         \qquad(N,s\ge1).                         \tag{1}
$$
More precisely, for $a\ge3$ the gap satisfies $r<a$ and the bound improves to $rs+1$. For $a=1,2$ and odd $h$, one has $r\le a+1$.

**Reduction.** The case $a\ge3$ follows from [the moment obstruction](moment-obstruction.md) and [the centered iterates](jordan-and-iterates.md), including the finite checks specified there. For $h$ even use [the earlier even-order theorem](../hodge-gap-ternary-reflection-2026-12-20/README.md), §2. For odd $h$ and $a=0$ we have $F(3)\equiv1+(-1)^h=0\bmod3$. It remains to prove the gap bound for $a=1,2$ and odd $h$. It implies (1) by the [tail estimate](../hodge-gap-descent-at-one-2026-12-20/challenge/small-extension.md) §4, since $a\ge r-1$. Alternatively, for $r\le a$ the centered-iterate argument already gives $rs+1$.

We argue by contradiction. For the rest of the proof put $R=a+2$ and suppose $r\ge R$.

## 2. Two precision bounds from the same quotient

Use the Tate algebra $\mathcal T=\mathbf Q_3\langle z\rangle$ with unit ball $\mathcal T^0$. Write $U$ for the digit operator of [geometric descent](../hodge-gap-descent-at-one-2026-12-20/descent.md), §§2–3, and put
$$
 X_s=U^s1,\quad x_s=X_s(0),\quad
 Y_0=1,\qquad Y_s=X_s-\gamma X_{s-1}\quad(s\ge1).
$$
Here $x_s=F(3^s)\equiv1\bmod3$, since $Uf\equiv f(0)\bmod3$ on the unit ball. Set
$$
 P_V(T)=\det(1-TB\mid V),\qquad
 I(T)=\frac{P_A(T)}{1-\gamma T}\prod_{j\ge d}(1-3^jT).
$$
In this notation $V$ stands for any indicated stable space or quotient. For every continuous integral linear output $\lambda$ on $\mathcal T^0$, the cofactor identities (4)–(6) of geometric descent give
$$
 \begin{aligned}
 \mathscr B_\lambda(T)
  &=\det(1-TU)\sum_{s\ge0}\lambda(X_s)T^s
    =P_{H/A}(T)\mathscr E_\lambda(T),\\
 \mathscr E_\lambda(T)&=I(T)\sum_{s\ge0}\lambda(Y_s)T^s,\qquad
 v_3([T^s]\mathscr B_\lambda)\ge s(s+1)/2.
 \end{aligned}                                                    \tag{2}
$$
Here $H$ is the full finite quotient. Indeed the minor bound uses only integrality of the output replacing the constant row. For cancellation, the input lifts to $(1,0)\in A\oplus\mathcal T$ in the block decomposition of descent (3), so the restricted cofactor is entire for any such output. Thus (2) also applies to each individual coefficient functional with the same estimates.

The first $a$ slopes of $U$ are $0,\ldots,a-1$. For $i\le a$ the leading principal minor on indices $0,\ldots,i-1$ is a unit after dividing row $j$ by $3^j$. In these rows the normalized matrix modulo three is triangular with diagonal one, since each positive digit contains $X^a$ modulo three in the unscaled variable $X$. Other principal minors of size $i$ cost strictly more, and the row bounds continue thereafter. This proves the assertion by the Newton polygon. The slopes $1,\ldots,a-1$ therefore occur on $H/A$, since the nonunit slopes on $A$ are at least $r$ by weak admissibility and polarization, and the infinite tail starts at $d>r$.

For $q=a,R,R+1$ rescale $T$ by $3^{-q}$. The minimum coefficient valuation of $\mathscr B_\lambda(T/3^q)$ is at least $-\binom q2$ by (2). That of the polynomial $P_{H/A}(T/3^q)$ is at most $-\sum_{i=1}^{a-1}(q-i)$ by its slopes. Multiplicativity of the Gauss norm for the entire factors gives
$$
 v_3([T^s]\mathscr E_\lambda)\ \ge\
 qs-\binom{q-a+1}{2}.                                          \tag{3}
$$
For $q=a,R$, $I(T/3^q)$ is integral with constant term one. Inverting as a formal series and applying (3) gives
$$
 \operatorname{ord}(Y_s)\ge\max(as,Rs-3),                        \tag{4}
$$
where order means minimum coefficient valuation. At $q=R+1$ we retain (3) for the product in (2), with loss six.

## 3. One common ratio, then a minor modulo nine

Define
$$
 f_s=X_s/x_s,\quad \Delta_s=f_s-f_{s-1},\quad
 b_s(z)=3^{3-Rs}\Delta_s(z),\quad Z_s=3^{3-Rs}Y_s.
$$
For $s\ge1$ one has the exact equality
$$
              x_s b_s=Z_s-f_{s-1}Z_s(0).                         \tag{5}
$$
In particular $\operatorname{ord}(\Delta_s)\ge\max(as,Rs-3)$. We claim that some **single** $\rho\in\mathbf F_3$ satisfies
$$
 b_s\equiv\rho b_{s-1}\bmod 3\quad (s\ge4),\qquad
 b_4b_6-b_5^2\equiv0\bmod9 .                                    \tag{6}
$$
Both are identities in the integral Tate algebra. This is stronger than separate order bounds at each layer.

If $A$ has at least two positive slopes, the two smallest, counted with multiplicity, have sum at least $2R+1$ by the Hodge polygon at abscissa three and the distinct induced degrees $0,r,\ldots$. If there is only one, the next available slope in $I$ is at least $d\ge R+1$. Thus
$I(T/3^R)\equiv1-\rho T\bmod3$.
The series $I(T/3^R)\sum_{s\ge0}Z_sT^s$ has coefficient order at least $s-3$ by (3) at $q=R+1$, tested coefficientwise in $z$. It follows that $Z_s\equiv\rho Z_{s-1}\bmod3$ for $s\ge4$. Since $x_s,f_s\equiv1\bmod3$, (5) gives the first assertion of (6).

If $\rho=0$, all of $b_4,b_5,b_6$ are divisible by three, as required. Otherwise there is exactly one reciprocal root $\xi$ of $I$ of valuation $R$, lying in $\mathbf Q_3$ by uniqueness. All the remaining reciprocal roots have valuation at least $R+1$ by the same polygon inequality. Divide (2) by $I(T)/(1-\xi T)$, whose reciprocal power series is integral at scale $R+1$. Formula (3) now yields
$$
     \operatorname{ord}(Y_s-\xi Y_{s-1})\ge(R+1)s-6 .
$$
Hence $Z_s\equiv(\xi/3^R)Z_{s-1}\bmod9$ for $s\ge5$. At these indices (4) gives $x_s\equiv\gamma x_{s-1}$ and $f_{s-1}\equiv f_{s-2}\bmod9$. By (5) the common ratio for the last two steps modulo nine is $\xi/(3^R\gamma)$. This proves the second assertion of (6).

## 4. Arithmetic evaluation and the cutoff

Denote the nonhalf primitive orbit denominators by the list $\mathcal M$ and the number of half entries by $k$. Each nonhalf orbit contributes a deletion since $3/m$ is a primitive fraction. It contributes $a_m=\#\{1\le i<m/3:(i,m)=1\}$ such entries, so $\sum a_m=a$. The estimate $m\le 2(6a_m)^{4/3}<32a_m^2$ follows from §2 of the centered-iterate note. Thus direct enumeration in this range with repetitions gives
$$
\begin{array}{c|l}
 a&\mathcal M\\\hline
 1&(4),(5),(8)\\
 2&\text{the six unordered pairs from }4,5,8
         \text{ and the singletons }(7),(10),(14),(20).
\end{array}
$$
Here $k$ is odd because $h$ is odd. For integer $z\ge0$, telescoping $A_{3n+b}/A_n$ over a digit word yields
$$
 X_s(z)=\sum_{0\le j<3^s} A_{3^s z+j}/A_z.                         \tag{7}
$$
All terms are integral. At $h<51$, the full sum test at $z=0,1$ checks every list and odd $k$ with this constraint. The only skipped case is $\mathcal M=(4),k=1$, of order $d=3$, where $r\le2$ by definition. Of the remaining 72 single-deletion cases, 70 violate (4) through the necessary bound on $\Delta_s$, one violates the common ratio in (6), and one violates the minor. All 238 double-deletion cases violate the order bound. Only $2\le s\le6$ are needed here.

For $h\ge51$ we retain only digits zero and one. Indeed the digit two weight contains at least $a+h$ factors divisible by three at $3z$, one from each deleted pair and one per retained entry. The operators, their iterates on the integral ball and the normalized values agree modulo $3^{a+h}$ because the normalizing denominators are units. All tests below need at most 25 digits. We can thus use (7) with $j$ restricted to ternary words in $0,1$, throughout §§5–6. The resulting short sums are defined even for representative $k$ smaller than the original cutoff. No approximation to a full sum for such a representative is required.

## 5. One deletion

Write $k=k_0+162t$ with $k_0\in\{1,3,\ldots,161\}$ and $t\ge0$. For each word the half contribution $H$ to that word in (7) is a unit since both retained half digits are units. Hence $H^{162}\equiv1\bmod3^5$. The expansion
$$
 H^k=H^{k_0}\sum_{j\ge0}\binom tj(H^{162}-1)^j
$$
is represented by an integer-valued polynomial of degree at most three modulo $3^{17}$. The coefficient of $\binom tj$ has valuation at least $5j$. This statement uses the binomial basis throughout, since $3!$ is divisible by three.

This class of expansions is closed under sums, products and inversion of a unit with unit constant term. Indeed products of the binomial polynomials of degrees $i,j$ are integral combinations in the same basis of degrees at most $i+j$, by forward differences. In inversion one uses a geometric series about the constant term. Thus $\Delta_s(1)$ modulo $3^{17}$ has an integer-valued representative of degree at most three for every required $s$.

Each order test through $s=6$ needs $3s-3\le15$ digits. To prove uniform failure on a progression with first failing value of valuation $v$, the script checks that the values at $t=0,\ldots,6$ agree modulo $3^{v+1}$. The first four values already suffice by taking forward differences. When the order test passes to precision $3s-3$ at these points, division of the representative by $3^{3s-3}$ gives a polynomial of degree at most three taking values in $\mathbf Z_3$ on all nonnegative integers, representing $b_s(1)$ modulo nine. The common-ratio test uses its constant reduction modulo three, checked by the same differences. The determinant in (6) then has degree at most six modulo nine. Seven consecutive values suffice to prove a prescribed constant residue for every $t$.

| Nonhalf denominator | Progressions | Failed order | Failed ratio | Failed minor |
|---|---:|---:|---:|---:|
| 4 | 81 | 81 | 0 | 0 |
| 5 | 81 | 78 | 3 | 0 |
| 8 | 81 | 78 | 2 | 1 |

The last progression is $m=8,\ k=25+162t$. There
$$
       (b_4(1),b_5(1),b_6(1))\equiv(5+3t,\,2+6t,\,5)\pmod9.
$$
These formulas are checked by the same forward differences. The determinant is always $3\bmod9$, contrary to (6).

## 6. Two deletions

For the short operator $U_k$ and two positive odd multiplicities $k,k'$ put $\delta=k'-k$, $j=v_3(\delta)$ for $\delta\ne0$. We claim
$$
     3^{-s}(\Delta_{s,k'}-\Delta_{s,k})\equiv\delta z
                       \pmod{3^{j+1}\mathcal T^0}\quad(s\ge1).    \tag{8}
$$
It suffices to take $k'>k$. A half multiplies the zeroth digit by $1+3z\bmod9$ by the initial digit formula in geometric descent (8), and the first digit by a series congruent to $-1\bmod3$. Its even $\delta$th power is one modulo $3^{j+1}$ for the first digit, whose base weight is already divisible by nine. It follows that
$$
 (U_{k'}-U_k)g\equiv3\delta z g(0)\pmod{3^{j+2}\mathcal T^0}.
$$
For $g(0)=0$, one has $U_k g\equiv 3z[z]g\bmod9$. All $f_{s,k}$ agree with their counterparts at $k'$ modulo $3^{j+1}$ by iteration and unit normalization. At $s=1$ the difference of normalizing denominators vanishes modulo $3^{j+2}$, giving (8).

For the induction define $D_{s,k}=3^{-s}\Delta_{s,k}$. The recursion
$$
  D_{s+1,k}=
  \frac{U_k D_{s,k}-f_{s,k}(U_kD_{s,k})(0)}
       {3 (U_k f_{s,k})(0)}
$$
acts on integral series of constant term zero. The linear map in the variable $D_{s,k}$ is integral, reduces modulo three to $g\mapsto z[z]g$, and varies by a multiple of $3^{j+1}$ between $k$ and $k'$. This follows from the preceding congruences, using $g(0)=0$ in the difference of operators before dividing by three. This proves (8).

Put $W_s=\max(2s,4s-3)$. Equation (8) at $z=1$ shows that there is a unique odd residue class modulo $2\cdot3^{W_s-s}$ solving $\Delta_{s,k}(1)\equiv0\bmod3^{W_s}$. At each successive digit exactly one lift works, since the three lifts change $D_{s,k}(1)$ by the three distinct residues at that digit. At each layer we keep the previous constraints, lift this one test and check $z=2,3,4$ on the same representative. By (8) every test at this precision is constant on the class. The numbers of remaining lists at $s=1,\ldots,7$ are $10,10,10,2,2,2,2$.

The final modulus is $2\cdot3^{18}=774840978$. The two survivors give the following values. They hold on the whole class by (8) since $s+18\ge4s-2$ for $s\le6$.

| Nonhalf denominator | Representative $k$ | $b_3(1),b_4(1),b_5(1),b_6(1)\bmod3$ |
|---|---:|---|
| 14 | 354732505 | $2,2,2,1$ |
| 20 | 416783093 | $2,0,1,2$ |

Neither sequence admits the ratio required in (6). This excludes $r\ge R$ in every case and completes the proof of (1).

## 7. Reproduction

Run **python -B residual_lines.py** beside **multi_sieve.py** with assertions enabled. The output is [recorded here](residual_lines.txt). The implementation keeps valuations and unit parts separately to compute each quotient in (7), including at points where $A_z$ is a nonunit. It uses only integer operations modulo $3^{51}$ after removing the known powers of three. The [independent check](verify_low.py) uses factorial ratios, a different progression step of 486 for one deletion and a different lifting routine for two deletions. It needs [verify_iterates.py](verify_iterates.py). See also the [arithmetic checks for three or more deletions](jordan-and-iterates.md). The proofs rely on the earlier local comparison and even-order results and have not undergone formal verification.
