# Short support and the missing residue

**Result.** Under the geometric assumptions of [the first-correction argument](FIRST.md), a gap $r\ge2$ is impossible for $16\le a\le35$ if either no parameter has residue 4 at five, or there is such a parameter and $h\le8$. Together with [the long-prefix calculation](../bound/TWO-ROWS.md) this excludes every core at these deletion counts. The earlier [positive integer bound](../../hodge-gap-deletions-at-five-2026-12-21/snf/POSITIVE-SUMS.md) suffices to restrict the upper end to 35. No claim about smaller deletion counts is needed here.

The [checker](exceptions.py) is standalone and uses Python 3.10+ with integer arithmetic. The assertions are explicit exceptions and remain active under optimization.

## 1. Crossing precisions

Write $u=1$ for the logarithmic row $L=\log(M^4)/5$ and use the odd moment rows $T_u$ for $u=3,5,\ldots$. In a word of indicators with $\chi_0=1,\chi_1=0$, denote by $j_u$ the first crossing at distance $u$. Omit a row without a crossing. For each remaining row its loss $\ell$ means divisibility by $5^{a-\ell}$. We use
$$
 \ell_1=1,\qquad
 \ell_u=j_u+c_u-v_5(u)\qquad(u\ge3),                           \tag{1}
$$
where $c_u=u$ for $u\equiv3\bmod4$ and $c_u=u-1-v_5(u-1)$ otherwise. These are the rows of [the odd-step proof including its additional precision](../../hodge-gap-deletions-at-five-2026-12-21/snf/ODD-STEPS.md) when $G\ge a$.

Suppose residue 4 occurs. The first-correction formula (4) improves (1) by decreasing $\ell_u$ by one whenever $Q_{j_u+u}=0$. For $u=1$ this follows from $P_1=-5L$. Here are details for all positive odd $u\ge3$. In a term of $[T^u]\log P$ having $m_i$ parts of size $i$, the combinatorial multiplier has absolute value $(t-1)!/\prod m_i!$, where $t=\sum m_i$. Multiplication by any positive $m_i$ makes it integral. Therefore if the multiplier loses $e>0$ digits, every positive $m_i$ is divisible by $5^e$. Follow the parts in any order from $j=j_u$ and choose a crossing $l\to l+i$. This part contributes at least $a-l$ digits, the preceding parts at least $l-j$, and all remaining parts at least their lengths. If the crossing is last it gains one digit by $Q_{j+u}=0$. If it is earlier, the remaining lengths sum to at least one. Every other occurrence of the same part gains at least one over its length since $v_5(P_i)\ge a-l>i$. Thus there are at least $5^e-1\ge e$ further digits when needed. This proves $v_5([T^u]\log P)\ge a-j+1$. The moment formula in [the first-correction argument, §3](FIRST.md) proves the improved loss. At fixed $u$ the improved loss is nondecreasing in $j$, even when membership in the support of $Q$ changes.

## 2. The finite root multiplicities

By [the elementary range bound](../../hodge-gap-deletions-at-five-2026-12-21/snf/range.md) one need only inspect $5<m<3600$ prime to five. Direct counting leaves 255 denominators with $a_m\le35$. Of these only 6 and 12 lack residue 4. If the entire list lacks residue 4 it has the form
$$
 xO_2+kO_6+(a-k)O_{12},\qquad 0\le k\le a .
$$
When $x=0$ and $k=a$ the logarithmic loss already contradicts $v_5(L(6))=2$ and $2+v_5(a)<a-1$. All other such lists have $G\ge a$ and are excluded using just the one unknown $x$ and the first sixteen positions in (1). This covers the only possible dimension defect in this branch. In the rest of the proof residue 4 occurs.

Record a core by the five multiplicities $f_s$ of the factors $T+s$ of $Q$ for $s=0,\ldots,4$. The contribution of $O_m$ counts $1\le j<m/5$ coprime to $m$ with $j/m\equiv s\bmod5$. The term $j=1$ ensures a nonzero $s$. If $h\le8$, the polynomial $aQ-TQ'$ has degree at most eight and is divisible by $\prod_{f_s>0}(T+s)^{f_s-1}$, of degree at least $a-5>8$. It vanishes. Every nonzero coefficient of $Q$ thus has degree congruent to $a\bmod5$. Hence
$$
       f=(a\bmod5,0,0,0,0)+5g,\qquad \sum g_s=\lfloor a/5\rfloor .
$$
The checker enumerates all such vectors and applies the parity restriction and the vanishing of $Q_2$ from the first-correction argument. For all shapes except
$$
                       f=(a-20,5,5,5,5),                         \tag{2}
$$
a direct enumeration of sorted denominators, subtracting their contributions until the remainder is zero, suffices. The nonempty counts are 3,475 at $a=16$, 404 at 25, 25 at 26 and $51-a$ at $28\le a\le33$. All are rejected by the sixteen-position check below.

## 3. Linear elimination and complementary lists

A loss vector gives one simultaneous system on the same three unknowns $x,y,z$ for the low orbits. First use sixteen positions. The checker enumerates all words beginning with $1,0$ and satisfying the prescribed prefix through $h$ if $h>0$. For each odd distance the least set bit of the word XOR its right shift, cut to the common length, gives the first crossing. Loss 999 means no row. It is enough to keep the coordinatewise maximal loss vectors because they give weaker necessary conditions. The counts for $h=0,3,4,5,6,7,8$ are $80,41,27,15,9,8,4$. The improvement from §1 may also be applied to these vectors by monotonicity.

Use the power-limit representative
$$
 L(m)\equiv \frac{M_m^{4\cdot5^{45}}-1}{5^{46}}\pmod{5^{45}}.
$$
Evaluate the numerator modulo $5^{91}$. In the exponential expansion all terms after the first have order at least 92 before division. Since $a\le35$ the lifted entries can be used as integers in every necessary congruence.

For each four-row set $U$ let $\lambda_u$ be the signed cofactors of the three low columns. Write $t_1(m)=L(m)$ and
$$
 A_m=\sum_{u\in U}\lambda_u t_u(m),\quad
 \nu=\min_{m\ {\rm in\ the\ inventory}}v_5(A_m),\quad
 q=\nu+\max_{u\in U}(\ell_u-v_5(\lambda_u)).
$$
The integer lifts cancel the three free columns exactly. A necessary condition is
$$
                \sum_{m>5} k_m (A_m/5^\nu)\equiv0\pmod{5^{a-q}}.  \tag{3}
$$
Only positive exponents matter. The checker uses a greedy selection of rows for speed and then verifies directly that every vector entails at least one selected condition. When a row serves several vectors its largest required loss is used in this preliminary filter.

For (2), partition the allowed denominator types by whether they contribute a factor $T+3$. On each side enumerate every submultiset bounded by $(8,5,5,5,5)$ coordinatewise. For each new type process existing vectors in decreasing total size and append every possible positive multiplicity, so a vector just enlarged cannot be enlarged again in the same pass. There are 363,935 and 281,283 records. Every denominator used here is checked to be smaller than 512, allowing an injective base-512 encoding. For each selected (3), pair lists with complementary root counts and opposite residues. The partition by type is unique, so every valid core is generated. The union of the matching cores is tested on all available four-row conditions and on the simultaneous equations.

The simultaneous check multiplies row $u$ by $5^{\ell_u}$ modulo the common modulus $5^a$. It records row operations by appending the correspondingly scaled identity. At each step use a nonzero pivot of minimum valuation $v$ among the remaining free entries. All coefficients of the pivot row are divisible by $5^v$, so its transformed constant must vanish modulo $5^{\min(a,v)}$. Subtract integral multiples of the pivot row to clear that column, and remove the pivot row. With no remaining free entries, the constants must vanish modulo $5^a$. All row operations can be recorded modulo $5^{45}$ since the entry being divided by the pivot power is an integer representative divisible by that power and every operation clears the intended coefficient modulo $5^{45}$. Only necessary conditions are used.

| $a$ | $h$ | all cores of (2) | selected conditions | after sixteen labels | after all $a$ labels |
|---:|---:|---:|---:|---:|---:|
|20|0|109685|373|36|1|
|21|0|929532|599|52|0|
|23|3|8360110|1|0|0|
|24|4|12123361|0|0|0|
|25|5|11297341|0|0|0|
|26|6|6787063|0|0|0|
|27|7|2662688|0|0|0|
|28|8|685624|0|0|0|

The final check at 20 and 21 uses $Q=T^{a-20}(T^{20}-1)$, so every odd moment crossing gains one digit. The logarithmic row gains one digit for $a=20$. Enumerating all $2^{a-2}$ words gives respectively 52,986 and 86,900 distinct loss vectors, with 346 and 525 coordinatewise maximal vectors. For the dominance test, each coordinate and threshold has a bit set for every retained vector meeting that threshold. Intersecting these sets tests dominance simultaneously in all coordinates.

## 4. The last core

The only remaining list of denominators with repetitions is
$$
             (6,6,6,8,9,12,12,13,16,17,18,18,19,24).
$$
At $a=20$ its only passing maximal loss vector for $L,T_3,\ldots,T_{19}$ is
$$
                 (0,2,2,13,14,17,\infty,\infty,\infty,\infty).
$$
Thus the first three rows hold simultaneously modulo $5^{18}$. Their determinant on $O_2,O_3,O_4$ has valuation two. Cramer's rule forces the least nonnegative residues of $x,y,z$ modulo $5^{16}$ to be
$$
                  (80815975730,\ 120261582363,\ 107112954868).
$$
Let $X$ be the number of entries of residue 3, and $W$ that of residue 4, also equal to the number of residue 2. Adding the core gives
$$
       X\equiv80815975750,\qquad W\equiv227374537250\pmod{5^{16}}.
$$
In particular $t=125$ divides both, $X/t$ is a unit, and $W\ge 2t$ by nonnegativity. We have $G\ge a+2t$ since $d=2a+2W+X$ and $X>0$.

To see the contradiction directly, apply [the normalized digit formula](../../hodge-gap-deletions-at-five-2026-12-21/framework.md) modulo five. Only digits zero and one contribute below degree $a+2t$, since digit two and above have at least $a+W$ zero factors. The zero-digit weight $A(T)$ is $1\bmod T^t$. Indeed the $a$ pairs of residues 0 and 1 contribute $(1-T^4)^a$, cancelled by their output unit, while the remaining powers have exponents divisible by $t$. The digit-one weight is
$$
 A(T)T^a(1+T)^{-a}V(T),\qquad
 V(T)=\beta\frac{(1+T/2)^W(1+T/3)^X(1+T/4)^W}{(1+T)^{2W+X}},
 \qquad \beta=3^{X+W}.
$$
This follows by multiplying the zero-digit weight by the single-digit ratio $\prod_\alpha (T+\alpha)/(1+T)^d$. Hence $H_{00}=1$, $H_{01}=0$, $H_{a0}=H_{a1}=\beta\ne0$, using $t>a$.

On inputs $T^a f(T)$ divide the output by $T^a$ and remove the unit $A(T)$. The resulting operator is $f(T)+V(T)f(T+1)$. The first $a$ rows had a lower unitriangular leading square and zero entries to its right. If $\beta\ne-1$, size $a+1$ is therefore invertible. Otherwise write $V(T)=V_0(T^t)$ by Frobenius. Then $V_0(0)=\beta$, $V_0'(0)=\beta X/t\ne0$ in $\mathbf F_5$, since $1/2+1/4-2=0$ and $1/3-1=1$ there. Group the next $2t$ degrees by residue modulo $t$. On $T^j f(T^t)$ the output residue is at most $j$, with diagonal block the two-dimensional operator for $V_0$. Its determinant at $\beta=-1$ is $-\beta V_0'(0)\ne0$. Thus the size $a+2t$ square is invertible. In either case row $a$ violates the two-column condition, completing the proof.
