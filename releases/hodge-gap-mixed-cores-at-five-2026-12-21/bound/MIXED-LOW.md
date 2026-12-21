# A small determinant for large leading squares

Assume the local filtered comparison at five, complete primitive orbits, lower parameters one, argument $+1$ and an actual polarized endpoint projector preserving the degree flag. We first prove a digit obstruction independently of the arithmetic rows. We then apply it to all cores supported on at least two distinct high denominators in the long-label branch at $13\le a\le15$.

## 1. Compression by a common power of five

Let $n_i$ count the upper parameters of residue $i$ modulo five. By complementarity write
$$
 n_0=n_1=a,\qquad n_2=n_4=W,\qquad n_3=X,\qquad
 d=2a+2W+X,\qquad G=\lfloor(d-1)/2\rfloor.
$$
Here $X,W$ include the contributions of the core. Take $a\ge2$, $W\ge1$ and put
$$
 q=5^{\min(v_5(X),v_5(W))},\quad x'=X/q,\quad w'=W/q,\quad
 \Gamma=3^{X+W}\in\mathbf F_5^\times,
$$
with $v_5(0)=+\infty$. Define $s=2$ if $5\nmid x'$ and $s=3$ otherwise.

**Lemma.** Suppose $W\ge sq$, $G\ge a+sq$ and $q\nmid a(a-1)$. Then $r=1$. In particular these conditions hold if $q>a$, $v_5(X)=v_5(q)$ and $W\ge2q$. Indeed in this last case $X\ge1$ and $G=a+W+\lfloor(X-1)/2\rfloor\ge a+2q$, including equality at the boundary.

**Proof.** For a residue giving least representative $r=[\alpha-1]_5$ write $D_\alpha(T)=\prod_{j=1}^r(1+T/j)$. Let $D_2$ denote this polynomial for residue 3 and $D_4$ the product for the two residues 2 and 4. The complete digit polynomial is
$$
 D(T)=(1-T^4)^aD_2(T)^XD_4(T)^W.
$$
For the shifts $b=2,3,4$ the first factor vanishes to order $a$ at $b$ and $D_4(T+b)$ to order at least one. Therefore all three contributions vanish in every leading square of size at most $a+W$.

The active shifts give the operator
$$
 Hh=f(T)h(T)+g(T)h(T+1),\qquad
 f(T)=(1-T^4)^{-d/2}D(T),\quad
 g(T)=(1-T^4)^{-d/2}D(T+1).
$$
Here $H$ denotes the normalized reduction. The common output factor is essential for the column entries. The polynomial factors telescope to
$$
 \frac{g(T)}{f(T)}
   =\prod_\alpha\frac{T+\bar\alpha}{T+1}
   =\frac{T^a}{(1+T)^a}R(T^q),\qquad
 R(Z)=\Gamma(1+Y)^{x'}(1+Y^2)^{w'},\quad Y=\frac{Z}{1+Z}.
$$
The last identity uses Frobenius and the two equalities in $\mathbf F_5(Z)$
$$
 \frac{Z+3}{Z+1}=3(1+Y),\qquad
 \frac{(Z+2)(Z+4)}{(Z+1)^2}=3(1+Y^2).
$$
In particular $f\in1+T^q\mathbf F_5[[T^q]]$ because the factor $(1-T^4)^a$ cancels, and $g$ begins in degree $a$ with coefficient $\Gamma$.

To compute a leading determinant of size $a+n$, multiply the output by $f^{-1}$. This preserves the determinant as $f(0)=1$. The first $a$ rows form an identity block with zero upper right block. On the last $n$ columns write the input as $T^a b(T)$. Removing $T^a$ from the output gives exactly
$$
 b(T)\longmapsto b(T)+R(T^q)b(T+1)\pmod{T^n}.
$$
If $\Gamma\ne-1$ take $n=1$. The determinant is $1+\Gamma\ne0$. Otherwise take $n=sq$ and write $b(T)=\sum_{j=0}^{q-1}T^j b_j(T^q)$ with $\deg b_j<s$. Translation sends $T^j b_j(T^q)$ to $(T+1)^j b_j(T^q+1)$. Grouping rows and columns by $j$ gives a triangular block matrix with $q$ equal diagonal blocks for
$$
 c(Z)\longmapsto c(Z)+R(Z)c(Z+1)\pmod{Z^s}.
$$
If $s=2$, the block is $\left(\begin{smallmatrix}0&-1\\ R_1&R_1\end{smallmatrix}\right)$, of determinant $R_1=\Gamma x'\ne0$. For $s=3$ one has $R_1=0$ and $R_2=\Gamma w'\ne0$. The three rows are $(0,-1,-1),(0,0,-2),(R_2,R_2,R_2)$, with determinant $2R_2$. Thus the required leading square is invertible in every phase.

For the original operator, row 0 in the first two columns is $(1,0)$. Row $a$ is
$$
        (f_a+\Gamma,\ f_{a-1}+\Gamma)=(\Gamma,\Gamma)
$$
since neither $a$ nor $a-1$ is divisible by $q$. If $r\ge2$ the normalized quotient gives $(1-\chi_i)H_{i0}=0$ and $\chi_i H_{i1}=\lambda H_{i0}$. Row 0 gives $\lambda=0$, contradicting row $a$. This proves the lemma.

The determinant part also applies when $q\mid a(a-1)$, including $q=1$. In that case it suffices to check $(f_a+\Gamma)(f_{a-1}+\Gamma)\ne0$ directly. Additional columns in the initial lower triangular block can also be used when their labels are known.

## 2. Application to cores with several denominators

Retain the hypotheses of the [two-congruence test](TWO-ROWS.md) concerning the local realization and the initial labels, now taking $13\le a\le15$. Suppose that some upper parameter has residue 4, $h\ge9$, and $C$ uses at least two distinct denominators greater than five. We use the first correction lemma for the initial pattern through $h$, for $Q_2=0$, and for the common parity of the nonzero $Q_i$ for $2\le i<a$. Under these hypotheses **a gap $r\ge2$ is impossible**.

The same positive and signed congruences apply at these smaller weights. To enumerate precisely this class choose the first index and its entire positive multiplicity, leaving strictly positive weight and only strictly later indices for the rest. This makes single-orbit cores absent from the search. The remaining multisets are generated in nondecreasing index order. The table lookup at weight at most five is as in the [higher-weight calculation](two_rows.py).

The rows of the following table record successive necessary conditions. In the third numerical column, $h\ge9$ is imposed on the actual polynomial of the core. The free orbits contribute no zero residues. A shorter pattern is outside this calculation.

| $a$ | positive row | both rows | $h\ge9$ | $Q_2=0$ | common parity | additional minors |
|---:|---:|---:|---:|---:|---:|---:|
| 15 | 25468 | 3 | 3 | 0 | 0 | 0 |
| 14 | 59579 | 83 | 83 | 21 | 0 | 0 |
| 13 | 136465 | 1095 | 1094 | 226 | 102 | 5 |

For the last column use $\delta=0$ at odd $h$ and $\delta=1$ at even $h$. For $u\in\{7,9,11\}$ with $u+\delta\le h$ the crossing from $\delta$ gives $v_5(T_u)\ge a-\delta-c_u$, with $c_7=7,c_9=8,c_{11}=11$. The last cofactor of the first column of $\Delta_u(C)$ has valuation two. The other three terms have valuation at least $a-\delta-4$. Consequently
$$
       v_5(\Delta_u(C))\ge a-\delta-c_u+2 .
$$
The proof uses only these homogeneous rows.

Each remaining core has $a=13$. Write $x,y,z$ for the multiplicities on $O_2,O_3,O_4$. The three rows $L,t_3,t_5$ on the whole list vanish modulo $5^8$ and their determinant on the free columns is $100\bmod125$. Cramer's rule gives the three individual residues modulo $5^6$, denoted by $x_0,y_0,z_0$ in the interval $[0,5^6)$. Put
$$
 X_0=x_0+n_3(C),\qquad W_0=y_0+z_0+n_2(C).
$$
These are simultaneous lower bounds for $X,W$ as well as representatives modulo $5^6$. The sum defining $W_0$ must be retained without reducing it again when applying the lower bound.

| High denominators with repetitions | $x_0,y_0,z_0$ | $X_0$ | $W_0$ | $q$ | $a+2q$ |
|---|---|---:|---:|---:|---:|
| 7,8,13,16,18,23,42 | 6911,5736,3774 | 6925 | 9525 | 25 | 63 |
| 14,17,18,18,28,42,42 | 7136,4492,15068 | 7150 | 19575 | 25 | 63 |
| 6,7,11,12,13,14,46 | 4488,12651,837 | 4500 | 13500 | 125 | 263 |
| 6,6,7,7,7,8,9,18,18,33 | 9663,15092,13920 | 9675 | 29025 | 25 | 63 |
| 6,8,8,12,12,24,24,31 | 6236,15001,3737 | 6250 | 18750 | 3125 | 6263 |

For every row $q=5^{v_5(X_0)}<5^6$ divides $W_0$, so $v_5(X)=v_5(q)\le v_5(W)$. We have $q>13$ and $W\ge W_0\ge2q$. All five cases contradict the lemma. The largest square is certified by a two-dimensional calculation.

The [checker](mixed_low.py) requires only [two_rows.py](two_rows.py) in the same directory and the Python standard library. Run `python -B mixed_low.py` and compare with the [execution record](mixed_low.txt).
