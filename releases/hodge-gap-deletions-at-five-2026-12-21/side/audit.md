# Auditing the pure branch and the normalized quotient

## 1. What the three examples certify

In the preliminary screen the pure $2,3,4$ examples are numerical checks with $C=\varnothing$. The mixed-modulus theorem has a separate hypothesis $a_5\ge2$ and gives no linear condition here.

Set $F(m)=\sum_{j<m}A_2(j)^x A_3(j)^y A_4(j)^z$ for the three standard orbits. Write
$$
 D_s=F(5^s)F(5^{s-2})-F(5^{s-1})^2,\qquad
 B=F(50)F(5)-F(25)F(10).
$$
[An integer binomial check](audit_samples.py) verifies the stated values of $v_5(D_2)$ and $v_5(B)$ using $A_2(j)=\binom{2j}j/4^j$, $A_3(j)=\binom{2j}j\binom{3j}j/27^j$ and $A_4(j)=\binom{2j}j\binom{4j}{2j}/64^j$. [Output](audit_samples.txt).

A [second program](audit_higher.py) uses the three rational consecutive-term recurrences and tracks numerator and denominator orders separately. Its unit parts are evaluated modulo $5^{15}$, with no division by nonunits. The [higher checks](audit_higher.txt) give

| $(x,y,z)$ | $v_5(D_2)$ through $v_5(D_6)$ | $v_5(B)$ | $D_5\bmod5^8$ |
|---|---|---:|---:|
| $(20,20,60)$ | $4,5,6,7,8$ | 5 | 78125 |
| $(40,20,40)$ | $4,5,6,7,8$ | 5 | 156250 |
| $(20,40,40)$ | $3,4,5,6,7$ | 4 | 328125 |

The second-layer checks alone do not identify the actual unit eigenvalue. If a single integral $\gamma$ satisfies $F(5^j)-\gamma F(5^{j-1})\in5^{2j}\mathbf Z_5$ at $j=s-1,s$, elimination gives $5^{2s-2}\mid D_s$. At $s=5$ all three examples violate this necessary condition. This excludes simultaneous precision $2j$ on the two layers. It does not give a geometric counterexample.

## 2. Independent verification of the ordinary empty-core argument

[The independent calculation](audit_empty.py) forms the active unscaled jets modulo 25 through degree five. It interpolates eleven rational values at $0,\ldots,10$ of each series on $5T$. Truncation error at these arguments has order at least 11. The Lagrange denominators divide $10!$ and cost at most two digits. Dividing the coefficient of $T^i$ by $5^i$, $i\le5$, still gives more than two digits. All logarithm coefficients used here are computed explicitly from the first three normalized entries. Division of the two paired series directly gives the jet of their ratio including its constant correction.

For the two exceptional phase classes with labels $10111$, use the whole normalized quotient matrix $D$ through size five, including the correction from row five in its last row. In the equation
$$
       D E=R^{-1}E R D,\qquad R=\operatorname{diag}(1,5,\ldots,5^4)
$$
one knows $E$ must be upper triangular with prescribed diagonal $\Xi$. Solve first for $Q=D^{-1}\Xi D\bmod 5$. Then $R^{-1}ER$ through modulus 25 must be $\Xi+5J$ where $J$ consists of the first superdiagonal of $Q$. Solve again for $D^{-1}(\Xi+5J)D\bmod25$ and check its entire lower triangle and diagonal directly. The [output](audit_empty.txt) excludes all 500 representatives in each of the two classes. This check is independent of the choice of right eigenvector and the single left constraint. Keeping only the right constraint can miss the equality $D_{10}=5\bar E_{12}D_{20}\bmod25$ from column zero.

The same calculation uses inversion of the constant translation operator on cubics to recompute the four-dimensional cuts. It checks all three phase tables, the four choices of degree labels, and the five reflection cases. In the centered comparison the nonzero digit of the constant of $\phi_{3,1}/\phi_{4,1}-1$ must be retained. Where $k=5$ the first variation through row three uses the precision bound $e+4$ in the tail, while the last row only needs a bound on the order of the variation. These orders suffice for the two column constraints.
