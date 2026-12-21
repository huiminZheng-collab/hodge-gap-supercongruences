# Six deletions and an empty interior support at five

Use the local filtered comparison at five with complete primitive upper orbits, lower parameters one, argument $+1$ and an actual polarized endpoint summand. Write $a$ for the number of zero residues and $Q$ for
$$
 Q(T)=\prod_{\alpha\equiv0\bmod5}(T+\overline{\alpha/5}).
$$
Suppose $a=6$ and $[T^i]Q=0$ for $2\le i<6$. Then **$r=1$ using only five**. No bound on the three low multiplicities is assumed.

## 1. The five cores

Write $Q=T^6+bT+c$ in $\mathbf F_5[T]$. It splits over $\mathbf F_5$ and has at most two distinct roots since $t^6=t^2$ for all residues. It has a multiple root, necessarily $-b$ by differentiation, forcing $c=0$. Hence $Q=T(T+b)^5$. Here $b\ne0$ since each orbit with denominator $m>5$ contributes $1/m$ among the values $\alpha/5$.

The orbit $O_m$ contributes the factors $T+j/m$ for $1\le j<m/5$ coprime to $m$. There is exactly one zero factor at $T=0$. Thus exactly one occurrence of a denominator exceeds 25, and it is below 125 because 5 and 25 are both prime to $m$. On that orbit every eligible $j$ prime to five is $1\bmod5$, by comparison with $j=1$. Considering 2 and 3 shows $6\mid m$. This gives $m\ge36$ since $5\nmid m$, so considering 7 also gives $7\mid m$. The only possibilities are 42 and 84. The latter fails at $j=13$. Thus $m=42$, $b=3$, and the smaller high denominators are $2\bmod5$. Among $7,12,17,22$, the last two fail at 2 and 3, respectively.

Consequently the entire list is
$$
 xO_2+yO_3+zO_4+C_k,\qquad
 C_k=kO_7+(4-k)O_{12}+O_{42},\qquad 0\le k\le4 .
$$
Its residue counts are $n_0=n_1=6$, $X=n_3=12+x$, $W=n_2=n_4=2+k+y+z$, and $d=12+X+2W\ge28$. In particular $G=\lfloor(d-1)/2\rfloor\ge13$.

Keep the actual five-adic polynomial
$$
 \widetilde Q=(T+1/7)^k(T+1/12)^{4-k}(T+1/42)(T+5/42)
            =\sum_i q_iT^i.
$$
Its reduction is $T^6+3T$. The following table is ordinary polynomial multiplication.

| $k$ | $q_2\bmod25$ | $q_3\bmod25$ | $q_4\bmod25$ |
|---:|---:|---:|---:|
| 0 | 20 | 15 | 0 |
| 1 | 5 | 20 | 15 |
| 2 | 15 | 0 | 5 |
| 3 | 0 | 5 | 20 |
| 4 | 10 | 10 | 10 |

## 2. The quotient through one extra digit

Suppose $r\ge2$. Write $P(T)=\phi_0(5T)$, $P_i=[T^i]P$, and
$$
 \beta=\prod_{\alpha\not\equiv0}\alpha,\qquad
 A_j(T)=(1+5T)^{j-d}\prod_{\alpha\not\equiv0}(1+5T/\alpha).
$$
Here $\beta$ is the full five-adic unit. For an input monomial of degree $j$, digits zero and one give
$$
 U_{ij}=5^j P_{i-j}
       +5^6\beta[T^i]P(T)\widetilde Q(T)A_j(T)+O(5^{6+W}),          \tag{1}
$$
with $P_i=0$ at negative indices. Every higher digit has factors from residues 0 and 4. The comparison error $B-U$ on integral inputs belongs to $5^G$, sufficient at every precision below.

Use the uncentered quotient on degrees $0,\ldots,5$. Its normalized leading block is lower triangular with diagonal one. In the block notation $\pi=(I,H)$, $S=B_{11}+HB_{21}$ and $R=\operatorname{diag}(5^i)_{0\le i<6}$. All entries of $B_{21},B_{22}$ are divisible by $5^6$. The block $R^{-1}B_{12}$ is divisible by 25. In fact the row of index 5 gains the second digit because $q_5=0\bmod5$, and the earlier rows do so by row scaling alone. The fixed point equation
$$
 H=B_{11}^{-1}B_{12}+B_{11}^{-1}H(B_{22}-B_{21}H)
$$
is a contraction on integral matrices with ratio at most $1/5$. Starting at zero proves $H\in5^2$. Thus (1) holds for $S$ modulo $5^8$.

There is a useful extra digit in row 3. The first five rows of $R^{-1}B_{12}$ are in $5^3$, including row 4 by $q_4=0\bmod5$. Since $(R^{-1}B_{11})^{-1}$ is lower triangular modulo five, those rows of $B_{11}^{-1}B_{12}$ remain in $5^3$. The nonlinear term in the fixed point equation is in $5^3$ by $H\in5^2$. Hence the correction $HB_{21}$ in row 3 is in $5^9$. When $W\ge3$ the displayed digit formula therefore holds for row 3 of $S$ modulo $5^9$.

The induced commuting projector $E$ is integral upper triangular with diagonal $\chi_i$ and $\chi_0=1,\chi_1=0$. As in the first correction lemma,
$$
 v_5(E_{ij})\ge6-i\quad(i<j).
$$
For clarity, if the minimum above the diagonal in row $i$ were $v<6-i$, choose a column attaining it and proceed in increasing row order. In $(SE)_{ij}$ the diagonal contribution has order $i+v$, earlier indices cost at least $i+6-l$ for $l<i$, and later ones cost at least six by (1). In $(ES)_{ij}$ the diagonal contribution costs at least six and all other terms at least $v+i+1$. This is impossible.

For $2\le i<j<6$ the bound improves to $7-i$. Indeed $S_{ij}\in5^7$ since the positive digit has $q_i=0\bmod5$. In the same comparison the earlier terms on the left and the strictly upper terms on the right have order at least seven by the bound just proved. This gives the improvement since $v_5(S_{ii})=i$.

For $i>j$ the strictly upper entries of $E$ in $(SE)_{ij}$ cost at least $i+6-l\ge8$ for $l<j$. In $(ES)_{ij}$ those entries cost at least $7-i+l\ge8$ for $l>i\ge2$. Consequently
$$
        2\le i<6,\quad j<i,\quad\chi_i\ne\chi_j
                       \ \Longrightarrow\ S_{ij}\in5^8.             \tag{2}
$$
The first crossing gives $S_{10}\in5^7$ by the original bound, so
$$
                  P_1\equiv-5^6\beta q_1\pmod{5^7}.                 \tag{3}
$$

## 3. Reduction to one core

We use $P(T)P(-T)=1$. For a direct verification write $U_5(N)=\prod_{1\le i\le N,\,5\nmid i}i$ and use the complete-orbit factorial identity
$$
 P(n)=M^{-4n}\prod_j U_5(5jn)^{C_j},\qquad
 C_j=\sum_{j\mid m}\mu(m/j)k_m-[j=1]d,\qquad \sum jC_j=0,
$$
where $M$ is the factorial normalization unit and the sum in $C_j$ runs over $m$. For fixed $n\ge0$ compare $P(n)P(5^t-n)$ modulo $5^{t+1}$. The last $5jn$ positions in the block of length $j5^{t+1}$ reverse to the first $5jn$ positions, with sign $(-1)^{4jn}=1$ on units. Thus the two unit products combine to $U_5(5^{t+1})^j$ at that precision. The common blocks cancel and $M^{-4\cdot5^t}\equiv1$. Take the limit and then use analyticity at zero. In particular $P_2=P_1^2/2$ and $P_4=P_1P_3-P_2^2/2$, of orders at least 12 and 9 respectively.

With $\sigma=\sum_{\alpha\not\equiv0}1/\alpha-d$, (1) becomes, for $2\le i<6$,
$$
 S_{ij}\equiv5^jP_{i-j}
       +5^6\beta\bigl(q_i+5(\sigma+j)q_{i-1}\bigr)\pmod{5^8}.       \tag{4}
$$
This uses (3) and $v_5(P_i)\ge i$ for all positive $i$. For $i=3,4$ the term with $q_{i-1}$ drops out.

* If $k\ne2$, $v_5(q_3)=1$. The labels at 1 and 3 must coincide since $5P_2$ cannot cancel $5^6\beta q_3$ in (4). Thus $\chi_3=0$, and the crossing from 0 gives $v_5(P_3)=7$.
* If $k=2$, $v_5(q_4)=1$. The labels at 0 and 4 must coincide since $P_4$ has order at least nine. Thus $\chi_4=1$, and the crossing from 1 gives $v_5(P_3)=6$. In this case $\chi_3=1$ as well, since otherwise the crossing from 0 would require $P_3\equiv0\bmod5^8$ by $q_3=0\bmod25$.

In every case $P_1/5$ and $P_3/5^3$ vanish modulo five. The zero-shift formula for the normalized coefficients gives
$$
 f(T)=(1-T^4)^{-X/2-W}
      \big((1+T)(1+T/2)\big)^X
      \big((1+T)^2(1+T/2)(1+T/3)\big)^W
       \equiv\phi_0(T)\pmod5.
$$
Through degree three all logarithmic denominators are units. The linear and cubic coefficients of $\log f$ vanish and are respectively $-X+2W$ and $X-W$. Hence $5\mid X,W$. In particular $\sigma\equiv-6\bmod5$.

Exactly one of 0 and 1 has label different from $\chi_2$. In (4) the crossing from 0 uses $P_2\in5^{12}$. A crossing from 1 uses (3), cancelling the additional $5q_1$ inside the parentheses. Either way
$$
                q_2/5\equiv-\sigma q_1\equiv3\bmod5 .
$$
The table leaves only $k=2$.

### An optional independent check at eleven

If the same geometric comparison is available at eleven, the remaining core has three zero residues and a residue 10 from $O_{42}$. Its first polynomial is $(T+1)^2(T+5)$ modulo 11. The coefficient of $T^2$ is 7. The size-three quotient gives the first crossing rule $11^jP_{i-j}\equiv-11^3\beta Q_i\bmod11^4$ for unequal labels, with the corresponding eleven-adic quantities. Indeed the same quotient argument gives $H\in11$ from the positive-digit cost, the higher shifts cost at least four, and the original upper-entry bound is $3-i$. The crossing to 1 gives $P_1\in11^3$, hence $P_2=P_1^2/2\in11^6$ by the same block reversal. Either crossing to 2 now gives a contradiction.

## 4. Completion at five

Keep only $k=2$. Here $W\ge4$, $v_5(P_3)=6$, $\chi_3=1$ and $\chi_1=0$. We claim $S_{31}\equiv0\bmod5^9$. In $(SE)_{31}$ the only strictly upper correction is $S_{30}E_{01}$ of order at least $3+6=9$. In $(ES)_{31}$ the two corrections are $E_{34}S_{41}$ and $E_{35}S_{51}$. The upper entries have order at least four. The first product gains at least seven further digits by (2) for row 4 and column 1, and the second at least five by row divisibility. This proves the claim.

The extra row precision in Section 2 applies. For $A_1$ define $\sigma_j=\sum_{\alpha\not\equiv0}\alpha^{-j}+1-d$ for $j=1,2$. Both are zero modulo five since $5\mid X,W$ and $6\equiv1\bmod5$. Thus the first two positive coefficients of $A_1$ are $5\sigma_1\in5^2$ and $25(\sigma_1^2-\sigma_2)/2\in5^3$. Its cubic coefficient also lies in $5^3$. Since $5\mid q_2$ and $P_1,P_2,P_3$ all have order at least six, this implies
$$
 [T^3]P(T)\widetilde Q(T)A_1(T)
                      \equiv q_3\equiv75\bmod125.
$$
The term $5P_2$ in $S_{31}$ is negligible. Formula (1) now gives $v_5(S_{31})=8$, contradicting the claim. This completes the proof at five alone.
