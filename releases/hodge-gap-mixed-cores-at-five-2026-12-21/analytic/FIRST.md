# The first correction from the nonzero digits

Assume the linear geometric comparison of [the framework](../../hodge-gap-deletions-at-five-2026-12-21/framework.md) at five, with complete primitive upper orbits, argument $+1$, lower entries one, and $d\ge5$. Write $a$ for the number of entries $\alpha\equiv0\bmod5$, $G=\lfloor(d-1)/2\rfloor$. A gap $r\ge2$ gives a commuting projector preserving the degree flag, with first two indicators $1,0$.

**Branch assumptions.** Take $a\ge2$ and suppose some $\alpha\equiv4\bmod5$. This includes every list with at least one orbit $O_3$ or $O_4$. The two conditions on the list are separate from the geometric input. The complement $1-\alpha$ has residue 2, so $d\ge2a+2$ and $G\ge a$. There is no assumption of an invertible leading square larger than $a$.

Put
$$
 Q(T)=\prod_{\alpha\equiv0}(T+\overline{\alpha/5})\in\mathbf F_5[T],
 \qquad \beta=\prod_{\alpha\not\equiv0}\bar\alpha\ne0,
 \qquad h=\max\big(\{i:2\le i<a,\ Q_i=[T^i]Q\ne0\}\cup\{0\}\big).
$$

**Theorem.** If $r\ge2$, then $Q_2=0$ whenever $a>2$. For any $2\le i<a$ with $Q_i\ne0$, precisely one of these two patterns is possible through index $i$.

| Index | Degree indicators from 0 through $i$ | $\delta$ |
|---|---|---|
| odd, at least 3 | $1,0,0,\ldots,0$ | 0 |
| even, at least 4 | $1,0,1,\ldots,1$ | 1 |

In particular all nonzero coefficients of degrees $2,\ldots,a-1$ have the same parity of degree. If $h>0$, take the indicated $\delta$ for $i=h$. Let $P(T)=\phi_0(5T)$ be the zero-digit weight and write $P_u=[T^u]P$. Then
$$
  P_u\equiv-5^{a-\delta}\beta Q_{u+\delta}\pmod {5^{a-\delta+1}}
            \qquad (1\le u\le h-\delta).                         \tag{1}
$$
For either pattern and also $h=0$, the first coefficient satisfies $P_1\equiv-5^a\beta Q_1\bmod5^{a+1}$.

## 1. The compressed transfer through one more digit

For a term of degree $d-1+j$ the division estimate in [the uncentered argument, §1](../../hodge-gap-deletions-at-five-2026-12-21/framework.md) gives the lower bound
$$
 d-1+j-\sum_{l=0}^{j}v_5(d+2l)
 \ \ge\ d-5/4-\log_5 d+j(3/4-\log_5(7/5))
 \ >\ (d-1)/2.
$$
Indeed each power $5^s$ counts at most $(j+1)/5^s+1$ terms, $d+2j\le d(7/5)^j$, and $d/2-3/4-\log_5 d>0$ at 5 and increases thereafter. Thus $B-U$ costs at least $G+1$ digits even when $G=a$.

All shifts $b\ge2$ cost at least $a+1$ since the numerator contains the factors for residues 0 and 4. In shift one the first $a$ factors divisible by 5 give $5^aQ(T)$ to leading order. The other factors give $\beta$, including $P(0)=1$, and the input $(5T+1)^j$ reduces to one. The scaled leading $a$-square is lower triangular with unit diagonal on reduction. All scaled entries in its upper right block reduce to zero because the zero shift has degree at least the input degree. Hence in the compression $\pi=(I,H)$ one has $H\equiv0\bmod5$ by the fixed point equation. The tail has order at least $a$, so $HB_{21}$ has order at least $a+1$. This proves, with $P_u=0$ for $u<0$,
$$
 S_{ij}\equiv 5^jP_{i-j}+5^a\beta Q_i\pmod{5^{a+1}},
 \qquad 0\le i,j<a.                                              \tag{2}
$$

Let $E$ be the induced integral upper triangular projector commuting with $S$, and let $\chi_i=E_{ii}$. In fact
$$
                v_5(E_{ij})\ge a-i\qquad(i<j).                    \tag{3}
$$
Prove this in increasing row order. If the minimum $v$ in row $i$ strictly above the diagonal is below $a-i$, choose $j>i$ attaining it. In $(SE)_{ij}$ the term $S_{ii} E_{ij}$ has order exactly $i+v$. Indices $l<i$ cost at least $i+a-l$ by the induction hypothesis and row divisibility. Indices $l>i$ cost at least $a$ by (2). In $(ES)_{ij}$ the diagonal contribution costs at least $a$, and all other terms have order at least $v+i+1$. This contradicts commutation.

For $i>j$, all contributions to $(SE-ES)_{ij}$ involving strictly upper entries of $E$ cost at least $a+1$, by (3) and row divisibility. Therefore
$$
    i>j,\quad\chi_i\ne\chi_j
       \quad\Longrightarrow\quad
       5^j P_{i-j}\equiv-5^a\beta Q_i\pmod{5^{a+1}}.              \tag{4}
$$
The assertion at $u=1$ follows from the first two labels. For any fixed length $s$, only its **first** crossing can end at a nonzero $Q_i$. In fact any earlier crossing from $j'<i-s$ would imply $v_5(P_s)\ge a-j'>a-i+s$.

## 2. Why one nonzero coefficient fixes a whole prefix

We use $P(T)P(-T)=1$. To verify this from the unit products in [the geometric calculation, §3](../../hodge-gap-descent-at-one-2026-12-20/geometry.md), pair the positive argument for $\alpha$ with the negative argument for $1-\alpha$. The two upper indices sum to $5^L-1$. Reversing the latter product by $j\mapsto5^L-j$ gives a full unit block modulo $5^L$. For each fixed modulus $5^H$, this full block is the $5^{L-H}$-th power of the full block at level $H$ modulo $5^H$. Each fixed positive-degree coefficient tends to zero by the binomial estimate. Passing to the limit and substituting $5T$ proves the identity. In particular the argument covers the single half orbit.

Fix $2\le i<a$ with $Q_i\ne0$, and let $K$ be the last index below $i$ having label different from $\chi_i$. Such an index exists since $\chi_0\ne\chi_1$. Set $s=i-K$. By (4) the crossing $K\to i$ has no predecessor of length $s$. Thus the word on $[0,i)$ has period $s$ in the sense that $\chi_j=\chi_{j+s}$ whenever $j+s<i$. The final $s$ positions have one opposite label at $K$ and the others equal $\chi_i$. Consequently all opposite labels in the prefix occur exactly at $K,K-s,K-2s,\ldots$ down to the last nonnegative such index.

Suppose $K\ge s$, and put $j=K-s=i-2s$. Both $j\to i$ and $K\to i$ are crossings. By (4),
$$
                 v_5(P_{2s})=a-j,\qquad v_5(P_s)=a-i+s.
$$
For $1\le u<2s$, $u\ne s$, the edge $j\to j+u$ also crosses. Hence $v_5(P_u)\ge a-j$ and $v_5(P_uP_{2s-u})\ge a-j+1$. The remaining product $P_s^2$ has order $2(a-i+s)>a-j$ because $i<a$. The coefficient of degree $2s$ in $P(T)P(-T)$ is therefore $2P_{2s}\bmod5^{a-j+1}$, which is nonzero. This is impossible.

It follows that there is just one opposite label in $[0,i)$, at $K=\delta\in\{0,1\}$. Equation (4) gives (1) through $i-\delta$, including exact order $a-\delta$ at $s=i-\delta$. If $s$ were even, the coefficient of $T^s$ in the reciprocal identity would be $2P_s\bmod5^{a-\delta+1}$ by the same estimate on the lower terms. So $s$ is odd. The choice $i=2,\delta=1$ had $K\ge s$ and was excluded. This proves the two patterns. They prescribe opposite values of $\chi_2$ and cannot coexist. The argument deliberately stops at $i<a$.

## 3. Consequences for the simultaneous rows

Use $L=\log(M^4)/5$ from [the logarithmic row, §2](../../hodge-gap-deletions-at-five-2026-12-21/support.md) and the full-list $T_u,c_u$ of [the odd-step calculation, §1](../../hodge-gap-deletions-at-five-2026-12-21/snf/ODD-STEPS.md). Since $P_1=-5L$, (4) implies
$$
 L\equiv 5^{a-1}\beta Q_1 \pmod{5^a}.
$$
For $h>0$ and $3\le u\le h-\delta$ odd one has
$$
 v_5(T_u)\ge b_u=a-\delta-c_u+v_5(u),\qquad
 \rho_u \frac{T_u}{5^{b_u}}\equiv-\beta Q_{u+\delta}\pmod5,       \tag{5}
$$
where $n^\circ=n/5^{v_5(n)}$ and
$$
 \rho_u=\begin{cases}
 1/(u^\circ (u-1)^\circ), & u\equiv1\bmod4,\\
 -2/u^\circ, &u\equiv3\bmod4 .
 \end{cases}
$$
Indeed $[T^u]\log P\equiv P_u\bmod5^{a-\delta+1}$, since in the logarithmic term of order $t\ge2$ the valuation is at least $t(a-\delta)-v_5(t)$. The exact coefficient is
$$
 -\frac{5^{u-1}}{u(u-1)}\,T_u
 \lim_{t\to\infty}5^{-t}\sum_{\substack{1\le x\le 5^{t+1}\\5\nmid x}}x^{-(u-1)}.
$$
For $u\equiv1\bmod4$ the limit is $-1\bmod5$ by [higher coefficients, §3](../../hodge-gap-deletions-at-five-2026-12-21/support.md). For $u\equiv3\bmod4$ it is $(u-1)(205/144)/2\bmod5^{v_5(u-1)+2}$ by the odd-step calculation. Extracting the power $5^{c_u-v_5(u)}$ gives the displayed units.

In particular, $h\ge9$ forces **one common solution** for $L,T_3,T_5,T_7,T_9$. The lower bounds for the latter four valuations are $a-\delta-(3,3,7,8)$ respectively. The positive combination $-820T_3+273T_5-30T_7+T_9$ is divisible by $5^{a-9}$. For odd $h$ one gains one more digit. This implication does not rely on selecting among different systems at different prefix lengths.
