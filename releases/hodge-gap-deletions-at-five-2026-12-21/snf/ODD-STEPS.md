# Odd steps, a simultaneous test, and arbitrary mixed cores at five

Use [the assumptions and notation of the audit](AUDIT.md). In particular $q=5$ is a good prime, $d\ge5$, and the list is $xO_2+yO_3+zO_4+C$, with no bound on $x,y,z$. An elementary [range argument](range.md) below is independent of the earlier numerical bound of 208.

**Theorem.** Assume the geometric comparison at five. If $r\ge2$ then $a\le60$. If $C=kO_m$ is a single orbit with arbitrary multiplicity and arbitrary $m>5$ prime to five, then $a\le16$. At $a=16$ the only remaining possibilities $(m,k)$ are
$$
       (23,4),(84,4),(88,2),(132,2),(164,1),(176,1),(258,1),(294,1).
$$
For $C=k_6 O_6+k_8 O_8$, $k_6,k_8>0$, all 949 pairs with $25\le k_6+k_8\le50$ are excluded. These are necessary tests, and the eight possibilities do not assert existence. The [positive-integer search](POSITIVE-SUMS.md) improves the mixed-core bound to 35. The [combined digit test](bridge.md) subsequently removes all eight single-orbit cases at 16.

## 1. Exact costs for the second odd residue class

For every odd $u\ge3$ put
$$
 c_u=\begin{cases}
 u-1-v_5(u-1)&u\equiv1\bmod4,\\
 u&u\equiv3\bmod4.
 \end{cases}
$$
Under the conditions of [the low-step calculation](../support.md), if $a\ge2$ and $r\ge2$, there are degree indicators $\chi_0=1,\chi_1=0$ such that
$$
       0\le j<j+u<b,\quad\chi_j\ne\chi_{j+u}
                 \quad\Longrightarrow\quad v_5(T_u)\ge b-j-c_u .     \tag{1}
$$
Indeed the formula for $u\equiv1\bmod4$ is the cited result. We justify the extension to $u\equiv3\bmod4$ separately.

Put $w=u-1$ and $A_t(s)=\sum_{1\le x\le5^{t+1},5\nmid x}x^{-s}$. The factorial-block difference quotient in §3 of the low-step calculation gives
$$
      [z^u]zP'/P=-\frac{5^w}{w}\,T_u\lim_{t\to\infty}5^{-t}A_t(w).
$$
Only the evaluation of the limit used the earlier restriction on $u$. In fact each translated block differs from the initial block modulo $5^{2t+1}$ by Taylor expansion and $A_t(s)\in5^t\mathbb Z_5$ for all positive $s$. The latter follows by grouping five blocks successively. For odd $s$ one has $A_t(s)\in5^{t+1}\mathbb Z_5$ by pairing opposite units.

Let $e=v_5(w)$. Then
$$
             A_{t+1}(w)-5A_t(w)\in5^{2t+3+e}\mathbb Z_5 .
$$
To see this, at Taylor index one use $5\mid\sum_{i=0}^4 i$ and $5^{t+1}\mid A_t(w+1)$. At index two use $5\mid\sum i^2$ and $5^e\mid\binom{-w}2$. For index $j\ge3$ the order is at least $j(t+1)+e-v_5(j)\ge2t+3+e$. Consequently the normalized limit agrees with $A_0(w)$ modulo $5^{e+2}$.

Write each $x\in\{1,2,3,4\}$ as $\omega_x(1+5y_x)$, with $\omega_x^4=1$ lifting its residue. Since $w\equiv2\bmod4$ and $\sum_x\omega_x^{-2}=0$, binomial expansion gives
$$
 A_0(w)\equiv-5w\sum_x\omega_x^{-2}y_x
       \equiv \frac{w}{2}A_0(2)\pmod{5^{e+2}} .
$$
Here $A_0(2)=205/144$ has order one. Thus the order of the limit is exactly $1+e$, and the order of the logarithmic derivative coefficient is $u+v_5(T_u)$. The commutator bound of the low-step calculation proves (1).

**Additional precision.** In (1) the right side may be increased by $v_5(u)$ if the indices actually lie in range. This refinement is not used by the numerical certificates below. Write $P=1+\sum_{i>0}P_i z^i$. By the source commutator bound, $v_5(P_i)\ge i$ and $v_5(P_i)\ge b-l$ on each crossing $l\to l+i$ of unequal labels. In the coefficient of degree $u$ of $\log P$, a term with multiplicities $m_i$, total $t=\sum m_i$, has multiplier $\pm(t-1)!/\prod m_i!$. Multiplication by any positive $m_i$ makes this an integer. If the denominator loses $d$ digits, every such $m_i$ is divisible by $5^d$. Order the parts of the composition of $u$ arbitrarily and follow them from $j$. At least one part $i$ crosses unequal labels, from $l$ to $l+i$. At that part the order is at least $b-l>i$. The preceding parts cost at least $l-j$. Every other occurrence of $i$ gains at least one above its length, and $m_i-1\ge5^d-1\ge d$. The term therefore has order at least $b-j$ even after division. Use $[z^u]zP'/P=u[z^u]\log P$.

## 2. Cuts and four-row certificates

For the bounds that follow it suffices to consider $a\ge16$. By the [range argument](range.md) we first have $a\le208$ and $m<25000$ for every denominator. For all the admissible $m<25000$ with $a_m\le208$, direct counting gives $\varphi(m)\ge2a_m+1$ except at $m=6$ where equality holds with $2a_m$. The case of an unpadded multiple of $O_6$ is already excluded by the logarithmic row as in [the audit](AUDIT.md). Thus $b=a$.

For $a\ge61$ examine labels on $0,\ldots,18$. For a given step $u$ let $j_u$ be the least index of a crossing inside this interval, or infinity if none occurs. For a set $U$ of four odd steps choose primitive signed cofactors $\lambda_u$ of the matrix $(t_u(m))_{u\in U,\ m=2,3,4}$ with last coefficient positive. Thus the weighted sum of the three free columns vanishes. The following table is checked by [the finite driver](bounds.py). Read it from the top and use the first row with
$$
                j_u+c_u-v_5(\lambda_u)\le L_0\qquad (u\in U).          \tag{2}
$$

| $U$ | $\lambda$ | $L_0$ | label words | $D$ | final possible $a$ |
|---|---|---:|---:|---:|---:|
| $5,7,11,13$ | $-116116,33605,-455,22$ | 12 | 56768 | 10378368 | 60 |
| $3,5,7,9$ | $-820,273,-30,1$ | 18 | 74200 | 72576 | 49 |
| $3,5,9,11$ | $-68860,16643,-209,10$ | 14 | 32 | 798336 | 53 |
| $3,7,9,11$ | $-515152,49929,-7370,273$ | 11 | 8 | 798336 | 52 |
| $3,5,7,11$ | $-24024,7370,-627,1$ | 18 | 64 | 798336 | 56 |

Specifically, encode the 19 labels by a bit mask $M\equiv1\bmod4$, starting at position zero. The least set bit of the exclusive-or of $M$ and $M$ shifted right by $u$, truncated to $19-u$ bits, gives $j_u$. All $2^{17}$ masks are checked. The same table is valid whenever $b\ge19$.

Set $F(X)=\sum_{u\in U}\lambda_u(X^u-X)$ and
$$
       D=\text{the prime-to-five part of }\gcd\{F(i):0\le i\le\deg F\}.
$$
This integer divides all $F(n)$ by the Newton expansion in integral binomial polynomials. For each row exact polynomial division verifies
$$
          F(X)=X\prod_{i=1}^4(X^2-i^2)\,G(X^2)
$$
with $G$ nonzero and coefficientwise nonnegative. Thus $F(x)>0$ and $F(x)/x^9$ is increasing for $x>4$. In particular
$$
 D_m=\frac1D\sum_{j\mid m}\mu(m/j) F(j)
     =\frac1D\sum_{u\in U}\lambda_u t_u(m)
$$
is a positive integer for $m>5$, since all proper divisors contribute in absolute value at most $F(m)\sum_{k\ge2}k^{-9}<F(m)$. By (1) and (2) the necessary condition on the core is
$$
                    5^{a-L_0}\mid \sum_{m>5} k_m D_m .               \tag{3}
$$

For each $U$ compute the largest possible right side $B(t)$ at each weight $1\le t\le208$. Initialize it by the largest single contribution of weight $t$ or zero. In increasing $t$, maximize also against $B(i)+B(t-i)$ for $1\le i\le t/2$. This is exact because there are weight-one orbits and any nonsingleton core splits. The last possible $t$ with $5^{t-L_0}\le B(t)$ is in the last column of the table. The code computes $D B(t)$ before dividing by $D$. This proves $a\le60$.

## 3. Single orbits of arbitrary denominator

At $a\ge16$ we have the 16 label positions $0,\ldots,15$. Take all seven odd steps from 3 through 15. For each binary label word starting at $1,0$ in increasing degree order, (1) yields simultaneous row losses $j_u+c_u$ at finite $j_u$. Include the logarithmic row with loss one. [The search](cuts.py) produces 80 systems by finding paths of still available edges and branching over the possible first loss along a path. No assumption about that search is needed. [The driver](bounds.py) directly checks that every one of the $2^{14}$ label words implies the equations of at least one of the 80 systems, by comparing each row loss.

Apply the augmented-minor identity (1) of [the audit](AUDIT.md). In particular a repeated orbit satisfies $a\le\mu_4(O_m)-\sigma_3+v_5(k)$ on a passing system, since the minimum for the original columns is at most $\sigma_3-3a$. This gives the optional fast pretest in the code. All remaining cases undergo the full minor comparison. Among 444 admissible denominators and 1,600 single-orbit candidates in $16\le a\le60$, the only survivors are the eight listed in the theorem. On the two-orbit sample from the preliminary sieve the same simultaneous check leaves zero of 949. See the [execution log](bounds.txt).
