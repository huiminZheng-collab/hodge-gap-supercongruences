# Two congruences for the long initial label patterns

Use the local comparison at five and the complete orbit hypotheses of the mixed-core bound. Write $a$ for the number of zero residues, $C$ for the part supported on $m>5$ prime to five and $x,y,z$ for the nonnegative multiplicities on $O_2,O_3,O_4$. Assume the first positive grade is at least two.

**Claim.** Suppose $16\le a\le35$ and $G=\lfloor(d-1)/2\rfloor\ge a$ (so the available prefix has length $b=a$). Write
$$
 Q(T)=\prod_{\alpha\equiv0\bmod5}(T+\alpha/5)\pmod5,\qquad
 h=\max\{2\le i<a:[T^i]Q\ne0\}.
$$
Suppose $h\ge9$ and the initial labels through $h$ are $1,0,0,\ldots,0$ at odd $h$ or $1,0,1,\ldots,1$ at even $h$. Then there is no such core. The label hypothesis is a separate input supplied by the first omitted digit argument. No conclusion about a shorter pattern is needed here.

## A positive integer and a signed determinant

For each odd $u\ge3$ let $t_u(m)=J_u(m)-\varphi(m)$ and $T_u$ be its sum over all orbits with multiplicity. Use the logarithmic row $L(m)=\log(M_m^4)/5$, where
$$
 M_m=m^{\varphi(m)}\prod_{p\mid m,\ p\ \mathrm{prime}}p^{\varphi(m)/(p-1)}.
$$
Let $L$ denote its sum over the whole list. For odd $h$ use crossings from 0, and for even $h$ use crossings from 1. The latter case has $h\ge10$. The usual odd-step costs $3,4,7,8$ for $3,5,7,9$ and the logarithmic row therefore give
$$
 v_5(L)\ge a-1,\quad
 v_5(T_3)\ge a-4,\quad v_5(T_5)\ge a-5,\quad
 v_5(T_7)\ge a-8,\quad v_5(T_9)\ge a-9.                     \tag{1}
$$
No improvement by $v_5(u)$ is required.

Define
$$
 B_m=\frac{-820t_3(m)+273t_5(m)-30t_7(m)+t_9(m)}{9!}
     =\sum_{j\mid m}\mu(m/j)\binom{j+4}{9}.
$$
The equality follows from $X\prod_{i=1}^4(X^2-i^2)=9!\binom{X+4}{9}$. It gives zero on the three free columns. At $m>5$ the leading term strictly dominates the proper divisors since $\binom{X+4}{9}/X^9$ increases for $X>4$ and $\sum_{s\ge2}s^{-9}<1$. Thus $B_m$ is a positive integer. As $v_5(9!)=1$, (1) implies
$$
                 5^{a-10}\mid\sum_{m>5} k_m B_m.                      \tag{2}
$$

Let $\Delta_u(m)$ be the determinant with rows $(L,t_3,t_5,t_u)$ and columns $(m,2,3,4)$, and put $\Delta_u(C)=\sum k_m\Delta_u(m)$. Adding the free columns with their multiplicities to the first column leaves this determinant unchanged. Its last cofactor in that column has valuation two for every $u$, since the determinant of rows $L,t_3,t_5$ on columns $2,3,4$ has valuation two. For instance the latter determinant is a nonzero multiple of 25 modulo 125. The remaining cofactors are integral. Expanding the first column of $\Delta_7(C)$ and using (1) yields the second necessary condition
$$
                       5^{a-6}\mid\Delta_7(C).                          \tag{3}
$$
The logarithmic entry only needs finite precision. The checker uses $P=5^{35}$ and $(M_m^{4P}-1)/(5P)\bmod P$, evaluating the numerator modulo $5P^2$. Indeed the argument $P\log(M_m^4)$ of the exponential has valuation at least 36, so terms after the linear one vanish at the required precision.

## Exhaustion and last case

The previously established size reduction gives $m<3600$ for $a\le35$. Direct counting leaves 255 indices of individual weight $\le35$, the largest being 588. The [standalone checker](two_rows.py) takes a fixed order of indices, with repetitions allowed. An exact suffix maximum $V(t,i)$ for weight $t$ using indices at least $i$ is computed recursively from skipping index $i$ or taking one copy and staying at $i$. Infeasible entries have value $-1$, and $V(0,i)=0$. A nonempty completion of partial sum $s$ must reach at least $5^{a-10}-(s\bmod 5^{a-10})$ in further positive weight values $B_m$. It is safe to skip a proposed next item when its contribution plus the maximum for the remaining weight is below this target. It is safe to stop when the entire suffix maximum is below the target.

All completions of weight at most five are tabulated as ordered multisets with their first index and both sums. At the first such remainder the checker matches the required residue in (2), enforcing the lower bound on the first index. The empty completion is retained exactly when the partial positive sum already satisfies (2). Every sorted multiset has a unique prefix ending at this first short remainder. Condition (3) is then checked on the same multiset.

| $a$ | passing (2) | passing both |
|---:|---:|---:|
| 25 to 35 | 0 | 0 |
| 24 | 4 | 0 |
| 23 | 9 | 0 |
| 22 | 36 | 0 |
| 21 | 89 | 0 |
| 20 | 275 | 0 |
| 19 | 703 | 0 |
| 18 | 1748 | 0 |
| 17 | 4354 | 0 |
| 16 | 10632 | 1 |

The sole remaining core is $O_6+O_9+O_{22}+O_{24}+O_{38}+O_{63}$. The coefficient vector of $Q$ in increasing degree is
$$
 (0,0,0,3,3,2,1,4,0,1,3,3,1,2,1,0,1).
$$
The vector already violates the parity restriction in [the prefix theorem](../analytic/FIRST.md). Even keeping just the prescribed prefix for $h=14$, one gets $\chi_1\ne\chi_{12}$. Step 11 from 1 gives $v_5(T_{11})\ge16-12=4$. Its cofactor adds two digits, and all other rows of $\Delta_{11}(C)$ have order at least 11 before multiplication. This forces $v_5(\Delta_{11}(C))\ge6$, whereas direct evaluation gives 4. This contradiction proves the claim.

Run `python -B two_rows.py` with Python 3.10 or later. The [execution record](two_rows.txt) includes all levels, the last core and the determinant valuation. The calculation is exact and uses only the standard library.
