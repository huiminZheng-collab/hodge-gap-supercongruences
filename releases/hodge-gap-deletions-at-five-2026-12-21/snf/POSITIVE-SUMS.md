# A positive-integer search for arbitrary cores

Use the assumptions and definitions of [the odd-step sieve](ODD-STEPS.md), using its elementary initial range. In particular we are at the prime 5, the denominators are prime to 5 and $C=\sum_{m>5}k_m O_m$ is completely unrestricted.

**Theorem.** If $r\ge2$ then $a\le35$. This bound uses only the specified local hypotheses at five. It makes no assertion that the value 35 occurs.

**Proof.** We have already reduced to $a\le60$. Suppose $36\le a\le60$. For at least one of the five rows $U$ in §2 of the odd-step sieve, condition (3) there gives
$$
       \sum_m k_m D_m\equiv0\bmod M,\qquad
       \sum_m k_m a_m=a,\qquad M=5^{a-L_0}.
$$
Both the coefficients $D_m$ and weights $a_m$ are positive integers, and there are only 444 allowed denominations with $a_m\le60$. At this point we use more than an upper bound for the weighted sum. We enumerate all its possible vanishing residues by exact comparisons.

Fix $U$ and order the allowed indices by nonincreasing $D_m/a_m$, breaking ties by increasing $m$. Consider a partial list in this order, allowing repetition, let $t$ be the remaining weight, and let $s$ be the negative of its partial sum of $D_m$. A completion of positive weight has sum at least
$$
                       R=1+((s-1)\bmod M)
$$
since its sum must be positive and congruent to $s$. If the next index is $m$, all remaining ratios are at most $D_m/a_m$. Therefore the only choices are
$$
                  a_m\le t,\qquad \lfloor tD_m/a_m\rfloor\ge R .
$$
For every such choice continue from $(t-a_m,s-D_m)$ with the same index or a later index. At $t=0$ accept exactly when $M\mid s$. Each solution appears on its sorted path, and the strictly decreasing positive weights ensure termination. The branch cutoff uses integer quotients. No floating point or random sampling enters the search.

The [driver](exact.py) uses exact rational comparisons to order the list. For each remaining weight it stores the eligible indices in the original order and the integers $-\lfloor tD_m/a_m\rfloor$. These integers are nondecreasing, so the scan stops as soon as the bound fails. In the [transcript](exact.txt) the calls include the root at each weight and terminal calls. The counts over all $36\le a\le60$ are as follows.

| $U$ | Recursive calls | Cores passing this positive row |
|---|---:|---:|
| $5,7,11,13$ | 8,828,557 | 0 |
| $3,5,7,9$ | 468,571 | 20 |
| $3,5,9,11$ | 1,395,292 | 0 |
| $3,7,9,11$ | 500,512 | 0 |
| $3,5,7,11$ | 25,332,886 | 57 |

There are 77 distinct cores. For each one the driver constructs its actual multiplicities, checks its total weight again and applies all 80 simultaneous systems of §3 of the odd-step sieve. Every core fails every system. This contradicts the existence of the first 16 degree indicators and proves the theorem. $\square$

At $a=0$ all these core-column obstructions are vacuous. The theorem does not bound the multiplicities of denominators 2, 3 and 4 or resolve the case $C=\varnothing$.
