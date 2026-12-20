# Every local gap through order 31

**Theorem.** Assume the [local geometric hypotheses](README.md) at $+1$. For $3\le d\le31$, every permitted ordinary prime, every such local factor with first positive Hodge degree $r$ and every $N,s\ge1$, one has
$$
                    F(Np^s)-\gamma F(Np^{s-1})\in p^{rs}\mathbf Z_p .
$$
The factor and its gap are inputs at the given prime. No comparison of factors at different primes enters. The proof uses finite exhaustive calculations in small characteristic. The layer number and multiplier are unbounded.

## 1. Reduction of the cases

Use the earlier notes listed in the introduction. For $p=2$ or $p\ge d$ use the dyadic and large-prime theorems of the descent notes. For three and five use [the calculation at three](three.md) and [the projection test at five](bands.md). Thus assume $7\le p<d\le31$. The earlier small-prime notes, kernel.md §§5–6 together with quotient.md, settle $d=p+2,p+3,p+4$ for every gap. The two ranges left are as follows.

* At $d=p+1$, the earlier short-extension theorem deals with $\dim A\ge4$. For dimension two the endpoint theorem in the small-prime notes requires $\mathcal J(1)$ to be constant and gives the desired conclusion if
$$
             A_j=(-1)^j\binom qj\binom{q+j}j\bmod p
                   \quad(0\le j\le q),\qquad q=\min_{a\in\alpha}[-a]_p .
$$
  Equivalently all sums $\sum_{j=0}^q A_j/(j+t)$ for $1\le t\le q$ must vanish modulo $p$. Here $2q<p$. In particular $q=0$ is automatic. To test constancy, the degree of $\mathcal J(1)$ in $X$ is at most $(d/2-1)(p-1)<pg$, by summing translates. It is a polynomial in $Y=X^p-X$ by translation invariance. Thus the first $g$ coefficients in $X$ suffice, since $Y$ has order one. These equal the low normalized digit rows on 1 at this endpoint since $g<p-1$.
* At $d\ge p+5$, dimension two is covered by the earlier two-dimensional theorem for $p<d-1$. In dimension at least four we have $d\le31<p(p-1)$, so [the first-layer theorem](first-layer.md) applies. The case $r=1$ is automatic. A failure at any multiplier forces $m_0=0$ and gives a nonzero polynomial $f\in\ker\mathcal J$ of degree at most $r-1\le g-2$. If $q_i(1)\ne0$ for some $1\le i<g$, then $r-1\le i$, since $U1-\gamma$ is divisible by $p^{r-1}$ and the coefficient of degree $i$ has valuation $i$. Put
$$
                 t=\min\big(\{g-2\}\cup\{1\le i<g:q_i(1)\ne0\}\big).
$$
  It suffices to check full column rank for the matrix of the low rows on $1,z,\ldots,z^t$. These rows are obtained by multiplying the translation sum by the unit series $(1-X^{p-1})^{-d/2}$ and reducing modulo $X^g$. Multiplication by this unit can be omitted **for rank**, but must be included in the definition of $t$.

In either range, any orbit with denominator $l>p$ contains $p/l$ because $p\nmid l$. This gives $m_0>0$ and $q=0$, settling both ranges. Thus only multisets of denominators $2\le l<p$ with $\sum_l n_l\varphi(l)=d$ need to be enumerated. This is an exact reduction with no empirical bound on denominators.

## 2. Exhaustion

For these remaining multisets let $x=q_0(1)$, $y=q_1(1)$, $z_2=q_2(1)$ modulo $p$. The first applicable row of the table is counted. In the last four rows $d\ge p+5$. The indices in the third column refer to columns of the low matrix, starting with zero.

| Stage | Number | Reason for removal |
|---:|---:|---|
| 0 | 117,171 | $x=0$, outside the ordinary hypothesis |
| 1 | 200,541 | Endpoint with $y$ or $z_2$ nonzero, excluding a two-dimensional factor |
| 2 | 37 | Endpoint weights satisfy the binomial or Cauchy test |
| 3 | 254 | Further endpoint rows contradict constancy |
| 4 | 1,537,108 | $y\ne0$, first two columns independent on rows 0 through 2 |
| 5 | 83,612 | $y=0$, $z_2\ne0$, first three columns independent on rows 0 through 2 |
| 6 | 17,267 | Columns 0 through $t$ independent on the first $g$ rows |
| 7 | 1 | Equations (1) and (4) of [the projection test](bands.md) force $Z=0$ |
| Total | 1,955,991 | No unresolved pair |

The unique stage 7 has $p=7,d=21$, with seven halves and seven copies of the pair $(1/3,2/3)$. The projection test gives an integral projector, hence sharp precision. Independently its low column at 1 is $(2,0,\ldots,0)^t$, so the two-row consequence of [the elementary divisor criterion](defect.md), §3, precludes a nonzero error polynomial. This finishes the proof.

## 3. Checking the enumeration

[The first program](limits.py) builds all nondecreasing denominator lists in increasing order of denominator, adding a block of weight $\varphi(l)$ at a time with repetitions. It computes the degree-two jets of $D_0(X+b)$ by multiplying linear factors. The unit prefactor is 1 modulo $X^3$, so translating after multiplication by $1,z,z^2$ suffices. For stage 6 it uses the prime-field power sums of [the row calculation](bands.md), §5, with the prefactor restored for the column at 1. The highest prefactor index needed is at most two, strictly less than $p$. Each product of polynomials is packed in radix $2^{32}$ and reduced after multiplication. Every convolution coefficient is at most $435\cdot28^2$ since $\deg D_0=d(p-1)/2\le434$. Stage 7 uses the full columns and the support equations from that same note.

[The second program](independent_limits.py) instead accumulates multiplicities of residue patterns using a generating function in the dimension and threshold counts. With $h=(p-1)/2$ let $c_j$ count the thresholds below $j$, for $1\le j\le h$. There are at most 15 in each field, so their four-bit slots add without carrying. Half residues have no such thresholds. Each count vector gives
$$
       D_0(X)=\prod_{j=1}^h(1+X/j)^{d-c_j}(1-X/j)^{c_j}.
$$
This follows by pairing thresholds with sum $p-1$. For $b>h$ the jet through order two vanishes by the multiplicity at $-j$ being at least $\lceil d/2\rceil$. For $1\le b\le h$ the multiplicities $c_b$ are nondecreasing. The program uses binomial expansions of the two factors at each $b$, and the Cauchy version of the endpoint test.

For the longer traces the second program reduces modulo $X^p-X-Y$. The sum over the translates is minus the coefficient of $X^{p-1}$ in the reduced polynomial by the power sums. In computing ranks we may work directly modulo $Y^g$. For digit entries we substitute $Y=X^p-X$ and restore the unit series. The polynomial products use radix $2^{24}$ with the same coefficient bound as above. In the reduction each monomial branches into at most two at each step, losing at least $p-1$ powers of $X$ per step. The maximum exponent including input columns is $d h+D$, with $(d h+D)/(p-1)\le21$. Thus a slot in the $Y$ calculation is bounded by $435\cdot28\cdot2^{21}<2^{64}$. Stage 7 recomputes the high basis by the polynomial recurrence from the kernel and independently checks the linear system. Since $D<p(p-1)$ the only possible positive differences in (4) of the projection test are congruent to $0,-1$ modulo $p-1$. The symmetric diagonal variables may be scaled by 2 as $p$ is odd.

The [first log](limits.txt) and [second log](independent_limits.txt) agree at every prime and stage. These counts are pairs of primes and orbit multisets in the two specified ranges after the denominator restriction. They include nonordinary cases and say nothing about the number of realizable geometric splittings.

## 4. Independent check of the prime-power examples

The six small exponent cases of [the separate infinite-family argument](power-family.md) have a second computation in [power_nodes.py](power_nodes.py), with [output](power_nodes.txt). It reads the first table for comparison only. It evaluates $A_{pj+b}/A_j$ by separate integer valuations and units, and interpolates $U1$ at $0,\ldots,n-1$ for $n=w+9$, keeping $v_p((n-1)!)$ guard digits. The true series has coefficient of degree $i$ divisible by $p^i$. Reduction of the tail modulo the monic node polynomial is therefore zero modulo $p^n$. For the retained coefficients of degrees $w$ through $w+8$ the subsequent division costs at most $\lfloor\log_p(d+16)\rfloor\le3$ digits. Omitted degrees $w+j$ with $j\ge9$ retain at least $w+j-\lfloor\log_p(d+2j)\rfloor\ge w+6$ digits by the earlier division bound. For the normalized left functional, nine iterations on the first nine monomials compute the ratio of its values on $z,1$ modulo $p^9$. Indeed the omitted output rows vanish to this precision, and the normalized dual iteration gains one digit per step by the unit row and the divisibility of every higher row by $p$. The resulting two top coefficients give the same scaled residues modulo $p^3$ as the separate product-series method.
