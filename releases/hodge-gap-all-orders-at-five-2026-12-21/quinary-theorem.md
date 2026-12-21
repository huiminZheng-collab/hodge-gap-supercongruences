# All layers at five, conditional on the geometric input at one

**Research theorem for review.** This note assembles the branches in the companion files. It uses the same local input as the [earlier ternary note](../hodge-gap-all-orders-at-three-2026-12-21/ternary-theorem.md), with the allowed prime now equal to five. No geometric factor is constructed here.

## Statement

Use $p=5$, the argument $+1$, all lower parameters one and $d\ge3$ upper entries in $(0,1)$ which form a multiset of complete primitive rational orbits of denominators prime to five. Set
$$
 A_j=\prod_{\alpha}\frac{(\alpha)_j}{j!},\qquad F(M)=\sum_{0\le j<M}A_j,\qquad
 w=d-1,\qquad (a,a,t,k,t)=(\#\{\alpha\equiv i\bmod5\})_{i=0}^4.
$$
The symmetry follows from complementation. Here $a$ is the number of deleted pairs and $h=d-2a$ the retained order. The count $k$ includes every entry with residue three and is not in general the number of halves.

Assume $F(5)\in\mathbf Z_5^\times$ and the [local geometric hypotheses](../hodge-gap-ternary-reflection-2026-12-20/README.md) §1. Explicitly, use the ordinary open Kummer realization of [descent](../hodge-gap-descent-at-one-2026-12-20/descent.md), its comparison with the polynomial transfer $B=5^w\Phi^{-1}$, the specified pure part $V$ and its opposite flag pairing. The flag has filtration degrees $w-i-\mathbf1_{i\ge\lfloor d/2\rfloor}$ with the specified residue line removed in the pure part when $d$ is even. Let $A\subseteq V$ be an actual Frobenius-stable subspace with the induced filtration containing the top class $1$. Use weak admissibility of $V,A$, their nondegenerate pairings of multiplier $5^w$ and symmetric Hodge degrees of $A$ with simple endpoints $0,w$. Write $r$ for its first positive Hodge degree, $\gamma$ for the unique unit eigenvalue of $B$. The factor and the comparison assumptions matter even if a point-count polynomial happens to factor.

**Theorem.** Under these hypotheses we have
$$
                   v_5(E_{N,s})\ge rs\qquad (N,s\ge1),\qquad
      E_{N,s}=F(N5^s)-\gamma F(N5^{s-1}).
$$
For $a\ge5$ one has $r<a$ and the stronger estimate $rs+1$. For $d>50$, one deletion forces $r\le2$ and two deletions force $r\le3$.

## Proof by deletion count

The [earlier projection result](../hodge-gap-projection-at-one-2026-12-20/README.md) §2 gives the main estimate for $h\le50$. The excluded $a=0$ order 25 consisting entirely of half residues is nonordinary. In particular only $d>50$ is needed in the new arguments. The refinements for one or two deletions apply directly whenever $d>50$, including when $h\le50$. The large-deletion refinement is independent of this cutoff.

* **No deletion.** All denominators are $2,3,4$, because a denominator $m>5$ contains the primitive numerator five. The [all-half argument](five-half.md) deals with denominator two alone. For a mixed list, [the no-deletion estimate](five-empty.md) §§1–4 and [the stable image test](shared-line.md) give the conclusion at $r=2$. The mixed proof uses §5 for $r=3$, §7 for $r=4$, §8 for $r=5,6$ and §§9–10 for every $r\ge7$. In particular the high-gap step uses an unbounded-order argument, independent of any numerical order cutoff. The case $r=1$ follows from geometric descent with zero loss.
* **One deletion.** Assume $r\ge3$. The [left-eigenvector and cofactor estimates](left-spectrum.md) force incompatible orders for the actual seed and the coefficients of the Fredholm determinant. The [small pair counts](few-pairs.md) treat $0\le t\le9$ and the [other counts](one-large.md) treat $t\ge10$, uniformly in $k$. Hence $r\le2$.
* **Two deletions.** The case $t=0$ in [the low-row proof](five-low-proof.md) §2 rules out $r\ge4$. For positive $t$, [the first three minors](five-two-nonprimary.md) reduce any such gap to $t\equiv k\equiv0\bmod5$ and $t+k\equiv2\bmod4$. The [two-deletion singular case](five-two-singular.md) excludes it there as well. Thus $r\le3$.
* **Three or four deletions.** The [low-row proof](five-low-proof.md) covers both. For $r\le a+2$ the centered estimate or the tail argument immediately suffices. The larger gaps require the additional minor and coefficient tests there.
* **Five or more deletions.** Under the geometric hypotheses the unprojected estimate of descent gives the asymptotic hypothesis for each fixed multiplier. The [simultaneous moment argument](quinary-gap.md) applies with no upper bound on $d$ or on the multiplicities at denominators below five, giving the stated refinement.

To finish the one- and two-deletion cases, use [the tail estimate](../hodge-gap-descent-at-one-2026-12-20/challenge/small-extension.md) §4 since $a\ge r-1$. For three or four deletions and $a<r\le a+2$, the same estimate applies because $\binom{r-a+1}{2}\le a$. In any case with $a\ge r$, the [centered iterate argument](../hodge-gap-all-orders-at-three-2026-12-21/jordan-and-iterates.md) §1 works at every odd prime. These cases exhaust the count $a$.

For $N=1$, all denominators $F(5^{s-1})$ of successive ratios are units by reduction of the digit operator. Thus the usual ratio form follows. None of the steps asserts integral orthogonal projection in arbitrary order, nor that the gap bound is optimal at an individual prime.
