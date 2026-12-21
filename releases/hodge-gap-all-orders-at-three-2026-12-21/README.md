# All orders at three for hypergeometric truncations at one

**Anonymous research notes for review · 21 December 2026**

This is a local result on the singular fiber at $+1$ of [Roberts and Rodriguez Villegas, Conjecture 1](https://arxiv.org/pdf/1803.10834v1#page=3). The proof uses a geometric comparison, weak admissibility and a specified extreme factor. It also uses finite integer calculations with exhaustive reductions. The precise hypotheses and statement appear in [the main note](ternary-theorem.md).

For a multiset of complete primitive rational orbits $\alpha$ in $(0,1)$ with denominators prime to three and lower parameters all one, put
$$
 A_j=\prod_{u\in\alpha}\frac{(u)_j}{j!},\qquad
 F(N)=\sum_{0\le j<N}A_j.
$$
Suppose $F(3)$ is a unit and the local hypotheses below hold. If $r$ is the first positive Hodge degree of the actual extreme factor and $\gamma$ the unit eigenvalue, then
$$
 F(N3^s)-\gamma F(N3^{s-1})\in 3^{rs}\mathbf Z_3\qquad (N,s\ge1).
$$
There is no upper bound on the order $d\ge3$. Taking $N=1$ gives the unit-root quotient congruence. A factor of a single local characteristic polynomial does not by itself supply the geometric subspace.

## Inputs from earlier releases

The two earlier directories are referenced at repository revision 0c096132004f8290eacfbe383baaf94d955299bc. The names below also identify the dependencies for readers of the individual ZIP.

* [Geometric descent](../hodge-gap-descent-at-one-2026-12-20/descent.md), §§1–3 and 5, specifies the open Kummer realization, filtration, scaled inverse Frobenius and Fredholm cofactor. Its [extension, §4](../hodge-gap-descent-at-one-2026-12-20/challenge/small-extension.md) gives the tail estimate when there are at least $r-1$ deletions.
* [Ternary reflection](../hodge-gap-ternary-reflection-2026-12-20/README.md), §§1–2, supplies the even-order result under the same hypotheses. Its earlier odd-order estimates are unnecessary here.

## What the tests prove

Let $a$ count entries zero modulo three. Remove their complementary pairs to obtain retained order $h=d-2a$.

* If $a\ge3$, then $r<a$ and the exponent improves to $rs+1$. The [digit identities](digits.md) and [coefficient obstruction](moment-obstruction.md) turn simultaneous observations at all multipliers into a bound on a single power series. Two log coefficients eliminate the unbounded number of half parameters. [Centered iterates](jordan-and-iterates.md) give finite tests on the remaining lists.
* If $a=1,2$ and $h$ is odd, then $r\le a+1$. Failure would impose a common ratio across layers and a two-by-two minor vanishing modulo nine. The last one-deletion family has minor three modulo nine. See [the proof, §§2–6](ternary-theorem.md).
* If $a=0$ and $h$ is odd, the ordinary hypothesis fails. In the other even cases we invoke the earlier result.

The theorem leaves general odd-order integral projection open. It does not settle all primes, general arguments, or the existence of a compatible extreme geometric factor. See [the review record](AUDIT.md) for the computational checks and scope.

## Reproduction and provenance

Run these commands from the release directory. The first uses only the Python standard library, version 3.10 or later. The second also needs cryptography.

~~~sh
python -B replay.py
python -B verify_release.py
~~~

The [authorship protocol](AUTHORSHIP-PROTOCOL.md) describes the encrypted declaration and anonymous signature. See [timestamp verification](timestamp/VERIFICATION.md) and [rights](RIGHTS.md). These AI-assisted notes have had internal adversarial review. There is no claim of external peer review, formal verification or priority.
