# Hodge degrees at one and the first two deletion counts at five

**Anonymous research notes for review · 21 December 2026**

[中文摘要](REPORT-ZH.md) · [Geometric hypotheses and projection](framework.md) · [Internal audit](REVIEW.md) · [Reproduction](replay.py)

Let $O_m$ denote the complete primitive orbit of fractions in $(0,1)$ with denominator $m$. At argument $+1$ take all lower parameters equal to one and a multiset of upper parameters
$$
 \mathcal A=x O_2+y O_3+z O_4+C,\qquad
 C=\sum_{m>5,\;5\nmid m}k_m O_m,\qquad
 a=\sum_{m>5} k_m\#\{1\le i<m/5:(i,m)=1\}.
$$
All multiplicities are nonnegative integers. Assume $d=x+2y+2z+|C|\ge5$ and at least one parameter different from $1/2$. Here $a$ counts parameters of residue zero at five. Call $C$ the core and put $w=y+z$ and $N=x+w$.

Throughout, $r$ is the first positive Hodge degree of an **actual stable polarized extreme summand** containing the endpoint classes. We use the [filtered comparison, pure part, opposite flag and pairing](framework.md) at the indicated good primes. When changing primes we require the same Hodge grades. These hypotheses are essential. No construction of a compatible summand from unrelated local subspaces is asserted.

## Theorem A

If $a=0$ or $a=1$, then $r=1$ under these comparisons. Taking all the good primes in $\{5,7,11,13,23\}$ suffices. The multiplicities $x,y,z$ have no upper bound. More precisely the following cases prove the theorem.

1. If $a=0$, then $C$ is empty and $w\ge1$. For $w\le5$ use [the small-pair argument](side/few.md) at 5, 7, 11 and 13. For $N\equiv2\bmod4$ use [the nonordinary argument](phase.md) at five, adding eleven only for two families of powers of five.
2. For the remaining empty-core cases use five alone. The [normalized commutation proof](empty.md) treats $w\ge6$, $y>0$, $N\not\equiv2\bmod4$. It first resolves two exceptional phases modulo 25. Dividing differences of weights by their common power of five then gives simultaneous constraints on the first surviving digits. A second division about a [reflection](reflection.md) finishes the argument. If $y=0$, [the first omitted shift](yzero.md) is needed to rule out a cancellation at unbounded depth.
3. If $a=1$, the core is one of [eight orbits](one.md). The proof uses 5 and 11, adding 7 or 13 for four individual triples and 23 in the final two residue tables. The [sixth orbit](six.md) requires a separate calculation on a progression of half-parameter multiplicities.

## Theorem B

Under the comparison at five alone, $r\ge2$ implies $a\le35$. For a single higher orbit with arbitrary multiplicity, $C=kO_m$, it implies $a\le15$. Neither assertion is a claim of sharpness.

[Logarithmic rows](support.md) and [simultaneous cuts](snf/ODD-STEPS.md) give five positive integer tests. The [initial bound](snf/range.md) and [finite positive-sum search](snf/POSITIVE-SUMS.md) prove the mixed bound. The single-orbit sieve first leaves eight cases at 16. In all eight the same three equations constrain the exponents modulo $5^{10}$. Substituting these digits in the actual projection test [eliminates all 32 phases](snf/bridge.md). A [procedure for a fixed core](fixed.md) explains how to combine the two kinds of conditions without allowing different multiplicities in different rows.

These conditional exclusions concern the Hodge factor used in the [descent argument](../hodge-gap-descent-at-one-2026-12-20/descent.md). They do not settle the general supercongruence conjecture. A survivor of necessary tests alone does not supply a geometric counterexample.

## Reproduction and provenance

Use Python 3.10 or later with assertions enabled. The independent finite-field checks use python-flint (tested with 0.9.0). Signature verification uses cryptography. Run from this directory.

~~~text
python -B verify_release.py
python -B replay.py
~~~

The 22 drivers and all their numerical inputs are included. The earlier geometric notes are linked as sibling release directories for reading on GitHub. The current package contains the local analytic steps used here. See the [authorship protocol](AUTHORSHIP-PROTOCOL.md), [timestamp verification](timestamp/VERIFICATION.md) and [rights](RIGHTS.md). The notes include AI-assisted research and internal review. No external peer review, formal verification, priority or acceptance is claimed.
