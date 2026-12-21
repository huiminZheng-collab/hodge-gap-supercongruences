# All orders at five for hypergeometric truncations at one

**Anonymous research notes for review · 21 December 2026**

In the setting of [Roberts and Rodriguez Villegas, Conjecture 1](https://arxiv.org/pdf/1803.10834v1#page=3), we study the ordinary prime $5$ and argument $+1$. The upper list is a multiset of complete primitive rational orbits with denominators prime to five. The lower entries are all one. For $d\ge3$ let
$$
 A_j=\prod_{\alpha}\frac{(\alpha)_j}{j!},\qquad F(N)=\sum_{j=0}^{N-1}A_j .
$$
Suppose $F(5)$ is a unit. The [main theorem](quinary-theorem.md) requires the indicated comparison, filtration, weak admissibility and pairing for an actual stable extreme factor containing the top class. With its first positive Hodge degree $r$ and the unit root $\gamma$, we obtain
$$
           F(N5^s)-\gamma F(N5^{s-1})\in5^{rs}\mathbf Z_5
                         \qquad(N,s\ge1).
$$
No upper bound is placed on the order or the multiplier. Constructing the factor and verifying the comparison in an application are separate tasks. The question at other primes, the value $-1$ and the general integral projection problem are outside this theorem.

## Reading the proof

The [theorem and case split](quinary-theorem.md) link to every branch and the earlier results they use. Let $a$ count the entries of residue zero, $t$ those of residue four.

| Range | Main step |
|---|---|
| No deletion | Compare [two orbits in the stable image](shared-line.md). For [mixed lists](five-empty.md) a three-variable computation and a logarithmic estimate handle large gaps. The [all-half family](five-half.md) uses a reflection. |
| One deletion | Pull back a [left eigenvector](left-spectrum.md) and bound its first possible nonzero coordinate. Combine the slope exclusion with the Fredholm coefficients for [$t\le9$](few-pairs.md) and [$t\ge10$](one-large.md). |
| Two deletions | Treat [$t=0$](five-low-proof.md), then apply [three initial minors](five-two-nonprimary.md) and [a second-digit computation](five-two-singular.md). |
| Three or four deletions | Use [the low rows and a changed column](five-low-proof.md) together with the earlier tail estimate. |
| Five or more deletions | Apply [the moment argument](quinary-gap.md). It rules out $r\ge a$ and gives one extra digit in every layer. |

Several files develop local notation. In particular $D$ may denote a centered or an uncentered normalized matrix as defined in each note. The [audit and reproduction guide](AUDIT.md) gives a common dictionary, finite checks and limitations.

## Checking the release

Run these commands from this directory with Python 3.9 or later. The calculation runner uses the standard library. Signature verification also needs the Python cryptography package.
~~~text
python -B verify_release.py
python -B replay.py
~~~
The ZIP includes the calculations and all their required inputs. Earlier mathematical results are linked as sibling directories in the same repository. For a local copy with working links, preserve the releases directory structure. See [timestamp verification](timestamp/VERIFICATION.md), the [authorship protocol](AUTHORSHIP-PROTOCOL.md) and [rights](RIGHTS.md).

These AI-assisted notes have undergone internal adversarial review. No independent peer review, formal verification or priority is claimed.
