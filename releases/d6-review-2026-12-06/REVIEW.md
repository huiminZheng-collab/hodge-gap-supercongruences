# Review map and scope

This is the focused v3 review draft, derived from the broader internal d=6 v2 manuscript dated 17 November 2026. The older public November package concerns `p^(2s)` and is a separate artifact. No previous release bytes have been rewritten.

## Claims supplied for review

| Claim | Exact scope | Proof dependency |
|---|---|---|
| Arithmetic quotient theorem | All odd ordinary primes, every layer s >= 1, full length p^s, d=6, sign +1, modulus p^(5s) | Local expansions in the bundled foundation; dyadic functional; annular all-order identity; projected filtration |
| First Hankel layer | All odd primes, including nonordinary ones, E2 divisible by p^5 | Same identity, evaluated at j=1 without unit division |
| Small-prime certificates | p=3 and p=5; projected initial moment modulo p^2 and second coefficient modulo p^6 | Explicit rational values and monic interpolation remainder |
| Accelerated trace / residual criterion | A_s approximates f+p^5/f modulo p^(5(s+1)); exact finite-precision equivalence and all-layer equivalences | Arithmetic quotient theorem and elementary unit algebra |
| Modular unit-root identification | f equals the unit root of T^2-a_p T+p^5 | **Unproved in this package**; finite tests only |

The main proof has been internally rechecked for the choice of finite target precision, cancellation of the slow moment, integrality of the residue functional, inner/outer pole separation, the graded induction and the shifted small-prime induction. No blocking error in those arguments was identified in this internal review. This is not a substitute for an independent expert's examination of both manuscripts.

## Corrections and changes from the internal v2

1. Removed the false assertion that the full and half-length sums differ only at order p^(6s). The exact omitted tail at p=5,s=2 has valuation 6 and leading unit 2 modulo 5. The proof and all reported modular tests use full sums.
2. Corrected the initial notation: the truncation with length 1 equals 1. In layer notation, F_0=1.
3. Corrected the literature attribution: RRV Section 3, equation (4), already predicts all layers, not only the first layer.
4. Separated the arithmetic quotient limit from the modular unit root; added the proved accelerated-trace criterion and explicit falsification threshold. No modular solution or general RRV solution is claimed.
5. Supplied the small-prime rational certificate table and its precision argument directly in the manuscript.
6. Narrowed the release to the two arithmetic theorems and their modular-interface criterion. The broader internal manuscript's symplectic determinant, all-layer leading-digit statement, and 664-prime sharpness sweep are **not claims of this release**. Their corrected identities and proofs need their own focused release review; nothing in this package uses them.
7. Described finite exact computations with their actual bounds; removed wording suggesting that computation alone verifies all rational identities or all layers.

## Review targets

The most useful external review would examine the bundled foundation's integral interpolation and centered carry-tail expansion, then the main paper's annular limiting argument and precision-uniform eigenfunctional identity. For the modular comparison, an applicable theorem must identify the exact quotient limit at the singular specialization z=1 with the rank-2 weight-5 factor, with ordinary hypotheses and normalization checked. A trace identity over finite fields alone is not that comparison.

The formal-group comparison route is **unresolved**, not ruled out. Rank-4 results and general formal-group theorems remain possible inputs, but their rank-6 geometric hypotheses have not been verified here. A finite residual below its threshold would refute the proposed identification (assuming the arithmetic theorem); all tests in this package pass to the stated finite precision.

The negative-sign d=3 problem, the general Hodge-gap conjecture, and broader Sun conjectures are outside this release. No priority claim follows from a bounded literature search or a cryptographic timestamp.
