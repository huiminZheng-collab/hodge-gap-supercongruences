# Review notes and finite certificates

## Scope and dependencies

The question concerns the nonzero nonordinary branch of the alternating fifth-power sum. The coefficient problem makes sense independently once the eta combination is identified as a newform. The two earlier drafts are referenced by version, with the following PDF checksums.

| Release | SHA-256 |
| --- | --- |
| [Main](../d5-unweighted-2026-12-15/paper/d5_unweighted.pdf) | `8b3342c2337171ea894849314dc4e8e585287e44c9ea2db8b202884d4690e9a2` |
| [Residues](../d5-residues-2026-12-15/paper/d5_residues.pdf) | `662af77763fb20e6f51633aa0ae590b1ff8671d92a02d706b31b3534287a1eae` |

[Corollary 3.2 of Coleman and Edixhoven](https://arxiv.org/pdf/alg-geom/9611013#page=4) explains the connection to semisimplicity. Scalar Frobenius at the auxiliary place over two cannot be transported to the crystalline Frobenius at the varying prime by trace comparison alone.

## Points challenged during internal review

1. The matrix image lies in a division algebra only after restriction to the determinant-one subgroup. The trace of the product involving complex conjugation is constrained by approximation in a joint finite quotient that includes the cyclotomic residue modulo eight. Varying the two odd parameters in the finite certificate avoids guessing the actual product.
2. The indices in Theorem 1.1 follow from three words and successive squaring. The derived group table additionally uses finite enumeration. An independent review formed entire conjugacy orbits and used the four-square norm to count kernels. It reproduced all 40 group entries. At depth eleven, intersecting the projected groups gives four elements while projecting the full intersection gives two. Confusing these changes the conditional probabilities.
3. Ray class kernels are identified by subgroup generation and matching indices. The small prime examples give inclusions. The index calculation is essential. For the quartic field all four prime ideals must be tested, and the derived groups must be closed under conjugation in their respective subgroups. A second check using direct powers in the quartic ring verified the logarithmic lattice calculation. The prime 75553 exhibits the effect of omitting two prime ideals.
4. In the three-adic image the trace at 13 is needed modulo nine to rule out a scalar reduction. There is an independent sign ambiguity in the recovery of the fixed-line character. It disappears on primes congruent to one modulo four. The quartic polynomial and the nonnormal quartic ray field are separate constructions.
5. Only Section 7 invokes the critical-line input. The [pinned Lean statement](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/OAI/NumberTheory/ExtendedRiemannHypothesis/Main.lean) and [MIT verification report](https://math.mit.edu/~drew/erh/) were inspected. The reported checks concern the challenge statement. We did not run the Lean build or formalize this paper. The discriminant step uses [Sen's theorem and the upper numbering integral](https://www.math.u-bordeaux.fr/~dbenoua/Documents/p-adic-Hodge-final.pdf#page=13). The counting argument uses [the explicit formula (2.2)](https://arxiv.org/pdf/1607.02430#page=3) for Dedekind zeta functions. The counting bound is asymptotic, with no explicit finite cutoff.
6. Equality forces splitting in every finite layer. A fixed congruence that allows the identity conjugacy class always admits primes by Chebotarev. This obstruction applies even when many fixed moduli are combined. Positive density at each stage does not imply a prime in the infinite intersection.

## What to run

The [runner](run_checks.py) compares each recorded output line, ignoring operating-system newline differences. Its Python checks run with optimization enabled. Failure conditions use explicit exceptions. The numerical evidence beyond the finite group and ray certificates is separated below.

| Source | Verification |
| --- | --- |
| [tower.py](checks/tower.py) | Integer four-square summation for nine primes, ray subgroup generation, 256 allowed parameter pairs and the complete table. [Output](observed/tower.csv). |
| [quartic.py](checks/quartic.py) | Three subgroup closures, quartic arithmetic and explicit prime generators. The four indicators in QUARTIC_POINT correspond to the four prime ideals. [Output](observed/quartic.csv). |
| [check_mod3.py](checks/check_mod3.py) | Cubic and quartic field arithmetic, characteristic polynomials, sign system, finite matrix and lift counts. Extra comparison at 1064 primes from 5 through 8544. [Output](observed/mod3.txt). |
| [extreme.cpp](checks/extreme.cpp) and [verify.py](checks/verify.py) | Two transform moduli, trial-division and eta checks through exponent 15, full searches at exponents 30 and 29. The four CSV files with scan in their name are recorded in [checks](checks/). |
| [direct.cpp](checks/direct.cpp) | Eighteen integer summations using divisor pairs, independent of the transforms and modular lifts. [Output](checks/direct.csv). |

### Reading the search reports

* SCAN gives the class modulo eight, exclusive bound, transform length and modulus. CLASS records the finer split by parity in class one. GROUP gives a name, number of primes and a rolling checksum modulo $2^{64}$. The filtered group uses the earlier necessary conditions. The checksum records order and is only a consistency check.
* POS, NEG, RPOS and RNEG give the nearest positive endpoint, negative endpoint and their relative versions. The data are $p,c_p$ and the corresponding gap. POW2 records depth threshold, count and first example. MIXED replaces the power of two by a product of small primes times 32. SMALL reports positive gaps at most 256.
* TEST reports a depth threshold, the number tested, violations, and the number satisfying the specified Gaussian condition alone. The last two lines before OK count two reverse failures. These diagnostic rows supplement the proofs. The scan covers the whole possible equality branch below $2^{30}$. The class five scan stops at $2^{29}$ and serves as an additional control.
* At both moduli the program verifies primality and the nonresidue used for the transform. The two programs share source code. Matching summary lines alone do not certify every coefficient. Direct expansion uses a logarithmic-derivative recurrence for the eta product and checks every small prime row. The largest transforms take about 1.3 GB per process and the runner launches one at a time.
* In the integer cross-check the odd divisor sums use arguments below $2^{27}$, with $\sigma_1(m)\le m(1+\log m)$. For the first class a safe absolute accumulation bound is $16384\cdot8193\cdot48\cdot2^{26}(1+\log 2^{26})$. For class five it is $11586\cdot5794\cdot8\cdot2^{27}(1+\log 2^{27})$. Both fit in a signed 64-bit integer.

This is an AI-assisted internal review. Publication of the checks invites independent verification. It establishes no priority, external peer review or general answer to the extremal-prime question.
