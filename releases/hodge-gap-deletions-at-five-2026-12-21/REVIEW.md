# Internal audit and computational scope

The statements in [the overview](README.md) are conditional on the [geometric input](framework.md). We checked how the previous comparison and its degree flag enter the analytic arguments. We do not reprove the comparison itself. Numerical samples do not establish the hypotheses. All audits here are internal.

## Revisions after a second review

* In the optional [two-orbit calculation](side/two-orbits.md), the representative $W=11$ requires $(k,i)=(4,2)$. The previously transcribed size three has determinant zero. The four by four determinant is 3 modulo five and the dimension permits size four. [The driver](side/shadow.py) now checks this entry explicitly. The main proof of Theorem A does not use this alternative route.
* The companion [small-half calculation](side/boundary.md) includes the paired output unit in the definitions of the two weights. Its numerical examples check nonvanishing and determinants. The displayed polynomial identities are algebraic calculations.
* The [fixed-core procedure](fixed.md) specifies the prime set on which all three free orbits are allowed. All five-adic rows use a comparison at five.
* The [logarithmic row](support.md) is derived directly from the compressed commutator. In the boundary case $d=2a$ an additional zero in the first omitted row supplies the needed precision. The [division bound](framework.md) and [reflection identity](reflection.md) are included explicitly.
* The [two original filters](paths/audit.md) and [mixed-modulus audit](snf/AUDIT.md) are retained for comparison. Earlier internal section numbers in those notes identify exploratory tests. No proof requires access to an earlier private draft.

## Checks of Theorem A

The normalized quotient at five was recomputed from rational samples with two interpolation methods. [Full triangular commutation](side/audit.md) through modulus 25 rejects all 1,000 representatives of two phases. The sixth input row must be retained when compressing to five rows. Checking just a right eigenvector leaves eight spurious candidates. The estimates in [the empty-core proof](empty.md) and [the omitted shift calculation](yzero.md) handle arbitrarily long strings of zero digits. [Eight tail samples](check_tail.txt) are additional checks only.

The one-deletion proof checks all active translates, including the extra one for a small quarter multiplicity at eleven. [Integer packing](check_one.py) and [finite-field polynomials](o6/one.py) use separate implementations. Each of the two final sets at 23 contains 48,668 triples. The [sixth orbit](six.md) has a separate computation using the original digit difference. A preliminary sample had missed [44 simultaneous residue triples](o6/README.md). In particular $(2310,1330,90)$ with arbitrary independent additions of 4,620 passes the three original small cutoffs. Enlarging them removes all 44. These are counterexamples to the sufficiency of those cutoffs only.

## Checks of Theorem B

The first sieve uses exact [bottleneck paths](paths/paths.txt), with both optimality and feasibility checked. The original logarithms had 216 guaranteed digits, sufficient for the 207 needed. Independent exponentiation and the augmented lattice test reproduce the counts. One survivor $(9,22)$ for the two orbit multiplicities had passed at least one branch per prefix. It did not pass every branch. The joint odd-step test removes it and all the other members of that 949-pair sample.

For the mixed bound, 131,072 label words are covered by five integer inequalities. Positive-sum enumeration on weights 36 to 60 gives 77 distinct cores before the final test. Every one fails all 80 systems. Their completeness on the first 16 degrees is verified on all 16,384 words. For the last eight single-orbit cases, an [independent calculation](o6/end.py) recomputes the logarithms, tests the label words directly and evaluates the 32 actual leading squares. In the twice-repeated orbit of denominator 132 at phase two it gives determinants 3 and 2 at sizes 266 and 316 respectively. The proof uses size 316.

## Reproduction

Run the [verifier](verify_release.py) and follow the separate [timestamp instructions](AUTHORSHIP-PROTOCOL.md). The [replay script](replay.py) runs 22 drivers in their own directories, comparing the new output to the recorded text after normalizing line endings, an optional byte order mark, trailing spaces and blank lines. Use assertions. The scripts do not require network access. Theoretical comparisons with prior notes, and geometric hypotheses, remain outside these tests.
