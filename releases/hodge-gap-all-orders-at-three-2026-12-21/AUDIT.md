# Internal review and reproducibility

Review date 21 December 2026. The mathematical claim is conditional on the realization and hypotheses stated in the main note. This is an internal AI-assisted adversarial review. Separate implementations provide computational cross-checks. No independent peer review or formal verification is claimed.

## Review scope

* In the comparison argument the input vector belongs to the stable factor before the output is chosen. This is why cancellation works for each coefficient functional, including when the quotient shares roots with the factor. The error allowance for a fixed multiplier in the compactness argument need not be uniform in that multiplier. All such tests act on the same convergent subsequence.
* At scale $R+1$ the bound applies first to the product with the restricted denominator. A common ratio modulo nine is used only if the slope $R$ is present. When the first ratio is zero modulo three, each entry of the minor is already divisible by three. The denominator normalizing the common ratio in the other case includes the unit eigenvalue.
* The tail estimate uses only strictly positive final digits in the missing block. In the notation of the earlier extension, $K=0$ when $a\ge r$ and $K\le1$ when $a=r-1\ge1$. The earlier even-order consequence includes its rank-two cases, including $d=4$. This review checked these interfaces and hypotheses. It did not repeat the earlier geometric comparison or the whole even-order proof.
* The two implementations of the moment test use different orderings and different upper bounds in their finite searches. The fifth-moment filter alone suffices with the subsequent iterates. The last valid cost for that filter alone is 17. The seventh and ninth moments are optional checks. A sign in a comment accompanying the signed convolution in the working copy was corrected. The displayed identity and executable sum already agreed.

## Exact computations

The following five programs use integer arithmetic and the standard library. The [replay](replay.py) runs them with assertions enabled, collecting the output of each and comparing it with its recorded table after line-ending normalization. Direct optimized execution of the individual calculation scripts is disabled.

| Calculation | Source | Recorded output |
|---|---|---|
| Orbit bound and Jordan moments | [Code](jordan_filter.py) | [Table](jordan_filter.txt) |
| Centered iteration and lifts | [Code](iterate_filter.py) | [Table](iterate_filter.txt) |
| Divisor sums, factorials and convolution | [Code](verify_iterates.py) | [Table](verify_iterates.txt) |
| Small deletion counts, including [digit sums](multi_sieve.py) | [Code](residual_lines.py) | [Table](residual_lines.txt) |
| Alternative small-deletion calculation | [Code](verify_low.py) | [Table](verify_low.txt) |

The centered tests cover 944 candidate nonhalf lists with unrestricted half multiplicities. In the one-deletion calculation for the long families, the alternate progression step 486 makes the change in any unit word weight divisible by $3^6$. At precision $3^{17}$ the normalized values then have integer-valued representatives of degree at most two, and the minor has degree at most four. Five values suffice. The resulting 729 progressions split into 711 order failures, 15 ratio failures and 3 minor failures. For two deletions the alternate implementation uses only the point one and enumerates the three lifts at each digit. Both implementations recover the same two final residues and the same failure of the recurrence. The short-order tests use the full digit alphabet in 72 and 238 cases.

The tests eliminate hypothetical gaps under the stated assumptions. A failed necessary test on data with no established factor is not a counterexample to the conjecture.
