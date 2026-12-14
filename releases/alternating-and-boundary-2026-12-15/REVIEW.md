# Review and verification record

## What to check first

1. In the cubic note verify the continuity of division over the completed coefficient ring and the uniqueness argument before specializing the parameter. The odd and even spaces and the two truncation conventions enter separately.
2. In the general pairing note check the order of the matrices. The polynomial coefficient matrix is the inverse of the matrix used on column vectors. The construction applies to all positive orders. The line argument uses the symmetric form at odd order. The specialization at 1 is outside this calculation.
3. In the fifth-power case check the two nonzero entries of the odd block. Their valuations must be 1 and 3 by the row bounds and the similitude factor. The trace on this block is half the difference of two odd integers. The last term in the reflected trace has a positive sign. At 5 the absolute-value estimate still gives strict inequality.
4. For the half truncation the upper boundary has a different factor and sign from the full sum. The two-step error in the interchanged case starts at valuation 8. The special primes in §6.1 demonstrate why pointwise sharpness requires a separate check.
5. In the sixth-power note check the sign at the negative half-integer argument and the term at zero in the reciprocal sum. Monic division is used to keep the factorial gain in the interpolation estimate. The proof depends on the all-prime identity of the companion manuscript.

## Finite tests

| Program and recorded output | Coverage |
| --- | --- |
| [Cubic pairing](observed/check_d3_pairing.txt) | 11 primes, 264 truncations, 528 normalized boundary comparisons. |
| [General pairing and odd plane](observed/check_general_pairing.txt) | 48 matrix cases of orders 1 through 8, 12 primes for the two traces, 157 weighted truncations. |
| [Independent trace](observed/check_odd_trace.txt) | 54 odd primes through 257. Uses the norm-one group and a quartic Jacobi sum. All 12 common triples of traces are checked against the trace-one computation. |
| [Additional valuations](observed/check_extra.txt) | Direct summation through twice the prime square at 359 and 659, including the half endpoint. Checks a second input for the slope. |
| [Sixth-power extensions](observed/check_d6_extensions.txt) | 11 primes, 51 pairs of prime and multiplier, 612 interpolation checks. Small inputs have a separate rational check. |
| [PARI/GP](observed/check_alternating.txt) | 176 weighted or unweighted alternating cases with cleared integer numerators. The runner compares 16 leading digits across implementations. |

The recorded transcripts were generated with Python 3.12 and PARI/GP 2.15.5. The GP command reserves a 128 MB stack for the exact integer calculation. Every run checks the exit status, diagnostics, final marker and the complete recorded output.

During review a first implementation of the two exceptional examples counted a factor of two twice in the denominator of the central coefficient recurrence. The corrected code uses $(2j-1)/(2j)$ and checks the first two weighted summands. The results agree with an independent common-denominator calculation and a seven-node difference calculation. This bug was confined to the auxiliary experiment.

The two arguments depending on prime-level character values should be checked against the indicated primary references. The finite tests are separate from the proofs, and all reviewers so far were part of the same AI-assisted effort.
