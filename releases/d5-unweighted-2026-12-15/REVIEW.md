# Audit notes for the unweighted fifth powers

This is an internal, AI-assisted review. Three additional agents challenged the geometric, modular and arithmetic arguments separately and reread the assembled manuscript. No unresolved mathematical blocker was identified in that process. This does not certify correctness.

## Points where the proof could fail

1. **Boundary monodromy and reduction.** Local cleanness is proved over the complex numbers. Compact support is transported separately over the odd-prime base by a relative normal crossings construction. A chart proof handles signed linear intersections, including inconsistent cycles and strings crossing the negative edge. The boundary resolution uses all sheets with finite coefficients. The projectors are formed only over the 2-adic field. Functoriality for the open cover supplies inversion even without an extension to a chosen compactification.
2. **Dimension and sign.** The negative deck part has dimension five. Inversion has trace one there. Twisting over the quadratic extension of each current field, including the field of order $p^2$, gives the second trace. Pairing and Newton's identity determine the determinant sign at the six primes because each first trace is nonzero. The conditional inference from a few experimentally matching traces alone is avoided.
3. **Modular input.** The eta quotients give two quadratic twists with identical squared odd-prime coefficients. Hecke verification uses the bound 96, the prime-power relation and commutativity, including the bad prime. The supplement [reconstructs the finite comparison](comparison.md) including the reduction to a pro-2 image and a check on the order-64 quotient. The manuscript invokes [Grenié, §4.2](https://arxiv.org/pdf/math/0506053#page=11) only for the six characteristic polynomials. The twelve trace checks are supplementary.
4. **Printed coefficients.** [Beukers and Delaygue, p. 948](https://dspace.library.uu.nl/bitstream/handle/1874/427017/1_s2.0_S0019357722000258_main.pdf?isAllowed=y&sequence=1#page=3) display a square. Replacing it by an absolute square accounts for the nebentypus. The ordinary counterexamples at 3 and 7 and the separate coefficient at 25 were checked against the source. Review corrected an initial claim of agreement through degree 29. Agreement with the display at odd prime indices through 29 is sufficient to describe the match. The proof defines its eigenform independently.
5. **Two trace calculations.** The transfer matrix and the étale representation are compared through polynomials. In particular the construction does not assert a crystalline comparison isomorphism. In the reflected trace the final digit has weight $pU_0(1/(2p+2))$ with positive sign. In the half truncation the endpoint is evaluated at $-m/2$.
6. **Precision.** The first column of the adjugate uses the two rows divisible by $p^2,p^4$. The exponent $4r+2$ applies to the sequence with the middle root removed. For the zero-coefficient case the two-dimensional negative primary part is semisimple by the isometry argument. No such argument is assumed for an arbitrary repeated eigenvalue.

## Numerical audit trail

The recorded runs used CPython 3.12.4 and PARI/GP 2.15.5. Code is in [checks](checks/) and outputs are in [observed](observed/). All finite checks use exact integers, finite fields or residue rings.

| Program | Role |
| --- | --- |
| [point_counts.py](checks/point_counts.py) | Computes both point counts for 13 prime fields and 7 quadratic extensions. The latter include the six polynomials in the paper plus 3. Stored pairs are checked after evaluation. |
| [check_eta_hecke.py](checks/check_eta_hecke.py) | Verifies the eta cusp data, initial coefficients, 4608 coefficient identities across two forms, the twist and twelve modular predictions. |
| [check_six_primes.py](checks/check_six_primes.py) | Verifies the finite permutation and factorization calculations in the supplement. |
| [check_odd_trace.py](checks/check_odd_trace.py) | Reproduces the companion study's independent trace table for 54 odd primes through 257. The geometric second trace is computed by a norm-one parametrization. |
| [check_fifth_filter.py](checks/check_fifth_filter.py) | Uses that verified table to compare 115 four-term relations and 210 ordinary filtered congruences over ten primes. The final numeric column is the first normalized four-term digit. |
| [check_even_arithmetic.py](checks/check_even_arithmetic.py) | Tests the printed sign, raw and filtered digits, sieves the 2261 odd primes by binomial sums and computes the three pairs of residues in Section 7. The extra ordinary digit formulas in the code serve as diagnostics. Only the direct $p=7$ values are needed for ordinary sharpness. |
| [check_forms.gp](checks/check_forms.gp) | Checks the two modular orbits on 55 primes and sieves the eta product coefficients through 20000. Here the reflected trace is inferred from the companion odd trace formula. The polynomial comparison in Section 3 uses direct point counts. |

The [runner](run_checks.py) cross-checks complete polynomials on the six primes, all twelve modular traces, and the two trace algorithms on their overlaps. Its GP run includes the same 54 primes as the companion computation plus 337. The auxiliary odd-trace formula used in some checks is unnecessary for the mathematical proof of the six-prime comparison.

## Related work and boundaries

The [Liu preprint](https://hexagonmath.org/pdf/2611.01265v1#page=74) discusses an inversion splitting and a possible twisted symmetric square. The paper states the precise open double cover compared here. The [abstract of a withdrawn preprint](https://api.datacite.org/dois/10.5281/zenodo.25078524) reports related ordinary-prime congruences. Its full text was unavailable for review. The searches of preprints, indexed literature and public repositories were incomplete. No priority inference is drawn. No formal proof checker, journal referee or independent human mathematical reviewer is claimed.

The package is a separate addition to the December 15 companion notes. It leaves the earlier frozen releases unchanged.
