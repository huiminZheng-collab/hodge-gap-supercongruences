# Review notes for the December 15 manuscript

## What changed in the argument

The December 6 arithmetic draft proved a limit estimate and gave a criterion for identifying the limit. The present manuscript rebuilds the arithmetic part in a polynomial quotient, proves the trace comparison and uses it to identify the factor on the stable plane. All internal lemmas needed from the earlier work are proved in the new manuscript. The external mathematical inputs are listed in its bibliography.

Three AI-assisted reviews separately examined the arithmetic reduction, the cyclic digit trace and the geometric comparison. All three reread the corresponding sections of the combined English text. The lead review checked their interfaces, the exceptional primes and the sign of the boundary. These checks belong to the same research effort. An independent referee should examine the following points.

1. **Division and traces, §§2–3.** Division by the difference operator has small denominators. The argument uses an extra radius before division. Check row decay, the two orders in the cyclic trace and the minus sign from reflecting a difference.
2. **Integral plane, §4.** Check the annulus used to extract the residue, the two different reflection centers, and the factorial bound in the invariant basis. The coefficient of degree four at 5 needs a separate cancellation against the weighted sum. The first congruence cannot follow from the valuation of the off-diagonal entry alone.
3. **Closed digit cycles, §5.** A test modulo $p^r$ through degree five loses every carried term once its sixth power is taken. The enhanced test checks the sign and the unit *before* taking sixth powers, including strings of middle digits. Check all three endpoint words separately.
4. **Good reduction, §6.** A prime-field identity by itself does not determine the required trace at powers. Check the relative blowup charts, the parity of each new divisor, and the finite normalization. The reduced boundary can have crossings. The revised argument uses smooth proper base change on each labeled component and each intersection separately.
5. **Factor selection, §7.** The ordinary case only needs the valuations of the roots. The all-prime extension additionally uses a reflected trace, the last character at the endpoint, the integral trace bound and a finite small-prime check. Invariance of the positive subspace suffices for computing its trace by projection.
6. **Boundary and exceptions, §8.** The difference operator contributes a minus sign at the upper end. For 3 at input 2 one must remove the six powers contributed by the central binomial coefficient. At 59 and 97 the residual for multiplier one at the first step has valuation 12. These examples concern an extrapolation of a numerical observation in Remark 10.4 of [Blanco Gómez](https://doi.org/10.5281/zenodo.25032501). They leave that paper's weight-four results untouched.

## Reproduction coverage

| Check | Inputs and comparison |
| --- | --- |
| [Three-term residual](observed/asd_check.txt) | 29 pairs of prime and truncation. Python tracks units modulo $p^{42}$ and certifies the table. PARI/GP uses a cleared integer recurrence and checks two eta expansions. |
| [Earlier modular tests](observed/modular_residual.txt) | 45 root rows and 33 residual rows in two implementations. The earlier finite test is retained with an updated scope marker. |
| [Extension traces](observed/verify_trace.txt) | 27 finite fields, 3,248 Jacobi terms and six direct rational residuals. Includes two nonordinary fields at 23. |
| [Signed carries](observed/check_carries.txt) | 16 finite fields, 4,574 terms, 4,074 with carries, 2,221 with propagation. Working modulus $p^{r+3}$ leaves at least three digits after removing all carries. |
| [Reflected trace](observed/check_reflection.txt) | 13 odd primes from 3 through 43, including the extra endpoint. Interpolation modulo $p^{16}$ and a count on the norm-one group. |

These ranges overlap. They should not be added to estimate the number of distinct tests. The runner checks exact logs and GP diagnostics in addition to process return codes. Development used Python 3.12, PARI/GP 2.15.5 and TeX Live 2024.

## Limits of this review

No finite set of tests can establish the uniform model over all odd primes. No formal proof assistant was used. The proof uses the classical prime-field formulas, the Gross–Koblitz formula, smooth proper base change, the trace formula, Chebotarev density and the modular representations. Two recent preprints suggested methods. Their main theorems are not required as inputs. This package contains no claim about all hypergeometric parameters or about precedence over concurrent work.
