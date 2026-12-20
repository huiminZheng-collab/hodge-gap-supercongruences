# Level 256 over finite fields and higher differences of alternating sums

20 December 2026 · Anonymous research drafts for independent review

## Results and dependencies

1. [Geometric paper](paper/d5_constants.pdf) · [LaTeX source](paper/d5_constants.tex). Theorem 1.1 identifies the rational twist by two small traces and gives the degree-four $L$-polynomial in every finite constant extension at every odd prime. It uses the [earlier newform calculation](../d5-unweighted-2026-12-15/paper/d5_unweighted.tex) and the [comparison over the sixteenth cyclotomic field](../d5-surface-2026-12-15/paper/d5_surface.tex). The descent and Euler factors are independent of BSD.
2. **Conditional geometry.** Theorem 1.2 and Corollary 1.3 assume (B), the BSD rank identity for elliptic curves over global function fields of positive characteristic. The route from (B) to the weight-three semisimplicity input is due to [Ulmer, Theorem 1 (1995)](https://doi.org/10.1155/S1073792895000262). We apply this to eliminate the extremal trace and identify the rank jump with $c_p=0$. Otherwise the geometric rank is zero. At a jump put $k_r=\mathbb F_{p^r}$ and $d_r=\gcd(2,r)$. Over $k_r(E)$ the rank is $2d_r$ and the Tate–Shafarevich group has additive description $(k_r/k_{d_r})^{\oplus2}$. In particular the group can vanish over the ground field while extension invariants are nonzero. Section 6 gives the calculation and its compatibility with restriction.
3. [Higher differences](filtered-differences.md) and [reflection signs](reflection.md) are in Chinese. For the fifth power each extra factor $X-p^{5+i}$ increases the guaranteed valuation slope by one at the cost of one extra level. Two exceptional orders at $p=31$ admit simple roots computed modulo $31^8$. The general construction treats all positive integral powers and gives infinitely many simple poles of the layer generating function. For even powers the half-length signs and the two-step reduction require separate bookkeeping. These arguments are independent of (B) for the stated polynomial inputs. Using the zero-coefficient result at **all** nonordinary fifth-power primes invokes the conditional comparison above.

For (B) see the [OpenAI family 386 scope](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/lean/docs/386.md) and [function-field targets](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/lean/OAI/AlgebraicGeometry/FunctionFieldBSD/Comparator.lean) at the pinned revision. See also [the merge discussion](https://github.com/openai/math/pull/10). This release uses the announced theorem as an explicit hypothesis. It includes no independent kernel replay of family 386. The deductions in these drafts have not been formalized. AI assistants participated in derivation, drafting, code and adversarial review. External review is still needed. No priority claim is intended.

## Reproducing the checks

Run from this directory with a recent Python 3. The four calculations use only the standard library. Match standard output after normalizing line endings to LF. The same checks run with `python -O -B`.

| Command | Expected output | What it checks |
| --- | --- | --- |
| `python -B checks/check_surface.py` | [point counts](checks/surface-check.txt) | 45 prime fields, 10 quadratic, 3 cubic and 1 quartic extension, plus lattice checks |
| `python -B checks/check_cascade.py` | [differences](checks/cascade-check.txt) | Truncated sums, boundary coefficients and lifts at 7, 13 and 31 |
| `python -B checks/half_only.py` | [half lengths](checks/half-check.txt) | Independent calculation using only half lengths |
| `python -B checks/check_even.py` | [signs](checks/even-check.txt) | Two rational interpolation matrices and all seven comparisons in section 4 of the reflection note |

The tests are finite. They do not certify the general arguments. The earlier releases linked above are siblings in the repository. They are outside this transport archive.

To rebuild the PDF, copy `paper/d5_constants.tex` to an empty directory and run `pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode d5_constants.tex` three times there. The build used TeX Live 2024 with `SOURCE_DATE_EPOCH=1797724800` and `FORCE_SOURCE_DATE=1`. Different TeX installations may change the PDF bytes.

## Integrity and attribution

In a clean copy run `python -B verify_release.py` with the Python `cryptography` package installed. See the [signature and unblinding protocol](AUTHORSHIP-PROTOCOL.md), [RFC 3161 verification](timestamp/VERIFICATION.md) and [rights statement](RIGHTS.md). The timestamp binds the signed release manifest. Repository metadata can link this anonymous text to a hosting account. The receipt establishes neither author identity nor mathematical correctness.
