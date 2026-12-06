# Reproduction record — 6 December 2026

This is an internal technical audit of a review draft. It is not external peer review and does not certify a universal theorem by computation.

## Mathematical replay

Python 3.12.4 and PARI/GP 2.15.5 were used. All six suites were rerun from the public staging copies. All processes exited successfully; the GP combined output contained no `***`, syntax error or user error. The two modular-interface outputs agree line for line. The runner checks both exit codes and explicit completion markers.

| Suite | Finite coverage | Observed result |
|---|---|---|
| Core Python | 34 full-block pairs modulo p^12; 27 tower/residue identities; 6 annulus checks; 54 eigenfunctional rows modulo p^12; 34 small-prime/shifted-filtration checks; 25 full-sum layer pairs | All passed |
| Core PARI/GP | 34 full-block pairs; 27 tower/residue identities; 54 eigenfunctional rows; 34 small-prime checks; 25 full-sum layer pairs | All passed |
| Modular Python | 45 unit-root pairs; 33 three-term residuals; nonordinary first layer at p=23; exact p=3,5 certificates; exact half-tail counterexample | All passed to the stated precision |
| Modular PARI/GP | Same finite plan, independent arithmetic implementation; also compares two eta-product expressions through degree 43 | Output agrees with Python |
| Foundation Python | 6 tail reflections; 216 parity coefficients; 180 block checks; 77 ordinary towers with 142 Hankel, 284 invariant-moment and 104 highest-moment checks | All passed |
| Foundation PARI/GP | 11 reflections; 270 parity coefficients; 21 ordinary towers with 69 Hankel, 138 invariant-moment and 57 highest-moment checks | All passed |

The core local-block primes are 3, 5, 7, 11, 13. The full-sum plan is explicitly listed in the scripts and reaches Hankel layer 4 at p=3,5. The separate modular plan uses `(prime, maximum truncation layer)` equal to `(3,8),(5,6),(7,5),(11,4),(13,4),(17,3),(19,3),(23,2),(29,3),(31,3),(37,2),(41,2),(43,2)`. Prime 23 is excluded from unit-root division. Its first Hankel layer is still tested. Arithmetic is performed modulo `p^(5*S+2)`; the raw output records this precision. A zero residue is reported with a cap and a zero flag, not as an exact infinite valuation.

The Python modular script constructs exact central binomial integers and finite eta products and uses Newton/Hensel lifting. The GP version tracks p-valuations and unit factors, uses Euler's pentagonal series, and iterates a different fixed-point formula for the unit root. Neither imports the candidate-proof implementation. Finite agreement is evidence for these cases, not a proof of the unestablished modular comparison.

Fresh logs are in `observed/`. To rerun both engines, from this package directory:

```sh
python run_checks.py --gp gp --output-dir ../fresh-d6-checks
```

Omit `--gp gp` to run only Python. Supply an executable path if GP is not on PATH. The runner removes `PYTHONOPTIMIZE` before launching mathematical Python suites; the older core/foundation scripts also explicitly refuse optimized execution. The release manifest/signature verifier uses explicit checks and remains active with `python -O`.

## Source, PDF, and content anonymity

The new main paper was compiled twice with pdfLaTeX (TeX Live 2024). The final log has no unresolved references, LaTeX warnings, overfull boxes or underfull boxes. Its 11 pages and all 15 pages of the unchanged foundation PDF were rendered with Poppler and visually inspected. The text, equations and references are legible, with no clipped content detected.

Both PDFs have author metadata `Anonymous`; neither contains a form, embedded file or JavaScript action. Their local page-navigation GoTo action is retained. Public text and extracted PDF text/metadata were scanned for the privately supplied identity, contact email patterns, local home paths and private-key markers. No finding remained. The foundation source/PDF exactly match the earlier frozen package.

These are checks of the delivered PDF bytes, not a claim that arbitrary LaTeX installations reproduce identical PDF bytes. The hosting account is visible; content anonymity does not mean unlinkability.

## Byte integrity and time evidence

`verify_release.py` verifies both manifests, the anonymous Ed25519 signature, and the ciphertext/author-commitment binding. Timestamp verification is deliberately separate and uses both the saved request and the exact manifest bytes. See `AUTHORSHIP-PROTOCOL.md` and `timestamp/VERIFICATION.md` for the commands and the explicit FreeTSA trust assumption. The payload is frozen before the timestamp is requested; only the separate timestamp sidecars are then added. No claim of mathematical correctness, authorship priority or journal acceptance follows from those cryptographic checks.
