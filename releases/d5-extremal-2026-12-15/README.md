# Extremal traces for a weight-three newform of level 256

Anonymous research draft, 15 December 2026 · [PDF](paper/d5_extremal.pdf) · [TeX](paper/d5_extremal.tex) · [Review and reproduction](REVIEW.md) · [RFC 3161](timestamp/VERIFICATION.md)

Does the weight-three newform for the unweighted alternating fifth powers ever have $c_p=2p$? The equality would give a double root of the good Hecke polynomial. **The existence question remains open.** No odd prime below $2^{30}$ gives equality.

## What the paper proves

* For $p\equiv1\pmod4$ the depth $v_2(2p-c_p)$ is a splitting test in an explicit tower. We determine the degree at every step. Theorem 1.1 gives the natural density when a congruence modulo any power of three is imposed as well. Equality has density zero.
* The maximal subextension abelian over the eighth cyclotomic field gives a test by two binary quadratic forms. For equality one needs $p\equiv1\pmod{32}$, $p=x^2+1024y^2=u^2+2048z^2$ and $y\equiv z\equiv(p-1)/32\pmod2$. Table 1 gives weaker tests that are exact at lower depths. The full pair alone leaves 75553, whose depth is nine.
* A ray class test over a nonnormal quartic field raises the guaranteed depth to eleven. Its intersection with the preceding pair of tests has density $1/16384$. Adding the polynomial test modulo three gives density $3/131072$. The prime 615137 passes all these tests and has depth exactly eleven.
* Section 7 uses the critical-line statement for Dedekind zeta functions to give an asymptotic upper bound with leading term $\sqrt X/6$. That input is separate from the group calculations, the density formulas and the finite search. The proof states the exact dependency and links to the reported checks of the analytic input.

## Prerequisites

The [main paper](../d5-unweighted-2026-12-15/paper/d5_unweighted.pdf) identifies the form and connects its coefficients to the sums. The [first supplement](../d5-residues-2026-12-15/paper/d5_residues.pdf) gives the eta congruences and the earlier necessary conditions. Both remain frozen. For offline use place all three release directories side by side.

## Reproduce

Use Python 3.10 or later from this release directory. The arithmetic checks use the Python standard library. The signature verifier requires the Python cryptography package. The full run additionally needs a C++17 compiler and about 1.3 GB of available memory for a large transform.

~~~sh
python -B verify_release.py
python -B run_checks.py --compiler g++ --full
~~~

The last line of the full replay is `EXTREMAL_REPLAY_OK | full`. Omit `--full` for the low-index transforms and all 18 direct integer checks. Omit both compiler options for just the group, ray and modular calculations. The runner works in a temporary directory. To typeset, run pdfLaTeX three times on the TeX source with shell escape disabled and an output directory outside the release.

[Authorship protocol](AUTHORSHIP-PROTOCOL.md) · [Rights](RIGHTS.md) · [Signed manifest](RELEASE-MANIFEST.sha256)

The signed manifest binds the encrypted declaration. The public repository and account history can link this content to its publisher. This AI-assisted work is offered for independent review.
