# Limits of bounded-degree splitting tests for extremal traces

Anonymous addendum of 15 December 2026 · [PDF](paper/d5_bounded.pdf) · [TeX](paper/d5_bounded.tex) · [Checks](checks/commutators.py) · [RFC 3161](timestamp/VERIFICATION.md)

The [companion paper](../d5-extremal-2026-12-15/paper/d5_extremal.pdf) turns the question $c_p=2p$ into complete splitting in a dyadic tower. This note proves a limitation of two methods for testing that splitting.

* Allow finite abelian extensions over arbitrary number fields of degree at most $m$, even outside the tower. Also allow finite Galois representations of dimension at most $m$ over finite local rings of odd residue characteristic. Take $m\ge2$ and $a=\lfloor\log_2 m\rfloor$.
* Every finite collection admits a positive density of primes splitting completely in its fields with $v_2(2p-c_p)=4a+5$. In particular, for quartic base fields and arbitrary fixed congruences at odd moduli, such primes can stop at depth thirteen.
* The intersection of the entire compositum with the tower is contained in layer $\max(14,4a+8)$. The containing layer is optimal for $2\le m\le7$. For $m=2,3$ the maximal intersection has degree 4096 over the rationals. Theorem 1.1 also gives the exact density after any finite set of these splitting conditions, at every sufficiently deep layer.
* Existence of an extremal prime remains open. There is no assertion of a prime splitting in the infinite compositum. The result restricts what fixed auxiliary tests can certify.

## Reproduction and review

Use Python 3.10 or later in this directory. The signature verifier needs the cryptography package. The group certificate needs only the standard library.

~~~sh
python -B verify_release.py
python -B -O checks/commutators.py
~~~

Compare with [the recorded output](checks/observed.txt). Build the PDF with three passes of pdfLaTeX with shell escape disabled, directing output outside the release.

The first line of the computation is used for optimality at depth sixteen. It checks all 256 possible pairs at coordinate modulus 256, using the norm constraint modulo 512. Conjugation takes place inside the subgroup of index four. Internal review reproduced the four vectors independently. In particular the even-parity vector 101 is absent. The second line samples powers from $a=1$ to $16$ and is a diagnostic check of formulas proved uniformly in the text. The proof of the upper bound uses no finite search.

The companion supplies the dyadic model, the filtration and the result about the maximal subfield abelian over the eighth cyclotomic field. A second review checked the quantifiers over external fields, the permutation action on lines and the commutator estimates. A full orbit of length $2^a$ is treated separately from the case of shorter cycles. The argument takes place in an absolute pro-2 Sylow subgroup before restriction to the tower, which avoids interchanging images and intersections. No analytic hypothesis on zeta functions is used.

This is an AI-assisted research draft with internal review. [Signed manifest](RELEASE-MANIFEST.sha256) · [Authorship protocol](AUTHORSHIP-PROTOCOL.md) · [Rights](RIGHTS.md). The hosting account remains visible. The note and the companion have separate signatures and external timestamps.
