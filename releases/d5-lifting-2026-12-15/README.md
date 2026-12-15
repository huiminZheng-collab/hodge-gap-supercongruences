# Lifting surfaces and the level-256 trace

Anonymous research drafts · 15 December 2026 · version 1 of this package

**Question still open.** Does a prime $p\equiv 1\pmod{16}$ satisfy $c_p=2p$ for the weight-three eigenform of the first paper? In the alternating fifth-power problem this is the positive extremal branch. These papers give consequences of equality and examples testing the method. They supply neither such a prime nor an unconditional exclusion.

## Reading guide

| Manuscript | Main result | What it depends on |
| --- | --- | --- |
| [An extremal trace and an obstruction to lifting surfaces](paper/d5_lifting.pdf) · [TeX](paper/d5_lifting.tex) | Theorem 1 realizes the rank difference on the original surface product. Corollary 6 computes a conditional order in $K_0$. Theorem 8 gives an unconditional pair with the same numerical invariants and rationally conjugate Chow correspondences. | The level-256 case uses the earlier [elliptic surface](../d5-surface-2026-12-15/paper/d5_surface.pdf) and [integral calculation](../d5-ramification-2026-12-15/paper/d5_sha.pdf). The upper bound on the order uses Hu. |
| [Sharp lifting exponents for $K_0$ over truncated Witt rings](paper/d5_exponent.pdf) · [TeX](paper/d5_exponent.tex) | For dimension $D\le p-6$ the optimal uniform exponent for lifting classes from length one to length $n$ is $p^{\lfloor D/2\rfloor(n-1)}$. A single class on a product of curves attains the bound at every length. | The upper bound uses [Hu, v2, Proposition 11.1(i)](https://arxiv.org/pdf/2507.12458v2#page=86) for a full compatible smooth Witt system. The examples and the lower bound have separate proofs. |
| [Prescribed Witt length for surfaces in a fourth power of a Fermat curve](paper/d5_witt.pdf) · [TeX](paper/d5_witt.tex) | For every prime and every $N\ge 1$ the displayed family has universal deformation ring a formal power series ring over $W_N$. All six projections to pairs of factors are finite flat of the same degree. | Uses the six explicit graph terms and includes the calculation in characteristic two. The assertion over all local Artin test rings applies to this family. |
| [Jordan blocks of smooth finite self-correspondences](paper/d5_nilpotent.pdf) · [TeX](paper/d5_nilpotent.tex) | A restriction map can be encoded by size-two blocks of a smooth correspondence with two finite projections. There are invertible examples and arbitrarily long blocks on surfaces. | The comparison equivalence in Corollary 2 uses the earlier [compact support paper](../d5-coranks-2026-12-15/paper/d5_betti.pdf). The construction is independent of that equivalence. |

### What the obstruction detects

In Theorem 1 of the first paper put $m>0$, $t=v_p(m)$ and $n=1+\lfloor t/2\rfloor$. The canonical self-intersections of the constructed surfaces differ by $8m^2p(2p-c_p)$. At equality the two ranks of $R_m$ in degree two would be 1 in dyadic cohomology and 3 in crystalline cohomology. The surface representing it would lift over $W_n$ and admit no abstract lift over $W_{n+1}$, even allowing independent changes to the two targets. The proof of nonliftability does not use Hu. At $m=1$ an independent construction of a length-two lift of this specific surface would rule out equality.

In Theorem 8, for $p\equiv1\pmod{16}$, the two correspondences on a product of genus-two curves are conjugate in rational Chow correspondences. Their actions are even conjugate degree by degree on the underlying integral crystalline modules. One surface lifts over the full Witt ring. The other stops at any prescribed finite Witt length. Corollary 9 gives versions in every odd characteristic by using four squares and a different curve. These are examples against inferring liftability from these invariants alone. They have equal ranks across cohomology theories. The contrast is visible in the Hodge filtration.

[Vakil's universality theorem](https://math.stanford.edu/~vakil/files/Mjul0705.pdf#page=3) already gives prescribed lifting lengths for abstract varieties. The extra conclusions here concern simultaneous control of the projections, classes, obstruction and deformation ring in the respective constructions. No priority claim is made.

## Reproduction

From the package directory run the following with Python 3.11 or later. The four scripts use the standard library. Their concatenated output should equal [the recorded run](checks/replay.txt), up to newline conventions.

```sh
python -B checks/calibration.py
python -B checks/twin.py
python -B checks/obstruction.py
python -B checks/fermat.py
```

* [calibration.py](checks/calibration.py) lists the supersingular fibers internally for 17, 97 and 113 and counts points on one original fiber per prime.
* [twin.py](checks/twin.py) checks the genus-two input, point counts over two fields, the automorphism, graph intersection and Cartier–Manin coefficients. The two elliptic models compared over an algebraic closure may be twists over the quadratic field.
* [obstruction.py](checks/obstruction.py) checks the Chern coefficients by Newton recursion, the leading pairing for varied lifts, the Witt lengths and the truncation bounds.
* [fermat.py](checks/fermat.py) checks the Frobenius action, invariant weights and the transition-function calculation for 13 primes including 2.

These are finite checks of inputs and identities. They do not construct general high-degree sections or certify geometric existence. The proofs are in the manuscripts. For typesetting, run pdfLaTeX three times per source with shell escape disabled. A TeX Live 2024 installation was used for the two local builds. A different toolchain may change the PDF bytes.

## Integrity and status

Run `python -B verify_release.py` with the Python package `cryptography` available. Check the [external timestamp](timestamp/VERIFICATION.md) separately. The signature authenticates the release manifest. The timestamp covers its digest. The ZIP is a transport copy with a separate checksum.

See [rights](RIGHTS.md) and the [authorship protocol](AUTHORSHIP-PROTOCOL.md). The content omits the author's identity. The host account and public history may be linkable. The encrypted statement can be retained by anyone who downloads the package. No unblinding key is included.

AI systems contributed to the mathematics, adversarial review, writing, code and reproducibility checks. These are research drafts with internal checks. This release carries no claim of formal verification, independent peer review, journal submission or acceptance.
