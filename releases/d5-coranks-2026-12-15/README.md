# Divisible coranks, a single Betti number and the image at five

**15 December 2026 · Anonymous research drafts · Version d5-coranks-2026-12-15**

For the weight-three newform of level 256 attached to the alternating fifth-power sum, could a prime have $c_p=2p$? At such a prime the elliptic surface in this project would have divisible Tate–Shafarevich coranks four at 2 and two at the characteristic. These papers study what that discrepancy would force. **Existence and exclusion both remain open.**

## Reading guide

| Manuscript | Result | Dependency |
| --- | --- | --- |
| [A single compactly supported Betti number and Frobenius kernels](paper/d5_betti.pdf) · [TeX](paper/d5_betti.tex) | Theorems 1, 2 and 7 reduce comparison through a fixed degree to one degree on a class with one smooth boundary divisor. Proposition 9 treats number field coefficients under a stronger degree bound. Corollary 10 gives the Brauer test. Theorem 11 realizes the corank discrepancy. | Sections 1–5 are general. Section 6 uses the previous surface and primary group calculations. |
| [Constant extensions and the flat Cassels–Tate pairing at level 256](paper/d5_pairing.pdf) · [TeX](paper/d5_pairing.tex) | Theorems 1 and 2 give the two constant-tower modules and a simultaneous isometry class of pairings in the hypothetical equality case. | Uses the two primary groups and their crystalline coordinates in the previous work. |
| [Odd primary groups and the exceptional image at five](paper/d5_odd.pdf) · [TeX](paper/d5_odd.tex) | Integral images, primary groups outside 2 and the characteristic, densities, a signed test modulo 25, a ray character formula modulo 5 and finite congruence tests. | Uses the modular identification, geometric lattice and image at 3 in the previous work. |

For the general comparison, fix the characteristic and compare rational étale or rigid cohomology over an algebraic closure of the finite field. The test in degree $n$ is on complements of a smooth connected divisor in a smooth connected projective $(n+1)$-fold, subject to the positivity and lower-vanishing hypotheses in Theorem 1. Agreement must hold for **every** such pair. Each specified finite list of ranks can be encoded by a single pair. The reduction does not prove the general independence conjecture. The paper uses [van Dobben de Bruyn's descent argument](https://arxiv.org/pdf/1808.00119) and records the [Friedlander–Lawson moving theorem](https://doi.org/10.1007/s002220050219) as prior work.

For the application let $p\equiv1\pmod{16}$. The new open threefold $U$ may require an extension of the field of definition. Its smooth projective compactification has second Betti number 30. Its two compactly supported dimensions recover the two **prime-field** coranks.

| Branch | Étale $b_{2,c}(U,\mathbb Q_2)$ | Rigid $b_{2,c}(U)$ |
| --- | ---: | ---: |
| $c_p\ne 2p$ | 0 | 0 |
| $c_p=2p$ | 4 | 2 |

At equality the dual Selmer module over the constant $\mathbb Z_p$-extension of the prime field would be two copies of $\mathbb Z_p[[T]]/(pT^2)$. Its characteristic element has order four at $T=0$, and its coinvariants have rank two. This accounts for the difference within the calculated tower and duality constraints. It leaves open whether the extremal branch occurs geometrically.

The signed test requires $p=X^2+80Z^2$ and $(X/5)=(-1)^Z$ for equality, where the symbol is the Legendre symbol. These conditions are equivalent to $25\mid 2p-c_p$ on this progression. In the earlier list of 50 primes of dyadic depth at least 18 below $2^{32}$, six pass the test and none attain equality. For example,

$$
p=3919931969=30567^2+80\cdot6109^2,\qquad
2p-c_p=2^{19}3^4 5^2\cdot13.
$$

Corollary 7 of the odd-primary paper explains why arbitrary fixed finite identity congruences of the indicated kind still admit nonextremal primes of positive density. The search range is unchanged.

## Earlier project inputs

- [The modular form and alternating fifth powers](../d5-unweighted-2026-12-15/README.md)
- [The dyadic tower and the image at three](../d5-extremal-2026-12-15/README.md)
- [The surface, geometric representations and original search](../d5-surface-2026-12-15/README.md)
- [The two primary groups and their descent](../d5-ramification-2026-12-15/paper/d5_sha.pdf)

These relative links resolve in the repository. The ZIP contains the three current papers and their checks. Earlier releases remain separate.

## Reproduction

Use Python 3.10 or later from this release directory. The five calculation scripts use only the standard library. Run them in this order and compare the concatenated output with [replay.txt](checks/replay.txt). The same output was obtained with and without the Python optimization flag.

```sh
python -B checks/cyclic_pairing.py
python -B checks/odd_primary.py
python -B checks/five_filter.py
python -B checks/ray_theta.py
python -B checks/deep_filter.py
```

The first program checks 57 small cyclic models and 11,133 transfer adjunctions. These are tests of algebraic formulas. The second checks the Sturm calculation through 864 and several finite group quotients. The next two use separate implementations to compare the ideal formulas and eta products through index 8192, including 1026 odd primes other than five. The last program checks the 50 archived entries against the new test and [ten direct evaluations](checks/direct-10.csv). The [search log](checks/recheck-32.csv) and [integer evaluation code](checks/deep.cpp) are byte copies from the earlier surface release. All 50 coefficients were also recomputed directly in this review. The calculation is separate from the two original transform-based searches.

To repeat the integer calculation, build the C++17 program outside the release directory. The optional final flag selects all 50 rows. Omitting that flag runs the ten selected rows.

```sh
c++ -std=c++17 -O3 checks/deep.cpp -o ../direct-coefficients
python -B checks/deep_filter.py ../direct-coefficients --all
```

Build the papers in a scratch copy with a full TeX installation. Run pdfLaTeX three times on each TeX file with shell escape disabled. Two separate builds using the same local toolchain gave identical PDF bytes.

## Provenance and limits

The drafts were prepared with AI assistance and underwent internal adversarial checks. Independent peer review and priority are unestablished. No submission or acceptance is implied. The authorship claim is encrypted, and recovery material is kept outside the public package. The hosting account can be linkable.

Run `python -B verify_release.py` with the Python package `cryptography` installed to verify the manifests and Ed25519 signature. See the [authorship protocol](AUTHORSHIP-PROTOCOL.md), [rights](RIGHTS.md) and [RFC 3161 evidence](timestamp/VERIFICATION.md). The timestamp covers the release manifest, which commits to the papers, checks and authorship evidence. The transport archive, signature sidecar, timestamp files and Git commit are outside the timestamped manifest.
