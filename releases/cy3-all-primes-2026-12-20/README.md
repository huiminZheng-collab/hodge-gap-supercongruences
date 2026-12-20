# All-layer supercongruences for the fourteen rigid hypergeometric data

20 December 2026 · Anonymous research draft for independent review

[Manuscript](paper/cy3_layers.pdf) · [LaTeX source](paper/cy3_layers.tex) · [Timestamp](timestamp/VERIFICATION.md)

## Main result and scope

For the fourteen weight-four cases in [Roberts and Rodriguez Villegas, equation (3)](https://arxiv.org/pdf/1803.10834#page=2), let $F(M)$ be the sum of the first $M$ terms at argument 1. Let $m$ be the least common denominator of the upper parameters. The draft gives a proof that for every $p\nmid m$ with $F(p)$ a unit, and every $N,s\ge1$,

$$
 F(Np^s)-\gamma_p F(Np^{s-1})\in p^{3s}\mathbb Z_p,
 \qquad \gamma_p^2-a_p\gamma_p+p^3=0,\qquad |\gamma_p|_p=1.
$$

The quotient statement follows for $N=1$. Other multipliers need a unit denominator before taking ratios. The rank-three appendix gives only the arithmetic convergence statement with exponent $2s$. The general Hodge-gap conjecture remains open in this work.

[Blanco Gómez, Theorems 1.1 and 1.2 and Remark 10.1](https://doi.org/10.5281/zenodo.25032501) gives a stronger three-term identity for ordinary $p>5$. This paper uses the digit transfer and a residue functional. An integral lattice gives contraction at every admissible prime, with a different quadratic generator at 2 and 3. The identification uses [Long, Tu, Yui and Zudilin, Theorem 2 and Proposition 3](https://arxiv.org/abs/1705.01663v4) at primes greater than five and a separate Galois comparison to handle the smaller primes. The proof does not require function-field BSD or the previous weight-six result.

Independent reviewers may wish to start with the small-prime lattice in Section 4 and the permutation, character projector and specialization in Section 6. AI assistants contributed to derivation, drafting, computational checks and adversarial review. This paper has neither been peer reviewed nor checked in a proof assistant. No priority claim is made.

## Reproducibility

Use Python 3.10 or later from this directory. Both programs use only the standard library. Each runs with ordinary or optimized Python. Compare standard output after converting line endings to LF.

| Command | Expected output | Meaning |
| --- | --- | --- |
| `python -B checks/direct_checks.py` | [Truncations](checks/direct.txt) | Two ways of computing 176266 partial sums across 18 families. For unit cases the cross products test the predicted precision without using a modular identification. A sharp result refers to the cross product with the next ratio. |
| `python -B checks/check_orbits.py` | [Orbit sums](checks/orbits.txt) | Exact characters over finite fields for $p=2,3,5$. Checks the quadratic extension trace in all 20 admissible cases and four unit-root ratios for each of the 17 ordinary ones. |

The second program computes $a_p$ as $H_p-\chi_\alpha(p)p$ using the orbit sums and the tabulated character. This tests the calculation against direct truncation. It is not an independent construction of the modular form. In its output `H_p^2` denotes $H_{p^2}$. The case numbers in both programs follow the order of the ten unordered pairs from $1/2,1/3,1/4,1/6$ and then the four exceptional pairs in the paper. These finite tests are separate from the general proof.

Copy the TeX file alone into an empty directory. The build used TeX Live 2024 with `SOURCE_DATE_EPOCH=1797724800` and `FORCE_SOURCE_DATE=1` and three runs of `pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode cy3_layers.tex`. Other installations can give different bytes.

## Integrity and attribution

Run `python -B verify_release.py` in a clean copy with the Python `cryptography` package installed. See [RFC 3161 verification](timestamp/VERIFICATION.md), the [unblinding protocol](AUTHORSHIP-PROTOCOL.md) and [rights](RIGHTS.md). Public hosting metadata may link this anonymous text to an account. The receipt dates the signed release manifest. It does not establish identity, priority or correctness.
