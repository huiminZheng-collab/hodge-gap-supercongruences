# Differential independence of binomial layer series

20 December 2026 · Anonymous research draft

[Five-page manuscript](paper/layer_independence.pdf) · [LaTeX source](paper/layer_independence.tex) · [Finite checks](checks/check_layers.py) · [Output](checks/layer-check.txt)

The coefficients are alternating sums of powers of normalized central binomial coefficients, truncated at a full or half layer of length parameter $mp^a$. The variable of the generating function counts the layer $a$. The argument uses the valuation at 2 even though every layer prime $p$ is odd. This paper is self-contained and independent of the external Tate and BSD results.

## What the results say

- Fix a positive power $d$. After removing the elementary shifts when $p\mid m$, all the layer series and their derivatives are algebraically independent over the rational function field in the layer variable. This includes all odd primes together, both truncations and all distinct nonzero rational substitutions vanishing at zero. The half truncation requires odd multipliers.
- Vary the power. At each prime one may fix the odd part of the multiplier and include every admissible primitive multiplier with that odd part. For substitutions with a common nonzero leading coefficient at each prime and order, the same conclusion holds. The proof allows collisions of the dominant valuation terms. It uses a long interval on which digit sums stay large while the forced cancellation would repeatedly contract them.
- At fixed power all series obtained by extracting arithmetic progressions of layers, indexed by the stride and a residue representative $0\le b<h$, also satisfy joint differential independence. Here $b$ need not be coprime to $h$.

These results concern formal functions. They give no assertion of algebraic independence at any specified numerical argument. For the single-series implication of the classical local radius bound, see [Krattenthaler and Rivoal, page 2](https://arxiv.org/pdf/2502.09259#page=2). For a related use of partial derivatives and truncations see [Ostrowski, translated text](https://arxiv.org/abs/2211.02088). The present argument grew out of [the earlier layer note, section 5](../d5-constant-fields-2026-12-20/filtered-differences.md), available in the parent collection. AI assistants participated in the proofs, checks, drafting and adversarial review. External review is pending. No priority claim is made.

## Verification

From this directory run `python -B checks/check_layers.py` or `python -O -B checks/check_layers.py` with Python 3.10 or later. Compare the output to `checks/layer-check.txt` after normalizing line endings to LF. The standard-library program checks 625 last-term valuations directly, a pair of substitutions with the same first term, two Fourier filters and examples of equal growth rates. The comparison through 4096 layers uses binary digit counts. The three small comparisons use directly summed rational numbers. The finite checks illustrate the argument and do not certify independence.

For a clean PDF build copy the TeX source to an empty directory. With TeX Live 2024, set `SOURCE_DATE_EPOCH=1797724800` and `FORCE_SOURCE_DATE=1` and run `pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error layer_independence.tex` three times. Other installations may produce different bytes.

For the signed manifest run `python -B verify_release.py` in a clean copy with the Python `cryptography` package installed. See [RFC 3161 verification](timestamp/VERIFICATION.md), [the unblinding protocol](AUTHORSHIP-PROTOCOL.md) and [rights](RIGHTS.md). Public hosting records may link this anonymous text to an account. The timestamp covers the signed manifest and cannot certify identity, priority or correctness.
