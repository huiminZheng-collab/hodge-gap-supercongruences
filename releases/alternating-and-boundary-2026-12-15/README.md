# Alternating hypergeometric sums and boundary terms

**Anonymous research notes · 15 December 2026 · Candidate proofs for independent review**

[Five powers and a general pairing, 中文](general-pairing.md) · [Three powers and the analytic setup, 中文](d3-pairing.md) · [Full, half and reciprocal sixth-power sums, English](d6-extensions.md) · [Checks and review](REVIEW.md) · [Timestamp](timestamp/VERIFICATION.md)

## The weighted fifth-power question

For odd $m$ put

$$
A(m)=\sum_{k=0}^{(m-1)/2}(-1)^k(4k+1)\left(4^{-k}\binom{2k}{k}\right)^5 .
$$

Theorem 2 of [the pairing note](general-pairing.md) gives an argument for the following two branches of [Swisher's conjecture (A.3), p. 15](https://arxiv.org/pdf/1504.01028#page=15). Here $p$ is odd and $\Gamma_p$ is Morita's gamma function.

* For $p\equiv1\pmod4$ and $r\ge1$,
  $A(p^r)\equiv -p\Gamma_p(1/4)^4 A(p^{r-1})\pmod{p^{5r}}$.
* For $p\equiv3\pmod4$ one has $v_p(A(p))=3$, and for $r\ge2$,
  $A(p^r)\equiv p^4 A(p^{r-2})\pmod{p^{5r-2}}$.

The argument also handles full truncations and arbitrary positive multipliers, with the parity requirement for half truncations. It gives a test for equality in the valuation bound. At 359 and 659 an extra power always occurs, with an exact formula depending on a simple zero. The primes 3 and 5 show that neither uniform exponent can be increased.

The key step is a bilinear form on a finite-dimensional space obtained by dividing out differences. At parameter $-1$, reflection leaves a two-dimensional odd subspace for the fifth power. Its two isotropic lines are either preserved or interchanged. The prime-level result of [McCarthy and Osburn](https://arxiv.org/pdf/0708.3307#page=2) decides which occurs. Two integral character sums and an absolute-value bound identify the exact scalar in the first case. The formal power-series argument uses an injective map of a completed ring, so it does not require evaluating a power series centered at zero on its boundary.

## Other results and dependencies

The [cubic note](d3-pairing.md) gives the definitions and lemmas used in the fifth-power argument. It treats alternating cubic sums at binomial weight $-1/64$ and distinguishes the two prime types for the form $a^2+2b^2$. The sign of the ordinary trace is checked against finite sums at 11 and 17.

The [sixth-power note](d6-extensions.md) depends on the [companion manuscript](../d6-unit-root-2026-12-15/paper/d6_unit_root.pdf), signed manifest SHA-256 `a5118763929bb30674afec0072a84b145e7d7fd1866c18e8a6ea09e1635f809e`. For an offline reading, unpack both archives into the same parent directory. The three residual formulas evaluate one restricted series at positive, negative and negative half-integer arguments. They imply interpolation congruences of arbitrary order.

## Prior work and an addition to the companion bibliography

The [DataCite abstract for Alex Shvets, *Supercongruence towers for truncated hypergeometric series at 1 and −1*](https://api.datacite.org/dois/10.5281/zenodo.25078524) reports ordinary-prime results overlapping the cubic and sixth-power conclusions, including multipliers and half truncations. It mentions a Tate-algebra transfer and bilinear forms. The [Zenodo record](https://zenodo.org/records/25078525) records withdrawal by the owner on 11 December 2026. We could check its metadata only. The reason for withdrawal and the detailed arguments are unknown to us. The withdrawal does not determine the validity of the reported mathematics.

This notice supplements the bibliography of the frozen sixth-power manuscript, which cites the separate [prime-level paper by Shvets](https://doi.org/10.5281/zenodo.25080237). The withdrawn abstract does not settle the scope or priority of the exact residuals, modular identifications or valuation formulas. Its unweighted fifth-power statement differs from the alternating weighted problem above.

Section 7 of each Chinese note records relevant earlier work. In particular, [Guo and Zudilin](https://arxiv.org/pdf/2001.02311#page=12) treat the cubic case with weight $4k+1$ and multiplier one. Other recent work covers the nonordinary cubic recurrence. Only partial coverage of the weighted fifth-power problem could be verified in this search. No priority claim is made.

## Verification

From this directory run the following with Python 3.10 or later. The signature verifier requires `cryptography`. The mathematical checks use only the standard library, with PARI/GP for an independent additional check. Pass the path to GP in place of `gp` when needed.

```sh
python -B verify_release.py
python -B run_checks.py --gp gp
openssl ts -verify -in timestamp/manifest.tsr -queryfile timestamp/manifest.tsq -CAfile timestamp/sigstore-root.pem
openssl ts -verify -in timestamp/manifest.tsr -data RELEASE-MANIFEST.sha256 -CAfile timestamp/sigstore-root.pem
```

A complete replay ends with `REPLAY_OK,12,16`. Without GP the command `python -B run_checks.py` ends with `REPLAY_OK,12,0`. Check the trust root independently. See [protocol](AUTHORSHIP-PROTOCOL.md) and [rights](RIGHTS.md).

The proofs and tests were developed with substantial AI assistance. They have undergone internal adversarial review. They await external mathematical review and have no formal proof certificate. The repository account remains visible.
