# Sixth powers and the weight-six unit root

**Anonymous research draft · 15 December 2026**

[Paper, 12 pages](paper/d6_unit_root.pdf) · [LaTeX](paper/d6_unit_root.tex) · [Review notes](REVIEW.md) · [Provenance](AUTHORSHIP-PROTOCOL.md) · [Timestamp](timestamp/VERIFICATION.md)

Let $\alpha_k=4^{-k}\binom{2k}{k}$, $F(N)=\sum_{0\le k<N}\alpha_k^6$, and $a_p$ be the prime coefficient of the normalized newform of weight six and level eight. The draft gives a proof of the following identity for every odd prime $p$ and positive $N$.

$$F(p^2N)-a_pF(pN)+p^5F(N)=(N\alpha_N)^6 g_p(N).$$

Here $g_p$ is a restricted integral series divisible by $p^{11}$, with $5^{10}$ at $p=5$. In addition $F(pN)\equiv a_pF(N)\pmod{p^5}$. At ordinary primes let $\gamma_p$ be the unit root of $X^2-a_pX+p^5$. The resulting congruence

$$F(mp^s)\equiv \gamma_p F(mp^{s-1})\pmod{p^{5s}}$$

holds for every positive $m,s$. This would give the full-truncation prediction in §3, (4) of [Roberts and Rodriguez Villegas](https://arxiv.org/abs/1803.10834). The general Hodge-gap conjecture remains outside the scope of this work.

## Changes from the December 6 draft

The earlier arithmetic proof left the modular identification open. The new version includes the needed arithmetic arguments, identifies the degree-two factor by extension-field traces, and obtains a three-term identity even at nonordinary primes. Section 8 gives exact valuation formulas at five primes. All earlier release files are preserved separately.

This is an AI-assisted candidate proof for independent review. The mathematical checks below have finite scope. No external peer review, formal verification or priority claim is implied.

## Verify the release

Use the archive or a checkout preserving exact file bytes, including LF line endings. From this directory, with Python 3.10 or newer and the Python package `cryptography`, run

```sh
python -B verify_release.py
openssl ts -verify -in timestamp/manifest.tsr -queryfile timestamp/manifest.tsq -CAfile timestamp/sigstore-root.pem
openssl ts -verify -in timestamp/manifest.tsr -data RELEASE-MANIFEST.sha256 -CAfile timestamp/sigstore-root.pem
```

Independently check the Sigstore root as described in [the timestamp record](timestamp/VERIFICATION.md). The signature and timestamp bind the release manifest. The ZIP and its checksum are separate transport files. The GitHub account is public. The manuscript contains no author name, and the recovery material is kept offline from this distribution.

## Reproduce the finite checks

The five Python checks use only the standard library. Including the independent PARI/GP programs gives seven runs. Supply the executable path if GP is outside the search path.

```sh
python -B run_checks.py
python -B run_checks.py --gp gp --output-dir ../new-transcripts
```

The runner compares complete transcripts against [the recorded outputs](observed/). It also compares the two implementations of each paired check. A full run ends with `FINITE_CHECKS_PASSED GP_INCLUDED`.

To rebuild the paper, create a separate directory named `../paper-build` and run the following command three times with a standard TeX Live installation.

```sh
pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode -output-directory=../paper-build paper/d6_unit_root.tex
```

Compilation may differ at the byte level between TeX installations. The distributed PDF is covered by the signed manifest. See [rights](RIGHTS.md).
