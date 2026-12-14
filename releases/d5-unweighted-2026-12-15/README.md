# Alternating fifth powers and a twisted symmetric square

Anonymous research draft dated 15 December 2026. Independent review is invited.

[Paper (14 pages)](paper/d5_unweighted.pdf) · [TeX](paper/d5_unweighted.tex) · [Six-prime supplement](comparison.md) · [Audit notes](REVIEW.md) · [External timestamp](timestamp/VERIFICATION.md)

## What is proved in the draft

Let $S(m)$ denote the sum of $(-1)^k(\binom{2k}k/4^k)^5$ for $0\le k<m$. For odd $m$, let $F(m)$ stop at $(m-1)/2$. Write $W$ for either choice.

* Sections 2–3 construct an everywhere odd-prime unramified rank-three representation and identify its semisimplification over $\mathbb Q_2(\sqrt{-2})$ with the twist by $(2/\cdot)$ of a weight-three symmetric square. The input is a double cover of the open torus slice $\prod x_i=-1$. The comparison uses all three polynomial coefficients at each of six primes.
* Sections 4–6 identify the same polynomial on a digit transfer space. At ordinary primes the unit-root congruence for $W(mp^r)$ has exponent $2r$ for $p\nmid m$. Subtracting $\theta W(m)$ from $W(pm)$, with $\theta=(-2/p)p^2$, gives a sequence with exponent $4r+2$. Both bounds are sharp at $p=7,m=1$ in every layer.
* Section 7 treats nonordinary primes. When the modular coefficient vanishes, a two-step relation replaces the unit root. The nonordinary primes below 20000 are 31, 2111 and 14591. All three admit exact valuations at every level.

For the full sum with $m=1$ this gives the alternating fifth-power case of [Beukers–Delaygue, Conjecture 1.5](https://arxiv.org/pdf/1805.02467#page=3). In Conjecture 1.4 their displayed fifth-power formula fails as printed at 3 and 7. For the explicit normalized eigenform in the paper, the trace of the quadratic factor is $(-2/p)(|c_p|^2-2p^2)$. A separate discrepancy at $q^{25}$ is detailed on page 1.

## Reproduce

Run from this directory with Python 3.10 or later. The arithmetic checks use the standard library. The public signature verifier also requires the Python package `cryptography`. PARI/GP 2.15.5 was used for the independent forms check and the larger eta sieve. Supply its executable name or absolute path.

~~~sh
python -B verify_release.py
python -B run_checks.py --gp gp
~~~

The full run ends with `REPLAY_OK,6,12,54,55`. Omitting the GP option runs the six Python programs and ends with `REPLAY_OK,6,12,54,0`. The runner compares the outputs with [the saved logs](observed/) and checks common data. Output order or formatting of the modular-form orbits can depend on the GP version. See [the audit notes](REVIEW.md) for precisely which calculations are used. For the PDF, run pdfLaTeX three times on the TeX source with shell escape disabled and put all build products outside the release directory.

## Provenance and limits

[Authorship protocol](AUTHORSHIP-PROTOCOL.md) · [Rights](RIGHTS.md) · [Signed manifest](RELEASE-MANIFEST.sha256)

The release has an anonymous Ed25519 manifest signature, an encrypted authorship declaration, and an RFC 3161 timestamp on the manifest. Verification requires an independently trusted TSA root. The public repository and its history can identify the hosting account. The results have undergone AI-assisted adversarial checks and await independent mathematical review. No assertion of priority or of a general Hodge-gap theorem is made.
