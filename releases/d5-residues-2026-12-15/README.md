# Nonordinary primes and an exact boundary law

Anonymous supplement of 15 December 2026 · [PDF](paper/d5_residues.pdf) · [TeX](paper/d5_residues.tex) · [Audit notes](REVIEW.md) · [Timestamp](timestamp/VERIFICATION.md)

This supplement builds on [Alternating fifth powers and a twisted symmetric square](../d5-unweighted-2026-12-15/paper/d5_unweighted.pdf). The main paper remains frozen separately. Its PDF SHA-256 is 8b3342c2337171ea894849314dc4e8e585287e44c9ea2db8b202884d4690e9a2. Place the two version directories next to each other to use the relative link offline.

## What changed

* Four eta-quotient congruences modulo 4 and one refinement modulo 32 restrict the nonordinary primes. A zero modular coefficient requires $p\equiv31\bmod32$. A nonzero nonordinary coefficient must equal $2p$, with $p\equiv1\bmod16$ and $p=x^2+64z^2$. These are necessary conditions. The existence of the second branch remains open here.
* The exhaustive range is now $p<200000$. The five nonordinary primes in this range are 31, 2111, 14591, 44159 and 160319. The two additional examples 202751 and 2648351 are checked individually. All seven give exact two-step valuations at every level for both truncations and all allowed multipliers.
* At 13 the four-term error is governed by a single 13-adic root for both truncations. The proof identifies the first eight digits and works for every multiplier. The final section separately studies the consequences of a hypothetical prime with coefficient $2p$.

## Checks

Run from the version directory. Python 3.10 or later is recommended. Python calculations need only the standard library. The manifest verifier uses the Python cryptography package. The full sieve uses PARI/GP, tested with 2.15.5.

~~~sh
python -B verify_release.py
python -B run_checks.py --gp gp --large
~~~

The full run ends with `RESIDUES_REPLAY_OK,4,5`. The last number counts zeros in the exhaustive range. The two larger primes have a separate success marker. Omitting `--large` skips their slower streaming calculation. Omitting `--gp gp` skips the independent sieve over all 17983 odd primes below 200000. All checks compare with the [recorded output](observed/). Build the paper with three runs of pdfLaTeX with shell escape disabled, directing outputs outside the frozen directory.

[Authorship protocol](AUTHORSHIP-PROTOCOL.md) · [Rights](RIGHTS.md) · [Signed manifest](RELEASE-MANIFEST.sha256)

An anonymous Ed25519 signature covers the release manifest, which binds the encrypted author declaration. An external RFC 3161 token dates the manifest. Hosting and repository history may identify the account. This AI-assisted research draft awaits independent review.
