# d = 6: anonymous review package, 6 December 2026

This package contains a candidate proof of all-layer `p^(5s)` convergence for the **full-length**, positive-sign half-parameter `6F5` sums, at every ordinary odd prime, including 3 and 5. It is an AI-assisted research draft for independent mathematical review, not a peer-reviewed or formally verified solution of the general Hodge-gap conjecture.

- [Main paper (PDF)](paper/d6_review.pdf) and [LaTeX source](paper/d6_review.tex).
- [Review map, corrections, and remaining gap](REVIEW.md).
- [Bundled foundation proof](foundation/all_layer_supercongruences.pdf) and [dependency note](foundation/README.md).
- [Reproduction and observed checks](VERIFICATION.md).
- [Anonymous authorship and timestamp protocol](AUTHORSHIP-PROTOCOL.md); [authority token verification](timestamp/VERIFICATION.md).

The quotient limit `f_p` is defined by the sums themselves. **Its equality with the unit root of `T^2-a_p T+p^5` is left unproved here.** The new residual criterion makes that remaining comparison precise: for `R_s=F_(s+1)-a_p F_s+p^5 F_(s-1)` and `m <= 5(s+1)`, divisibility of `R_s` by `p^m` is equivalent, under the arithmetic theorem, to `f_p` agreeing with the modular unit root to that precision. Finite tests are explicitly not a universal proof.

The release is additive. The previous all-layer `p^(2s)` package is preserved at repository commit `dc1b78b18355410773c74690500fa73abbd3a17a`. Its older timestamp does not cover this new work. Run this package's verifier from this directory; run the old root verifier on the old pinned commit, where its exact inventory is frozen.

## Verify and reproduce

Python 3 with `cryptography` is needed for the byte/signature verifier. Mathematical Python checks use only the standard library. PARI/GP provides the second implementation.

```sh
python verify_release.py
python -O verify_release.py
python run_checks.py --gp gp
openssl ts -verify -in timestamp/manifest.tsr -queryfile timestamp/manifest.tsq -CAfile timestamp/freetsa-root.pem -untrusted timestamp/freetsa-tsa.crt
openssl ts -verify -in timestamp/manifest.tsr -data RELEASE-MANIFEST.sha256 -CAfile timestamp/freetsa-root.pem -untrusted timestamp/freetsa-tsa.crt
```

No author name, affiliation, email, decryption key or signing seed is included in plaintext. The author declaration is encrypted and committed for later voluntary disclosure. The hosting account is visible: this is content anonymity, not account unlinkability. The timestamp commits to the precise release bytes, not mathematical correctness, novelty, or acceptance.
