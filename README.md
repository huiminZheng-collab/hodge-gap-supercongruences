# All-layer supercongruences at z = ±1

Content-anonymous research draft, version 2, 16 November 2026.

[Read the paper](paper/all_layer_supercongruences.pdf) · [LaTeX source](paper/all_layer_supercongruences.tex) · [Supplementary notes](paper/supplementary_notes.pdf) · [Verification record](VERIFICATION.md)

The manuscript gives a proof of the half-parameter Beukers--Delaygue all-layer conjecture under the ordinary hypothesis. For an integer d ≥ 2, an odd prime p, and a sign ε, put

$$F_{p^s}^{(d)}(\varepsilon)=\sum_{k=0}^{p^s-1}\left(\binom{2k}{k}/4^k\right)^d\varepsilon^k.$$

When $F_p^{(d)}(\varepsilon)$ is a p-adic unit, the claimed theorem is

$$F_{p^s}^{(d)}(\varepsilon)\equiv f_p^{(d)}(\varepsilon)F_{p^{s-1}}^{(d)}(\varepsilon)\pmod{p^{2s}}\quad(s\ge1).$$

The proof uses integral local block series, two shifted reflection identities, and exact telescoping of the carry-tail weights. The main proof is in Sections 2--4. The supplementary notes are auxiliary and are not proof dependencies.

## Status and scope

This is an unrefereed preprint for independent scrutiny. Internal reviews and finite exact computations do not constitute external peer review. This GitHub release is not an arXiv or journal submission, acceptance, or proof of novelty. The result concerns the specified half-parameter family; no solution of the general motivic Hodge-gap conjecture or general identification of a distinguished motivic unit root is claimed.

Large language models, including Codex and collaborating agents, assisted with exploration, proof development, programming, drafting, and internal review. The paper contains a disclosure of this assistance.

## Reproduce the checks

Python 3.10 or later and PARI/GP 2.15 or later are sufficient for the mathematical checks. The signature check additionally uses Python's `cryptography` package. From this directory:

```sh
python verify_release.py
python run_checks.py
gp -q -f work/brainstorm_20261116_d2.gp
gp -q -f work/pari-gp/independent_audit_full_layer.gp
```

The Python checks deliberately reject optimized (`-O`/`-OO`) execution because their mathematical assertions must remain enabled. GP output must contain no `***` error; an exit code alone is insufficient. Exact observed output is in `checks/` and is summarized in [VERIFICATION.md](VERIFICATION.md).

To rebuild the PDFs without replacing the frozen release bytes, create a `build` directory and run `pdflatex -output-directory=build paper/all_layer_supercongruences.tex` twice, and likewise for `paper/supplementary_notes.tex`. Byte-for-byte deterministic PDF rebuilding is not asserted.

## Anonymous commitment and later unblinding

[AUTHORSHIP-PROTOCOL.md](AUTHORSHIP-PROTOCOL.md) specifies the salted author commitment, AES-256-GCM sealed declaration, detached anonymous-key signature, and RFC 3161 timestamp verification. The encrypted declaration and commitment are public; the decryption key, identity, and recovery material are not.

This is **content anonymity**, not author-unlinkable hosting: the GitHub account and Git history are visible. A matching future revelation establishes consistency with the committed declaration, not independent proof of legal authorship or correctness. Only the exact release manifest's digest is sent to the timestamp authority. The timestamp sidecar records the authority's time and verification result.

`PAYLOAD-MANIFEST.sha256` fixes the paper and reproducibility payload. `RELEASE-MANIFEST.sha256` additionally fixes the commitment, sealed declaration, and anonymous public key. Signature and timestamp sidecars are outside that manifest to avoid circular hashing. Future revisions must be additive versions rather than changes to these frozen bytes.

See [RIGHTS.md](RIGHTS.md) for the rights status.
