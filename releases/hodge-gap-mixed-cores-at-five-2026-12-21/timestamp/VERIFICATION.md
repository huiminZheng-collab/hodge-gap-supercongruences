# RFC 3161 evidence for mixed cores at five and the affine basis lemma

The request to [Sigstore TSA](https://timestamp.sigstore.dev/api/v1/timestamp) carried a SHA-256 imprint of the exact release manifest and a nonce. The signed token reports the following fields.

| Field | Value |
| --- | --- |
| Status | Granted |
| UTC | 2026-12-21 13:57:07 |
| Asia/Shanghai | 2026-12-21 21:57:07 |
| Stated accuracy | 1 second |
| Policy | `1.3.6.1.4.1.57264.2` |
| Serial | `0xFEFA512238C214DA67047ADA9F8A16304D50CD6F` |
| Nonce | `0x1AA741C48DDB3BDD` |
| Release manifest SHA-256 | `e97d3b5ef67d1409ca7e0e28d25c846ad693ee8c102eb732593e80536cf9d151` |
| RFC 3161 request SHA-256 | `817e9ca77c49aaf2d3dbde47614e2ba5e1d151d6db37804bd76593e0552774af` |
| RFC 3161 response SHA-256 | `32604a2e7190376428e0e95ea32fbd96e2c458a1a3b6c489b5d9bc850c760efc` |

## Verification

Run the commands from the release directory. Both OpenSSL checks returned `Verification: OK`. The first checks the original request including its nonce. The second hashes the manifest itself.

```sh
openssl ts -verify -in timestamp/manifest.tsr -queryfile timestamp/manifest.tsq -CAfile timestamp/sigstore-root.pem
openssl ts -verify -in timestamp/manifest.tsr -data RELEASE-MANIFEST.sha256 -CAfile timestamp/sigstore-root.pem
openssl ts -reply -in timestamp/manifest.tsr -text
openssl x509 -in timestamp/sigstore-root.pem -noout -sha256 -fingerprint
openssl x509 -in timestamp/sigstore-tsa.pem -noout -sha256 -fingerprint
```

The DER encodings of the two certificates matched the timestamp authority chain in the [Sigstore trusted root](https://github.com/sigstore/root-signing/blob/main/targets/trusted_root.json) pinned for verification (Git blob `effb0a19e6a0b3f69b3f0a2c72b5c2a02a0ddeea`). The SHA-256 fingerprints in hexadecimal are

- Root `2aca8fea5d3ce48b01cc77076293c280e6c23ffe44034757ee7833ca9f45d633`
- Signer `85f927bc07ab62cac3b44356c10efc81b2c6883fda7ab9e6d870d9d13acd05b7`

Trust in the TSA must be established independently. The evidence dates the release manifest and its committed content under that trust assumption. Questions of identity, priority, public availability and mathematical correctness require separate evidence. The timestamp sidecars, this explanation, the transport ZIP and the Git commit lie outside the timestamped manifest.
