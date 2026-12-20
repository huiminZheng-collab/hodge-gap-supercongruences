# RFC 3161 evidence for second-digit constraints and integral projection at one

The request to [Sigstore TSA](https://timestamp.sigstore.dev/api/v1/timestamp) carried a SHA-256 imprint of the exact release manifest and a nonce. The signed token reports the following fields.

| Field | Value |
| --- | --- |
| Status | Granted |
| UTC | 2026-12-20 14:05:39 |
| Asia/Shanghai | 2026-12-20 22:05:39 |
| Stated accuracy | 1 second |
| Policy | `1.3.6.1.4.1.57264.2` |
| Serial | `0x1BAEB4C3F58874CE83520CBA26374FA1ADAF54F7` |
| Nonce | `0x6D9A5A2A14B818A8` |
| Release manifest SHA-256 | `d7042a8f16b8daf9e66c0bd4bd0a44b750adc5910c3c229810105ecc819f4490` |
| RFC 3161 request SHA-256 | `6411ff16d02e52e08528c945a9ee5830478d543156f8f6091d770805fda832b4` |
| RFC 3161 response SHA-256 | `5ffe55ce677454976a2ad000e9f8667ed20dbcebefce8da2d086e08b9bf95579` |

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
