# RFC 3161 evidence for the December 15 follow-up notes

The request to [Sigstore TSA](https://timestamp.sigstore.dev/api/v1/timestamp) carried a SHA-256 imprint of the exact release manifest and a nonce. The signed token reports the following fields.

| Field | Value |
| --- | --- |
| Status | Granted |
| UTC | 2026-12-14 16:48:06 |
| Asia/Shanghai | 2026-12-15 00:48:06 |
| Stated accuracy | 1 second |
| Policy | `1.3.6.1.4.1.57264.2` |
| Serial | `0x202230426C858F968D4BECCFC852D26C40E36C54` |
| Nonce | `0xBCC8B6557C561DEB` |
| Release manifest SHA-256 | `b7ec7d070f756597e1b9f6405f83aced97bc2e4616f6b62563564128cfede606` |
| RFC 3161 response SHA-256 | `a5523fefa8ce2a78f19c46ca639e7919653f71b34c1ddc3b5b9122ccf1d03a4f` |

## Verification

Run the commands from the release directory. Both OpenSSL checks returned `Verification: OK`. The first checks the original request including its nonce. The second hashes the manifest itself.

```sh
openssl ts -verify -in timestamp/manifest.tsr -queryfile timestamp/manifest.tsq -CAfile timestamp/sigstore-root.pem
openssl ts -verify -in timestamp/manifest.tsr -data RELEASE-MANIFEST.sha256 -CAfile timestamp/sigstore-root.pem
openssl ts -reply -in timestamp/manifest.tsr -text
openssl x509 -in timestamp/sigstore-root.pem -noout -sha256 -fingerprint
openssl x509 -in timestamp/sigstore-tsa.pem -noout -sha256 -fingerprint
```

The DER encodings of the two certificates matched the timestamp authority chain in the [Sigstore trusted root](https://github.com/sigstore/root-signing/blob/main/targets/trusted_root.json) fetched at verification. The SHA-256 fingerprints in hexadecimal are

- Root `2aca8fea5d3ce48b01cc77076293c280e6c23ffe44034757ee7833ca9f45d633`
- Signer `85f927bc07ab62cac3b44356c10efc81b2c6883fda7ab9e6d870d9d13acd05b7`

Trust in the TSA must be established independently. The evidence dates the release manifest and its committed content under that trust assumption. Questions of identity, priority, public availability and mathematical correctness require separate evidence. The timestamp sidecars, this explanation, the transport ZIP and the Git commit lie outside the timestamped manifest.
