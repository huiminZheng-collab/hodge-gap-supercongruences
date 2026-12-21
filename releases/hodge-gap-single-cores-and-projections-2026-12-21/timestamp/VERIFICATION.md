# RFC 3161 evidence for single cores at five and integral projections

The request to [Sigstore TSA](https://timestamp.sigstore.dev/api/v1/timestamp) carried a SHA-256 imprint of the exact release manifest and a nonce. The signed token reports the following fields.

| Field | Value |
| --- | --- |
| Status | Granted |
| UTC | 2026-12-21 15:06:55 |
| Asia/Shanghai | 2026-12-21 23:06:55 |
| Stated accuracy | 1 second |
| Policy | `1.3.6.1.4.1.57264.2` |
| Serial | `0xEE665F8AED4B2618CA7A6A2F47B72EF53F3218EB` |
| Nonce | `0x0BD87461BA4B09E4` |
| Release manifest SHA-256 | `ec9e172d9711f6331b3426fc86d43ebca4168f081b3d6a3a0ebc095468dfac58` |
| RFC 3161 request SHA-256 | `92874d1a1c8c8654ff7b9755a9ac824b73dd309eb27953721efbf3271ac355cc` |
| RFC 3161 response SHA-256 | `cdf8238a40eee884d4cda2ea6e6fddf32f32cf00cb2efc8dbd785fc3285b6302` |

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
