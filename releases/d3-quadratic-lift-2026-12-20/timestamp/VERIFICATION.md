# RFC 3161 evidence for the explicit quadratic correction

The request to [Sigstore TSA](https://timestamp.sigstore.dev/api/v1/timestamp) carried a SHA-256 imprint of the exact release manifest and a nonce. The signed token reports the following fields.

| Field | Value |
| --- | --- |
| Status | Granted |
| UTC | 2026-12-20 00:15:28 |
| Asia/Shanghai | 2026-12-20 08:15:28 |
| Stated accuracy | 1 second |
| Policy | `1.3.6.1.4.1.57264.2` |
| Serial | `0x33A2A5EAF8E304BC78A8523DD367EF1E7D089472` |
| Nonce | `0xBFE68FC9EA2284F4` |
| Release manifest SHA-256 | `e9d7d8864d2ceef45a69e21a1703d70d6f409833076a2c4c092d428a5429adcb` |
| RFC 3161 request SHA-256 | `405bc6c513faf9346bf36ea4dd8dacf42599acbf3ff63337cb65b1c8827ee702` |
| RFC 3161 response SHA-256 | `ae3ad6b89890dc9aa84bd4182c58f513598ee9f981c765a223e79b4a4a58d89e` |

## Verification

Run the commands from the release directory. Both OpenSSL checks returned `Verification: OK`. The first checks the original request including its nonce. The second hashes the manifest itself.

```sh
openssl ts -verify -in timestamp/manifest.tsr -queryfile timestamp/manifest.tsq -CAfile timestamp/sigstore-root.pem
openssl ts -verify -in timestamp/manifest.tsr -data RELEASE-MANIFEST.sha256 -CAfile timestamp/sigstore-root.pem
openssl ts -reply -in timestamp/manifest.tsr -text
openssl x509 -in timestamp/sigstore-root.pem -noout -sha256 -fingerprint
openssl x509 -in timestamp/sigstore-tsa.pem -noout -sha256 -fingerprint
```

The DER encodings of the two certificates matched the timestamp authority chain in the [Sigstore trusted root](https://github.com/sigstore/root-signing/blob/main/targets/trusted_root.json) fetched at verification (Git blob `effb0a19e6a0b3f69b3f0a2c72b5c2a02a0ddeea`). The SHA-256 fingerprints in hexadecimal are

- Root `2aca8fea5d3ce48b01cc77076293c280e6c23ffe44034757ee7833ca9f45d633`
- Signer `85f927bc07ab62cac3b44356c10efc81b2c6883fda7ab9e6d870d9d13acd05b7`

Trust in the TSA must be established independently. The evidence dates the release manifest and its committed content under that trust assumption. Questions of identity, priority, public availability and mathematical correctness require separate evidence. The timestamp sidecars, this explanation, the transport ZIP and the Git commit lie outside the timestamped manifest.
