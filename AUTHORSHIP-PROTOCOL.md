# Anonymous release and later unblinding

This protocol fixes bytes and an author declaration without publishing the declaration now. It does not establish independent authorship, correctness, novelty, or acceptance.

1. `PAYLOAD-MANIFEST.sha256` hashes the anonymous papers, sources, verification tools and observed output in sorted path order.
2. A private declaration contains the user-supplied author attribution, the payload-manifest SHA-256, and a cryptographically random 256-bit nonce. It is canonical UTF-8 JSON followed by ASCII spaces to exactly 4096 bytes. The nonce prevents practical guessing of the declaration from a short list of names. `provenance/AUTHORSHIP-COMMITMENT.json` publishes its SHA-256.
3. The declaration is encrypted using AES-256-GCM under a random 256-bit key, with a fresh 96-bit encryption nonce. The exact additional authenticated data is `hodge-gap-authorship-v1:` followed by the lowercase payload-manifest SHA-256 in ASCII. `provenance/AUTHORSHIP-SEALED.json` stores the ciphertext and GCM nonce in Base64. The GCM authentication tag is appended to the ciphertext by the cryptography library.
4. `RELEASE-MANIFEST.sha256` hashes all public payload and provenance files other than itself and the explicitly separate signature/timestamp sidecars. An anonymous per-release Ed25519 key signs these exact manifest bytes. Its public key has no name or email and is not an identity credential. Its SHA-256 fingerprint is recorded in `provenance/SIGNATURE.json`.
5. An RFC 3161 query commits to SHA-256 of the exact release manifest. `timestamp/VERIFICATION.md` records the service, returned time and serial, explicit trust root, and OpenSSL query/data verification. Signature, query and timestamp files are not folded back into the signed manifest.

## What is private

The AES decryption key and Ed25519 signing seed are held in a local Windows DPAPI-protected recovery file, separate from the public package. DPAPI normally requires the original Windows account and machine. The private recovery utility supports exporting a password-encrypted portable backup; that operation asks locally for a password and never uploads it. A copy of the DPAPI file alone is not a portable backup.

## Later revelation

At the author's explicit direction, the local recovery utility decrypts the sealed declaration into an exact 4096-byte file. The verifier checks the declaration hash, its payload-manifest binding, and the manifest signature before the declaration is published. Independent readers can then run:

```sh
python verify_release.py --revealed-claim REVEALED-CLAIM.json
```

Place the revealed file outside the frozen release directory. Its trailing spaces are significant to the commitment, so do not reformat it. Verification prints only a success/failure result, not the identity. A matching opening demonstrates consistency with a previously committed preimage. The timestamp dates that commitment under the stated TSA trust assumption; it is not a legal authorship certificate. GitHub commit dates are not used as independent timestamp evidence.

## Timestamp checks

```sh
openssl ts -verify -in timestamp/manifest.tsr -queryfile timestamp/manifest.tsq -CAfile timestamp/freetsa-root.pem -untrusted timestamp/freetsa-tsa.crt
openssl ts -verify -in timestamp/manifest.tsr -data RELEASE-MANIFEST.sha256 -CAfile timestamp/freetsa-root.pem -untrusted timestamp/freetsa-tsa.crt
openssl ts -reply -in timestamp/manifest.tsr -text
```

The FreeTSA root is an explicit service trust choice, not a claim of universal or legal notarization. The hosting account remains visible. Neither cryptography nor content redaction makes this repository author-unlinkable.
