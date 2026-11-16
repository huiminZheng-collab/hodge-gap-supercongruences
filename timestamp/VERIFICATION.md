# RFC 3161 verification

Service: https://freetsa.org/tsr . Only the manifest digest, a random request nonce and certificate-request flag were sent, not the paper or private identity.

OpenSSL verified the CMS timestamp signature and chain, once against the saved query (including its nonce and message imprint), and independently against the exact release-manifest bytes. Both results were `Verification: OK`. The trust anchor is the included FreeTSA self-issued root downloaded over HTTPS from the service. This is an explicit service trust assumption, not universal or legal notarization.

The token establishes that the TSA processed this commitment by the recorded time under that assumption. It does not establish authorship, correctness, novelty, acceptance, or the exact first public availability. The anonymous author-key signature is separate from the TSA's CMS signature.

Manifest SHA-256: `0841b348619eba38a0c184726a8d2684a2d094f04102c966b3e01a49fb34074d`.

Certificate fingerprints and validity:

```text
freetsa-root.pem
sha256 Fingerprint=A6:37:9E:7C:EC:C0:5F:AA:3C:BF:07:60:13:D7:45:E3:27:BB:BA:A3:8C:0B:9A:F2:24:69:D4:70:1D:18:AA:BC
notBefore=Mar 13 01:52:13 2016 GMT
notAfter=Mar  7 01:52:13 2041 GMT
freetsa-tsa.crt
sha256 Fingerprint=32:E8:41:A9:5C:C1:16:41:01:FF:DE:41:29:8E:F2:FC:75:C1:C4:37:2E:F0:95:E8:8A:6B:BD:47:DF:B1:91:FC
notBefore=Feb 15 19:44:22 2026 GMT
notAfter=Feb  2 19:44:22 2040 GMT
```

Verified authority response:

```text
Status info:
Status: Granted.
Status description: unspecified
Failure info: unspecified

TST info:
Version: 1
Policy OID: tsa_policy1
Hash Algorithm: sha256
Message data:
    0000 - 08 41 b3 48 61 9e ba 38-a0 c1 84 72 6a 8d 26 84   .A.Ha..8...rj.&.
    0010 - a2 d0 94 f0 41 02 c9 66-b3 e0 1a 49 fb 34 07 4d   ....A..f...I.4.M
Serial number: 0x0A0BBF18
Time stamp: Nov 16 00:43:07 2026 GMT
Accuracy: unspecified
Ordering: yes
Nonce: 0x1151984C42F40F1D
TSA: DirName:/O=Free TSA/OU=TSA/description=This certificate digitally signs documents and time stamp requests made using the freetsa.org online services/CN=www.freetsa.org/emailAddress=busilezas@mailbox.org/L=Wuerzburg/C=DE/ST=Bayern
Extensions:
```

Verify with the commands in `AUTHORSHIP-PROTOCOL.md`. The signed release manifest deliberately excludes the signature and timestamp sidecars to avoid circular hashing.
