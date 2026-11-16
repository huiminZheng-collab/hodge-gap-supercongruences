"""Verify release bytes, anonymous signature, and an optional later opening."""
import argparse
import base64
import hashlib
import json
from pathlib import Path, PurePosixPath

ROOT = Path(__file__).resolve().parent
SIDECARS = {
    'RELEASE-MANIFEST.sha256', 'provenance/SIGNATURE.json',
    'timestamp/manifest.tsq', 'timestamp/manifest.tsr',
    'timestamp/freetsa-root.pem', 'timestamp/freetsa-tsa.crt',
    'timestamp/VERIFICATION.md',
}

def digest(data):
    return hashlib.sha256(data).hexdigest()

def verify_manifest(name):
    listed = set()
    for line in (ROOT / name).read_text(encoding='ascii').splitlines():
        expected, relative = line.split('  ', 1)
        path = PurePosixPath(relative)
        if path.is_absolute() or '..' in path.parts or '\\' in relative or relative in listed:
            raise ValueError('Invalid/duplicate manifest path')
        target = ROOT / relative
        if target.is_symlink() or not target.is_file() or digest(target.read_bytes()) != expected:
            raise ValueError('Missing or modified payload: ' + relative)
        listed.add(relative)
    return listed

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--revealed-claim', type=Path)
    args = parser.parse_args()
    listed = verify_manifest('RELEASE-MANIFEST.sha256')
    payload = verify_manifest('PAYLOAD-MANIFEST.sha256')
    if not payload.issubset(listed):
        raise ValueError('Payload manifest is not covered by release manifest')
    present = {p.relative_to(ROOT).as_posix() for p in ROOT.rglob('*')
               if p.is_file() and not set(p.relative_to(ROOT).parts).intersection({'.git', 'build', '__pycache__'})}
    extras = present - listed - SIDECARS
    if extras:
        raise ValueError('Unexpected files: ' + ', '.join(sorted(extras)))
    from cryptography.hazmat.primitives import serialization
    key_bytes = (ROOT / 'provenance/ANONYMOUS-KEY.pem').read_bytes()
    info = json.loads((ROOT / 'provenance/SIGNATURE.json').read_text(encoding='utf-8'))
    if info['algorithm'] != 'Ed25519' or info['public_key_sha256'] != digest(key_bytes):
        raise ValueError('Signature key mismatch')
    if info['manifest_sha256'] != digest((ROOT / 'RELEASE-MANIFEST.sha256').read_bytes()):
        raise ValueError('Signature manifest identifier mismatch')
    serialization.load_pem_public_key(key_bytes).verify(
        base64.b64decode(info['signature_base64'], validate=True),
        (ROOT / 'RELEASE-MANIFEST.sha256').read_bytes())
    commitment = json.loads((ROOT / 'provenance/AUTHORSHIP-COMMITMENT.json').read_text(encoding='utf-8'))
    payload_hash = digest((ROOT / 'PAYLOAD-MANIFEST.sha256').read_bytes())
    if commitment['payload_manifest_sha256'] != payload_hash:
        raise ValueError('Author commitment payload mismatch')
    if commitment['sealed_sha256'] != digest((ROOT / 'provenance/AUTHORSHIP-SEALED.json').read_bytes()):
        raise ValueError('Sealed declaration mismatch')
    if args.revealed_claim:
        raw = args.revealed_claim.read_bytes()
        if len(raw) != 4096 or digest(raw) != commitment['claim_sha256']:
            raise ValueError('Opening does not match the committed bytes')
        claim = json.loads(raw)
        if claim['payload_manifest_sha256'] != payload_hash or len(bytes.fromhex(claim['nonce_hex'])) != 32:
            raise ValueError('Opening payload/nonce mismatch')
        print('AUTHORSHIP_OPENING_VERIFIED')
    print(f'RELEASE_FILES_VERIFIED={len(listed)} PAYLOAD_FILES_VERIFIED={len(payload)} SIGNATURE=OK')
    print('RELEASE_MANIFEST_SHA256=' + digest((ROOT / 'RELEASE-MANIFEST.sha256').read_bytes()))
    print('RFC3161 verification is separate; use the commands in AUTHORSHIP-PROTOCOL.md.')

if __name__ == '__main__':
    main()
