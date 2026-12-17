"""Check archived source bytes, not the current working copies. No simulation dependencies."""
import hashlib
import json
from pathlib import Path


def verify(root):
    versions = root / 'provenance/source_versions'
    manifest = json.loads((versions / 'hashes.json').read_text(encoding='utf8'))
    records = sorted((root / 'results/experiments').glob('*/case.json'))
    if not records:
        raise ValueError('no experiment records found')
    expected = set()
    for record in records:
        hashes = json.loads(record.read_text(encoding='utf8')).get('source_hashes')
        if not isinstance(hashes, dict) or not hashes:
            raise ValueError(f'{record}: missing source_hashes')
        expected.update(hashes.items())
    listed = {(name, digest) for name, variants in manifest.items() for digest in variants}
    if expected != listed:
        raise ValueError(f'manifest coverage mismatch: missing {sorted(expected-listed)}, extra {sorted(listed-expected)}')
    missing = []
    for name, digest in sorted(expected):
        filename = manifest[name][digest]
        if filename is None:
            missing.append((name, digest))
            continue
        if filename != f'{Path(name).stem}.{digest[:8]}.py' or Path(filename).name != filename:
            raise ValueError(f'invalid archive filename for {name}:{digest}')
        if hashlib.sha256((versions / filename).read_bytes()).hexdigest() != digest:
            raise ValueError(f'archive checksum mismatch: {filename}')
    return missing


if __name__ == '__main__':
    unavailable = verify(Path(__file__).resolve().parent)
    for name, digest in unavailable:
        print(f'UNAVAILABLE {name} {digest}')
    raise SystemExit(1 if unavailable else 0)
