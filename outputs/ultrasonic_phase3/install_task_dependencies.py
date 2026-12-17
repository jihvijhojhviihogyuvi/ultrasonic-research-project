"""Install the verified auxiliary wheels for the recorded Windows runtime."""
import argparse
import hashlib
import hmac
import io
import json
from pathlib import Path, PurePosixPath, PureWindowsPath
import urllib.request
import zipfile


def install(record, destination, timeout=30):
    url = f"https://pypi.org/pypi/{record['name']}/{record['version']}/json"
    with urllib.request.urlopen(url, timeout=timeout) as response:
        meta = json.load(response)
    wheel = next(w for w in meta['urls'] if w['filename'] == record['wheel'])
    with urllib.request.urlopen(wheel['url'], timeout=timeout) as response:
        data = response.read()
    if not hmac.compare_digest(hashlib.sha256(data).hexdigest(), record['sha256']):
        raise ValueError(f"digest mismatch: {record['wheel']}")
    root = destination.resolve()
    with zipfile.ZipFile(io.BytesIO(data)) as archive:
        for entry in archive.infolist():
            rel = PurePosixPath(entry.filename)
            if rel.is_absolute() or PureWindowsPath(entry.filename).drive or '\\' in entry.filename or '..' in rel.parts:
                raise ValueError('unsafe wheel entry')
            parts = rel.parts
            if parts and parts[0].endswith('.data'):
                if len(parts) <= 2 or parts[1] not in ('purelib', 'platlib'):
                    continue
                parts = parts[2:]
            target = root.joinpath(*parts).resolve()
            if not target.is_relative_to(root):
                raise ValueError('unsafe wheel destination')
            if entry.is_dir():
                target.mkdir(parents=True, exist_ok=True)
            else:
                target.parent.mkdir(parents=True, exist_ok=True)
                target.write_bytes(archive.read(entry))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('destination', type=Path)
    args = parser.parse_args()
    for row in json.loads(Path(__file__).with_name('dependency_wheels.json').read_text()):
        install(row, args.destination)
        print('Installed', row['name'], row['version'], flush=True)


if __name__ == '__main__':
    main()
