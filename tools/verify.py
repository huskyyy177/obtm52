"""Verify every entry in the release SHA-256 manifest, in bounded memory."""
import hashlib
from pathlib import Path, PurePosixPath

ROOT = Path(__file__).resolve().parents[1]


def main():
    seen = set()
    failures = []
    for line in (ROOT / 'SHA256SUMS').read_text(encoding='ascii').splitlines():
        expected, name = line.split('  ', 1)
        rel = PurePosixPath(name)
        if len(expected) != 64 or rel.is_absolute() or '..' in rel.parts or name in seen:
            raise ValueError(f'malformed manifest record: {name}')
        seen.add(name)
        path = ROOT / rel
        if not path.is_file():
            failures.append(f'{name}: missing')
            continue
        with path.open('rb') as stream:
            if hashlib.file_digest(stream, 'sha256').hexdigest() != expected:
                failures.append(f'{name}: checksum mismatch')
    if not seen or failures:
        raise SystemExit('\n'.join(failures) or 'empty manifest')
    print(f'Verified {len(seen)} manifest entries.')


if __name__ == '__main__':
    main()
