"""Restore the published numeric inputs for census and upstream verification."""
import argparse
import hashlib
import json
import shutil
import tempfile
from pathlib import Path, PurePosixPath
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parents[1]
MEMBERS = Path(__file__).with_name('checkpoint-members.json')


def digest(path):
    with path.open('rb') as source:
        return hashlib.file_digest(source, 'sha256').hexdigest()


def restore(name, members):
    archive = ROOT / 'assets' / name
    with ZipFile(archive) as package:
        if sorted(package.namelist()) != sorted(members):
            raise ValueError(f'{name}: member inventory mismatch')
        for member, record in members.items():
            rel = PurePosixPath(member)
            if rel.is_absolute() or rel.parts[0] != 'build' or '..' in rel.parts:
                raise ValueError(f'invalid member path: {rel}')
            target = (ROOT / rel).resolve()
            if not target.is_relative_to((ROOT/'build').resolve()):
                raise ValueError(f'member outside build: {rel}')
            if package.getinfo(member).file_size != record['bytes']:
                raise ValueError(f'{member}: unexpected size')
            if target.is_file() and target.stat().st_size == record['bytes'] and digest(target) == record['sha256']:
                continue
            target.parent.mkdir(parents=True, exist_ok=True)
            with tempfile.NamedTemporaryFile(dir=target.parent, delete=False) as tmp:
                part = Path(tmp.name)
            try:
                with package.open(member) as source, part.open('wb') as out:
                    shutil.copyfileobj(source, out, 4 << 20)
                if digest(part) != record['sha256']:
                    raise ValueError(f'{member}: digest mismatch')
                part.replace(target)
            finally:
                part.unlink(missing_ok=True)
        print(f'{name}: verified {len(members)} members', flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('scope', choices=('census', 'upstream', 'all'), nargs='?', default='census')
    args = parser.parse_args()
    for name, members in json.loads(MEMBERS.read_text(encoding='ascii')).items():
        if args.scope == 'all' or (name == 'upstream-inputs.zip') == (args.scope == 'upstream'):
            restore(name, members)
