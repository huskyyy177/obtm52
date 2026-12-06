"""Regenerate the pre-predecessor partition ledger from the supplied flag table."""
import gzip
import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from partition_cover import DIST
from residual_paths import CERT, WORK, reference_text_sha, sha
from run import binary


def main():
    manifest = json.loads(Path(__file__).with_name('checkpoint-members.json').read_text())
    coarse_meta = manifest['census-rows.zip']['build/coarse/distance.u8']
    flags_meta = manifest['census-flags.zip']['build/coarse/wave-rescue/combined.u8']
    with gzip.open(CERT, 'rt', encoding='ascii') as source:
        certificate = json.load(source)
    flags = WORK / 'combined.u8'
    if sha(DIST) != certificate['distance_table_sha256'] or sha(flags) != flags_meta['sha256']:
        raise ValueError('distance table or coverage flag digest differs')
    work = WORK.parent / 'reconstructed-ledger'
    work.mkdir(exist_ok=True, parents=True)
    coarse, rows, parts = (work / f for f in ('distance.u8', 'rows.txt', 'parts.txt'))
    with (work / 'coarse.log').open('w') as out:
        subprocess.run([binary('coarse_census'), DIST, coarse], stdout=out, check=True)
    if sha(coarse) != coarse_meta['sha256']:
        raise ValueError('regenerated coarse distances differ')
    result = subprocess.check_output([binary('remaining_rows'), DIST, flags, coarse, rows, parts], text=True)
    counts = [int(item) for item in result.split()]
    expected = [441326, 21163224, 946604, 2654588492, 680742604, 1973845888]
    if counts != expected or reference_text_sha(rows) != certificate['rows_sha256'] or reference_text_sha(parts) != certificate['parts_sha256']:
        raise ValueError('regenerated physical ledger differs')
    print(f'Confirmed {counts[0]:,} partition orbits, {counts[2]:,} rows before predecessor transport.')


if __name__ == '__main__':
    main()
