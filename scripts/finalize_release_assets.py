#!/usr/bin/env python3
"""Finalize public asset receipts after the reviewed figure and document build.

Does not approve source content or update source hashes. Run only after review;
the repository and scientific validators independently check the resulting files.
"""
import csv
import hashlib
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
EXCLUDED = {'audit/released_assets.csv', 'audit/results_release_validation.json',
            'audit/results_release_checks.csv', 'provenance/export_checksums.csv',
            'provenance/validation.json', 'provenance/publication.json'}


def main():
    receipt = ROOT / 'audit/released_assets.csv'
    with receipt.open() as handle:
        reader = csv.DictReader(handle)
        fields = reader.fieldnames
        records = {r['repository_file']: r for r in reader if (ROOT/r['repository_file']).is_file()}
    changed = subprocess.check_output(['git', 'diff', 'HEAD', '--name-only', '-z'], cwd=ROOT).split(b'\0')
    new = subprocess.check_output(['git', 'ls-files', '--others', '--exclude-standard', '-z'], cwd=ROOT).split(b'\0')
    current = {name for name,r in records.items() if r.get('edition') == '2026-12-23'}
    for name in sorted({n.decode() for n in changed + new if n} | current):
        path = ROOT / name
        if name in EXCLUDED or not path.is_file():
            continue
        r = records.get(name, {key: '' for key in fields})
        if not r['kind']:
            r.update(module=name.split('/')[0], repository_file=name,
                     kind='document' if path.suffix in {'.docx', '.pdf', '.md'} else 'public_support',
                     transformation='generated public documentation, code or aggregate evidence; reviewed release')
        r.update(bytes=path.stat().st_size, sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
                 edition='2026-12-23')
        records[name] = r
    with receipt.open('w') as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, lineterminator='\n')
        writer.writeheader()
        writer.writerows(records[k] for k in sorted(records))
    print(f'Asset receipts finalized: {len(records)} public files')


if __name__ == '__main__':
    main()
