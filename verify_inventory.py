"""Verify all distributed files against the release inventory."""
# Author: Narayanan Puthillathu
import csv
import hashlib
from pathlib import Path

def digest(path):
    value = hashlib.sha256()
    with path.open('rb') as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b''):
            value.update(chunk)
    return value.hexdigest()

def verify():
    root = Path(__file__).resolve().parent
    seen = set()
    with (root / 'FILES.csv').open(encoding='utf-8', newline='') as stream:
        for row in csv.DictReader(stream):
            file = root / row['path']
            if not file.resolve().is_relative_to(root) or file in seen:
                raise ValueError('Invalid inventory path')
            if file.stat().st_size != int(row['bytes']) or digest(file) != row['sha256']:
                raise ValueError('File differs from inventory ' + row['path'])
            seen.add(file)
    if not seen:
        raise ValueError('Empty inventory')
    print('Verified', len(seen), 'files')

if __name__ == '__main__':
    verify()
