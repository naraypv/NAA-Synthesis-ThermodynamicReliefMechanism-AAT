"""Assemble the expanded datasets for the analysis programs."""
# Author: Narayanan Puthillathu
import argparse
import shutil
from pathlib import Path

def assemble(destination):
    datasets = Path(__file__).resolve().parent / 'archives'
    if destination.resolve().is_relative_to(datasets):
        raise ValueError('Choose an output directory outside the source datasets.')
    destination.mkdir(parents=True, exist_ok=False)
    for group in sorted(datasets.iterdir()):
        for p in sorted(group.rglob('*')):
            if not p.is_file():
                continue
            out = destination / p.relative_to(group)
            if p.match('part-*.jsonl'):
                out = out.parent.with_suffix('.jsonl')
                if p.name != 'part-0001.jsonl':
                    continue
                out.parent.mkdir(parents=True, exist_ok=True)
                with out.open('xb') as stream:
                    for chunk in sorted(p.parent.glob('part-*.jsonl')):
                        with chunk.open('rb') as source:
                            shutil.copyfileobj(source, stream, 1024 * 1024)
            else:
                out.parent.mkdir(parents=True, exist_ok=True)
                if out.exists():
                    if p.read_bytes() != out.read_bytes():
                        raise ValueError('Conflicting dataset entry ' + str(out))
                else:
                    shutil.copyfile(p, out)
        print('Assembled', group.name)

if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--destination', type=Path, default=Path('native_data'))
    assemble(parser.parse_args().destination)
