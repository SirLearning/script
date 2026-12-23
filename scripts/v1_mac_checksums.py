"""Hash small output and source files without scanning large VCF inputs."""

import argparse
import csv
import hashlib
from pathlib import Path


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--file', type=Path, action='append', default=[])
    parser.add_argument('--files', type=Path, nargs='*', default=[])
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    paths = [p.resolve(strict=True) for p in args.file + args.files]
    if not paths:
        raise ValueError('No files to hash')
    if len(paths) != len(set(paths)):
        raise ValueError('Duplicate file path')
    with args.output.open('x', newline='') as f:
        writer = csv.writer(f, delimiter='\t')
        writer.writerow(['path', 'bytes', 'sha256'])
        for path in paths:
            with path.open('rb') as source:
                digest = hashlib.file_digest(source, 'sha256').hexdigest()
            writer.writerow([path, path.stat().st_size, digest])


if __name__ == '__main__':
    main()
