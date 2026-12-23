"""Record final-VCF file and index metadata without writing to that tree."""

import argparse
import json
from pathlib import Path


def entry(path):
    if not path.exists():
        return {'path': str(path), 'exists': False}
    stat = path.stat()
    link = path.lstat()
    return {'path': str(path), 'exists': True, 'resolved': str(path.resolve()), 'is_symlink': path.is_symlink(),
            'device': stat.st_dev, 'inode': stat.st_ino, 'size': stat.st_size,
            'mtime_ns': stat.st_mtime_ns, 'ctime_ns': stat.st_ctime_ns,
            'link_inode': link.st_ino, 'link_mtime_ns': link.st_mtime_ns}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--directory', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    directory = args.directory.resolve(strict=True)
    if directory != Path('/data/home/tusr1/01projects/vmap4/04runScreens/final/VCF').resolve():
        raise ValueError('Unexpected VCF root')
    files = sorted(directory.glob('chr*.vcf.gz'))
    data = {'directory': str(directory), 'files': [
        {'vcf': entry(path), 'tbi': entry(Path(str(path) + '.tbi')),
         'csi': entry(Path(str(path) + '.csi'))} for path in files]}
    if args.output.resolve().is_relative_to(directory):
        raise ValueError('Output may not be written in VCF tree')
    with args.output.open('x') as f:
        json.dump(data, f, indent=2)
        f.write('\n')


if __name__ == '__main__':
    main()
