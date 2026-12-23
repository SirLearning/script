"""Record read-only final VCF identity and compare the scan3 path."""

import argparse
import json
import os
from pathlib import Path


def describe(path):
    resolved = path.resolve(strict=True)
    stat = resolved.stat()
    return {'requested': str(path), 'resolved': str(resolved), 'device': stat.st_dev,
            'inode': stat.st_ino, 'size': stat.st_size, 'mtime_ns': stat.st_mtime_ns,
            'ctime_ns': stat.st_ctime_ns, 'links': stat.st_nlink}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--final', type=Path, required=True)
    parser.add_argument('--scan3', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    data = {'final_vcf': describe(args.final), 'scan3_vcf': describe(args.scan3),
            'final_index': describe(Path(str(args.final) + '.tbi')),
            'scan3_index': describe(Path(str(args.scan3) + '.tbi'))}
    data['same_vcf_inode'] = os.path.samefile(args.final, args.scan3)
    data['same_index_inode'] = os.path.samefile(str(args.final) + '.tbi', str(args.scan3) + '.tbi')
    if not data['same_vcf_inode'] or not data['same_index_inode']:
        raise ValueError('Final and scan3 VCF or index are different files')
    with args.output.open('x') as out:
        json.dump(data, out, indent=2)
        out.write('\n')


if __name__ == '__main__':
    main()
