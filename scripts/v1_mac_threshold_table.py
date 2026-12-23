"""Write explicit denominators for MAC, carrier, MAF, and call-rate thresholds."""

import argparse
import csv
from pathlib import Path


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--input', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    with args.input.open() as f:
        rows = list(csv.DictReader(f, delimiter='\t'))
    with args.output.open('x', newline='') as f:
        writer = csv.writer(f, delimiter='\t')
        writer.writerow(['subgenome', 'filter', 'sites_retained', 'denominator', 'fraction', 'denominator_definition'])
        for row in rows:
            all_sites = int(row['sites'])
            estimable = int(row['carrier_estimable'])
            for k in (1, 2, 3, 5, 10):
                count = int(row[f'mac_ge_{k}'])
                writer.writerow([row['subgenome'], f'MAC>={k}', count, all_sites, count / all_sites, 'all input SNP records'])
            for k in (2, 3, 5):
                count = int(row[f'carriers_ge_{k}'])
                writer.writerow([row['subgenome'], f'C>={k}', count, estimable, count / estimable, 'nonmissing non-tie SNP records'])
            for num, den in ((1, 1000), (1, 100), (5, 100)):
                count = int(row[f'maf_ge_{num}_{den}'])
                writer.writerow([row['subgenome'], f'MAF>={num / den}', count, all_sites, count / all_sites, 'all input SNP records'])
            for call in (80, 90, 95, 98):
                denominator = int(row[f'call_ge_{call}_sites'])
                for mac in (1, 2, 3, 5, 10):
                    count = int(row[f'call_ge_{call}_mac_ge_{mac}'])
                    writer.writerow([row['subgenome'], f'call>={call}% and MAC>={mac}', count,
                                     denominator, count / denominator if denominator else '',
                                     f'input SNP records with call rate >={call}%'])


if __name__ == '__main__':
    main()
