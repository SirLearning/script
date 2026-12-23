"""Join a v1 panel to the existing germplasm annotation without imputing labels."""

import argparse
import csv
import json
from collections import Counter


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--psam', required=True)
    parser.add_argument('--annotation', required=True)
    parser.add_argument('--output', required=True)
    args = parser.parse_args()
    with open(args.annotation) as f:
        entries = json.load(f)['germplasms']
    by_id = {r['merged_taxon']: r for r in entries}
    if len(by_id) != len(entries):
        raise ValueError('Duplicate annotation IDs')
    with open(args.psam) as f:
        samples = [r['#IID'] for r in csv.DictReader(f, delimiter='\t')]
    fields = ['sample', 'annotation_found', 'population', 'ploidy_classified',
              'evolution_classified', 'biological_status', 'species',
              'canonical_group_key', 'bam_count', 'wap_member']
    tally = Counter()
    with open(args.output, 'x', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=fields, delimiter='\t')
        writer.writeheader()
        for sample in samples:
            entry = by_id.get(sample, {})
            germplasm = entry.get('germplasm') or {}
            attributes = {x['attribute_name']: x.get('value', '')
                          for x in germplasm.get('attribute_values', [])}
            record = {'sample': sample, 'annotation_found': bool(entry),
                      'population': entry.get('population', ''),
                      'ploidy_classified': attributes.get('ploidy_classified', ''),
                      'evolution_classified': attributes.get('evolution_classified', ''),
                      'biological_status': (germplasm.get('biological_status') or {}).get('name', ''),
                      'species': (germplasm.get('taxonomy') or {}).get('species', ''),
                      'canonical_group_key': germplasm.get('canonical_group_key', ''),
                      'bam_count': entry.get('bam_count', ''), 'wap_member': entry.get('wap_member', '')}
            writer.writerow(record)
            for key in ('annotation_found', 'ploidy_classified', 'biological_status', 'species'):
                tally[key, str(record[key])] += 1
    for (key, value), n in sorted(tally.items()):
        print(key, repr(value), n, sep='\t')


if __name__ == '__main__':
    main()
