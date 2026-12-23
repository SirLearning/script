#!/usr/bin/env python3
import gzip
import hashlib
import tempfile
import unittest
from pathlib import Path

from ril_freeze import RUN
from cp45_export import (
    BGZF_EOF,
    audit_bed_vcf,
    audit_vcf,
    check_gt,
    ensure_fresh,
    paired_command_templates,
    render_command,
    same_stat,
    snapshot,
    validate_roster,
    write_reordered_vcf,
)

TEST_ROOT = RUN / 'inputs/cp45_guard_tests_r66b'
IDS = [f'i{x}' for x in range(45)]
SOURCE_ORDER = IDS[1:] + IDS[:1]
SPECIAL_GT = {'i0': '0/0', 'i1': '0/1', 'i2': '1/0', 'i3': '1/1', 'i4': './.'}
MARKERS = [('chr2A', 10, 'rs1', 'A', 'G'), ('chr2A', 20, 'rs2', 'A', 'G')]
BIM_ROWS = [('chr2A', 'rs1', 10, 'A', 'G'), ('chr2A', 'rs2', 20, 'G', 'A')]
BED_CODE = {
    'A1=REF': {'0/0': 0, '0/1': 2, '1/0': 2, '1/1': 3, './.': 1},
    'A1=ALT': {'0/0': 3, '0/1': 2, '1/0': 2, '1/1': 0, './.': 1},
}


def gt_for(sample):
    return SPECIAL_GT.get(sample, '0/0')


def write_psam(path, order):
    with path.open('w') as handle:
        handle.write('#IID\tSEX\n')
        for sample in order:
            handle.write(f'{sample}\tNA\n')


def write_pvar(path, markers):
    with path.open('w') as handle:
        handle.write('##fileformat=VCFv4.3\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n')
        for chrom, pos, marker_id, ref, alt in markers:
            handle.write('\t'.join([chrom, str(pos), marker_id, ref, alt, '.', 'PASS', '.']) + '\n')


def write_vcf(path, order, overrides=None):
    overrides = overrides or {}
    with gzip.open(path, 'wt') as handle:
        handle.write('##fileformat=VCFv4.3\n')
        handle.write('#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t' + '\t'.join(order) + '\n')
        for index, (chrom, pos, marker_id, ref, alt) in enumerate(MARKERS):
            gts = [overrides.get((index, sample), gt_for(sample)) for sample in order]
            handle.write('\t'.join([chrom, str(pos), marker_id, ref, alt, '.', 'PASS', '.', 'GT'] + gts) + '\n')


def write_bed_prefix(prefix, fam_order, bim_rows=None, bed_codes=None):
    bim_rows = bim_rows or BIM_ROWS
    with (prefix.with_suffix('.fam')).open('w') as handle:
        for sample in fam_order:
            handle.write(f'0\t{sample}\t0\t0\t0\t-9\n')
    with (prefix.with_suffix('.bim')).open('w') as handle:
        for chrom, marker_id, pos, a1, a2 in bim_rows:
            handle.write(f'{chrom}\t{marker_id}\t0\t{pos}\t{a1}\t{a2}\n')
    if bed_codes is None:
        bed_codes = []
        for index, (_chrom, _marker_id, _pos, a1, a2) in enumerate(bim_rows):
            direction = 'A1=REF' if (a1, a2) == (MARKERS[index][3], MARKERS[index][4]) else 'A1=ALT'
            mapping = BED_CODE[direction]
            bed_codes.append([mapping[gt_for(sample)] for sample in fam_order])
    with (prefix.with_suffix('.bed')).open('wb') as handle:
        handle.write(b'\x6c\x1b\x01')
        for row in bed_codes:
            packed = bytearray((len(fam_order) + 3) // 4)
            for index, code in enumerate(row):
                packed[index >> 2] |= code << ((index & 3) * 2)
            handle.write(packed)


class ExportTest(unittest.TestCase):
    def setUp(self):
        TEST_ROOT.mkdir(parents=True, exist_ok=True)
        self.tmp = Path(tempfile.mkdtemp(prefix='export_', dir=TEST_ROOT))

    def base_files(self, overrides=None):
        psam = self.tmp / 'samples.psam'
        pvar = self.tmp / 'variants.pvar'
        raw = self.tmp / 'raw.vcf.gz'
        aligned = self.tmp / 'aligned.vcf.gz'
        write_psam(psam, SOURCE_ORDER)
        write_pvar(pvar, MARKERS)
        write_vcf(raw, SOURCE_ORDER, overrides=overrides)
        write_reordered_vcf(raw, aligned, IDS, SOURCE_ORDER)
        return psam, pvar, raw, aligned

    def test_roster_and_protected(self):
        validate_roster(IDS, IDS, {'protected'})
        with self.assertRaises(ValueError): validate_roster(IDS, IDS, {IDS[0]})
        with self.assertRaises(ValueError): validate_roster(IDS[:-1] + IDS[:1], IDS, [])
        with self.assertRaises(ValueError): validate_roster(IDS, list(reversed(IDS)), [])

    def test_strict_genotypes_reject_phase_and_partial_missing(self):
        for value in ('0/0', '0/1', '1/0', '1/1', './.'):
            self.assertTrue(check_gt(value), value)
        for value in ('0|0', '0|1', '1|0', '0/.', './0', '.|.', '2/0', '0/1/1'):
            self.assertFalse(check_gt(value), value)

    def test_source_stat_mismatch(self):
        path = Path(__file__)
        info = snapshot(path)
        self.assertTrue(same_stat(path, info))
        info['size'] += 1
        self.assertFalse(same_stat(path, info))

    def test_partial_state_refuses_existing_path(self):
        with self.assertRaises(FileExistsError): ensure_fresh(Path(__file__))

    def test_order_is_enforced_and_raw_is_preserved(self):
        psam, pvar, raw, aligned = self.base_files()
        raw_before = hashlib.sha256(raw.read_bytes()).hexdigest()
        with self.assertRaisesRegex(ValueError, 'sample order'):
            audit_vcf(raw, pvar, psam, IDS, 'chr2A', 1, 20, expected_order=IDS)
        count, order = audit_vcf(aligned, pvar, psam, IDS, 'chr2A', 1, 20, expected_order=IDS)
        self.assertEqual(count, 2)
        self.assertEqual(order, IDS)
        self.assertEqual(hashlib.sha256(raw.read_bytes()).hexdigest(), raw_before)
        self.assertTrue(aligned.read_bytes().startswith(b'\x1f\x8b\x08\x04'))
        self.assertTrue(aligned.read_bytes().endswith(BGZF_EOF))
        with gzip.open(aligned, 'rt') as handle:
            lines = handle.read().splitlines()
        header = next(line for line in lines if line.startswith('#CHROM')).split('\t')
        self.assertEqual(header[9:], IDS)

    def test_ref_alt_directions_missing_and_bed_identity(self):
        psam, pvar, raw, aligned = self.base_files()
        prefix = self.tmp / 'source_bed'
        write_bed_prefix(prefix, SOURCE_ORDER)
        checked = audit_bed_vcf(
            prefix.with_suffix('.bed'), prefix.with_suffix('.bim'), prefix.with_suffix('.fam'),
            aligned, IDS, IDS, 2, fam_order_expected=SOURCE_ORDER,
        )
        self.assertEqual(checked, 2)
        with self.assertRaisesRegex(ValueError, 'FAM sample order'):
            audit_bed_vcf(
                prefix.with_suffix('.bed'), prefix.with_suffix('.bim'), prefix.with_suffix('.fam'),
                aligned, IDS, IDS, 2, fam_order_expected=IDS,
            )

    def test_valid_but_wrong_gt_is_rejected(self):
        psam, pvar, raw, aligned = self.base_files(overrides={(0, 'i1'): '1/1'})
        prefix = self.tmp / 'source_bed'
        write_bed_prefix(prefix, SOURCE_ORDER)
        with self.assertRaisesRegex(ValueError, 'genotype mismatch'):
            audit_bed_vcf(
                prefix.with_suffix('.bed'), prefix.with_suffix('.bim'), prefix.with_suffix('.fam'),
                aligned, IDS, IDS, 2, fam_order_expected=SOURCE_ORDER,
            )

    def test_missing_mismatch_is_rejected(self):
        psam, pvar, raw, aligned = self.base_files(overrides={(0, 'i4'): '0/0'})
        prefix = self.tmp / 'source_bed'
        write_bed_prefix(prefix, SOURCE_ORDER)
        with self.assertRaisesRegex(ValueError, 'genotype mismatch'):
            audit_bed_vcf(
                prefix.with_suffix('.bed'), prefix.with_suffix('.bim'), prefix.with_suffix('.fam'),
                aligned, IDS, IDS, 2, fam_order_expected=SOURCE_ORDER,
            )

    def test_phase_and_partial_missing_vcf_are_rejected(self):
        for value in ('0|1', '0/.'):
            with self.subTest(value=value):
                self.tmp = Path(tempfile.mkdtemp(prefix='phase_', dir=TEST_ROOT))
                psam, pvar, raw, aligned = self.base_files(overrides={(0, 'i1'): value})
                with self.assertRaisesRegex(ValueError, 'Malformed genotype'):
                    audit_vcf(aligned, pvar, psam, IDS, 'chr2A', 1, 20, expected_order=IDS)

    def test_bim_and_fam_identity_mismatches_are_rejected(self):
        _psam, _pvar, _raw, aligned = self.base_files()
        prefix = self.tmp / 'source_bed'
        write_bed_prefix(prefix, SOURCE_ORDER)
        bad_fam = self.tmp / 'bad.fam'
        lines = prefix.with_suffix('.fam').read_text().splitlines()
        lines[0] = lines[0].replace(SOURCE_ORDER[0], 'not_a_training_id')
        bad_fam.write_text('\n'.join(lines) + '\n')
        with self.assertRaisesRegex(ValueError, 'FAM sample set'):
            audit_bed_vcf(
                prefix.with_suffix('.bed'), prefix.with_suffix('.bim'), bad_fam,
                aligned, IDS, IDS, 2, fam_order_expected=None,
            )
        bad_bim = self.tmp / 'bad.bim'
        bim_lines = prefix.with_suffix('.bim').read_text().splitlines()
        parts = bim_lines[0].split()
        parts[3] = str(int(parts[3]) + 1)
        bim_lines[0] = '\t'.join(parts)
        bad_bim.write_text('\n'.join(bim_lines) + '\n')
        with self.assertRaisesRegex(ValueError, 'BIM/VCF identity'):
            audit_bed_vcf(
                prefix.with_suffix('.bed'), bad_bim, prefix.with_suffix('.fam'),
                aligned, IDS, IDS, 2, fam_order_expected=SOURCE_ORDER,
            )

    def test_paired_commands_share_window_and_filters(self):
        window = {
            'chromosome': 'chr2A',
            'start_bp': 1,
            'end_bp': 20,
            'files': {'.pgen': {'path': '/tmp/chr2A.plink2.pgen'}},
        }
        commands = paired_command_templates(window)
        self.assertEqual([c['kind'] for c in commands], ['vcf_export', 'source_bed'])
        for command in commands:
            argv = command['argv']
            self.assertIn('/tmp/chr2A.plink2', argv)
            self.assertIn('chr2A', argv)
            self.assertIn('--keep', argv)
            self.assertIn('--allow-extra-chr', argv)
            self.assertIn('--snps-only', argv)
            self.assertIn('just-acgt', argv)
            self.assertIn('--max-alleles', argv)
            self.assertIn('2', argv)
        self.assertIn('--export', commands[0]['argv'])
        self.assertIn('--make-bed', commands[1]['argv'])
        rendered = render_command(commands[0], Path('/tmp/attempt'))
        self.assertIn('/tmp/attempt/direct', rendered)
        self.assertNotIn('{attempt}', rendered)


if __name__ == '__main__':
    unittest.main()
