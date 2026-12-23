"""Static guardrails for the WAPAtlas LD release workflow.

The workflow itself is validated by a real chr6D integration run.  These tests
pin its safety-critical shape without launching Nextflow: one chromosome task
per chromosome, bounded resources, a prefixed OpenMP compiler, strict BED/BIM/
FAM handoff checks, verified reuse inputs, and publication limited to LD and
density files with overwrite disabled.
"""

from __future__ import annotations

import re
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
WORKFLOW = REPO / "workflow" / "Genetics" / "subworkflows" / "tmp" / "wap_atlas_release.nf"
TEXT = WORKFLOW.read_text(encoding="utf-8")


def _process_block(name: str) -> str:
    marker = f"process {name} {{"
    start = TEXT.index(marker)
    end = TEXT.index("\n}", start)
    return TEXT[start : end + 2]


def test_exactly_one_setup_and_one_chromosome_process():
    names = re.findall(r"^process\s+(\w+)\s*\{", TEXT, flags=re.MULTILINE)
    assert names == ["wap_atlas_release_setup", "wap_atlas_release_chromosome"]


def test_setup_compiles_the_approved_engine_with_the_stats_prefixed_compiler():
    block = _process_block("wap_atlas_release_setup")
    assert "x86_64-conda-linux-gnu-g++" in block
    for flag in ("-O3", "-march=native", "-std=c++17", "-fopenmp"):
        assert flag in block
    assert "wap_atlas_ld_extract.py" in TEXT
    assert " manifest " in block
    assert "test -x atlas_r2" in block


def test_chromosome_task_resources_are_six_by_eight_within_40gb():
    block = _process_block("wap_atlas_release_chromosome")
    assert "cpus 8" in block
    assert "memory '40 GB'" in block
    assert "maxForks 6" in block


def test_publication_is_only_ld_and_density_with_overwrite_disabled():
    block = _process_block("wap_atlas_release_chromosome")
    pattern_lines = [
        line for line in block.splitlines() if "publishDir" in line and "pattern:" in line
    ]
    assert len(pattern_lines) == 2
    assert all("mode: 'copy'" in line for line in pattern_lines)
    assert all("overwrite: false" in line for line in pattern_lines)
    patterns = set(re.findall(r"pattern: '([^']+)'", "\n".join(pattern_lines)))
    assert patterns == {"*.ld", "*.density.tsv"}
    assert not any(
        suffix in pattern for pattern in patterns for suffix in ("bed", "bim", "fam", "pgen", "psam")
    )


def test_publish_preflight_refuses_existing_ld_or_density_targets():
    assert "publish_conflicts" in TEXT
    assert "Refusing to publish over existing LD/density targets" in TEXT
    assert "overwrite: false" in TEXT


def test_merger_uses_new_bed_bim_fam_with_one_bed_magic_header():
    block = _process_block("wap_atlas_release_chromosome")
    assert "plink2 --pfile" in block
    assert "--make-bed --allow-extra-chr" in block
    assert "cat arm_bed/${label0}.wap.bed > merged/${chrom}.wap.plink2.bed" in block
    assert "tail -c +4 arm_bed/${label1}.wap.bed >> merged/${chrom}.wap.plink2.bed" in block
    assert "cat arm_bed/${label0}.wap.bim arm_bed/${label1}.wap.bim" in block
    assert "cp arm_bed/${label0}.wap.fam merged/${chrom}.wap.plink2.fam" in block


def test_merger_validates_fam_order_bed_size_chromosome_and_sorted_positions():
    block = _process_block("wap_atlas_release_chromosome")
    assert "cmp -s arm_bed/${label0}.wap.fam arm_bed/${label1}.wap.fam" in block
    assert "wc -l < \"\\$fam\")" in block
    assert "wc -l < merged/${chrom}.wap.plink2.fam" in block
    assert "keep.ids fam.ids" in block
    assert "awk -v chrom='${chrom}' -v max='${length_bp}'" in block
    assert "p <= last" in block
    assert "stat -c %s" in block
    assert "printf" in block


def test_reuse_inputs_are_verified_by_sha256_before_use():
    assert "chrom\\tarm\\tprefix\\tpgen_sha256\\tpvar_sha256\\tpsam_sha256" in TEXT
    assert "sha256sum -c reuse.expected.sha256" in TEXT
    assert "reuse_checks" in TEXT
    assert "1993" in TEXT


def test_production_header_example_has_the_actual_resource_config_and_reuse_path():
    header = TEXT.split("nextflow.enable.dsl=2", 1)[0]
    assert "production_launch_checked.sh" in header
    assert "-ansi-log false" in header
    assert "-c /data/home/tusr1/01projects/vmap4/20stats.genome/64run_wap_atlas_release/release_resources.config" in header
    assert "--wap_atlas_release_reuse_tsv /data/home/tusr1/01projects/vmap4/20stats.genome/64run_wap_atlas_release/reuse_chr6D_v6.tsv" in header
