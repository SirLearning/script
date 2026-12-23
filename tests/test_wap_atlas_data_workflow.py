"""Production workflow preflight checks for full-data publication identity.

The full edition is published at <atlas_publish_dir>/full/index.html and loads
its tiles from the relative ``data/`` directory beside it.  These tests run
Nextflow in preview mode only; no task is executed and nothing is published.
"""

from __future__ import annotations

import os
import shutil
import subprocess
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
WORKFLOW = REPO / "workflow" / "Genetics" / "subworkflows" / "tmp" / "wap_atlas_data.nf"
CONFIG = REPO / "workflow" / "Genetics" / "nextflow.config"
RUN_JAVA_HOME = Path("/data/home/tusr1/miniconda3/envs/run/lib/jvm")
CLONE_ARCHITECTURE_NAME = "plant_architecture_clone_genes.tsv"


def _nextflow_env() -> dict[str, str]:
    env = os.environ.copy()
    env["JAVA_HOME"] = str(RUN_JAVA_HOME)
    env["PATH"] = f"{RUN_JAVA_HOME / 'bin'}:{env.get('PATH', '')}"
    env["NXF_OFFLINE"] = "true"
    env["NXF_DISABLE_CHECK_LATEST"] = "true"
    env["NXF_ANSI_LOG"] = "false"
    return env


def _write_full_data_files(full_data: Path) -> None:
    full_data.mkdir(parents=True)
    for index in range(1, 8):
        for sub in "ABD":
            chrom = f"chr{index}{sub}"
            (full_data / f"{chrom}.density.tsv").write_bytes(b"")
            for layer in (0, 1000, 5000, 50000, 100000):
                (full_data / f"{chrom}.{layer}.ld").write_bytes(b"")
            for mask in ("plof", "protein"):
                for sample_count in (1981, 1980, 1965):
                    (full_data / f"{chrom}.{mask}.{sample_count}.bc").write_bytes(b"")
                    (full_data / f"{chrom}.{mask}.{sample_count}.genes.tsv").write_bytes(b"")


def _clone_source(tmp_path: Path, *, include_architecture: bool) -> Path:
    src_root = tmp_path / "source"
    src = src_root / "src"
    clone_dir = src / "resource" / "tmp" / "clone_gene"
    clone_dir.mkdir(parents=True)
    if include_architecture:
        (clone_dir / CLONE_ARCHITECTURE_NAME).write_text("gene\n", encoding="utf-8")
    # The WAP clone TSV is deliberately absent: architecture-only workflow scope.
    (src_root / "scripts").symlink_to(REPO / "scripts", target_is_directory=True)
    return src


def _preview(
    tmp_path: Path,
    publish: Path,
    full_data: Path,
    case: str,
    *,
    src_dir: Path | None = None,
) -> subprocess.CompletedProcess:
    cwd = tmp_path / case
    cwd.mkdir()
    command = [
        "nextflow",
        "-log", str(cwd / "preview.nextflow.log"),
        "run", str(WORKFLOW),
        "-c", str(CONFIG),
        "-w", str(cwd / "work"),
        "--job", "test_plink",
        "--mod", "v1_1_exon",
        "--home_dir", "/data/home/tusr1/01projects/vmap4",
        "--user_dir", "/data/home/tusr1",
        "--src_dir", str(src_dir if src_dir is not None else REPO / "src"),
        "--output_dir", "/data1/dazheng_tusr1/vmap4.VCF.v1",
        "--atlas_publish_dir", str(publish),
        "--atlas_full_data_dir", str(full_data),
        "-preview",
    ]
    return subprocess.run(
        command,
        cwd=cwd,
        env=_nextflow_env(),
        capture_output=True,
        text=True,
        check=False,
    )


@pytest.mark.skipif(
    shutil.which("nextflow") is None or not RUN_JAVA_HOME.is_dir(),
    reason="production workflow preview needs Nextflow and the run-env Java",
)
def test_full_data_dir_must_equal_the_published_full_data_path(tmp_path):
    publish = tmp_path / "atlas"
    expected = publish / "full" / "data"
    expected.mkdir(parents=True)
    staged = tmp_path / "staged" / "data"
    staged.mkdir(parents=True)

    wrong = _preview(tmp_path, publish, staged, "wrong")
    wrong_output = wrong.stdout + wrong.stderr
    assert wrong.returncode != 0
    assert "must equal" in wrong_output
    assert str(expected.resolve()) in wrong_output

    same = _preview(tmp_path, publish, expected, "same")
    same_output = same.stdout + same.stderr
    # The equality gate passes; the empty fixture then stops at the required
    # all-21 density TSV preflight before any task can run.
    assert "must equal" not in same_output
    assert "missing all-21 density TSVs" in same_output


@pytest.mark.skipif(
    shutil.which("nextflow") is None or not RUN_JAVA_HOME.is_dir(),
    reason="production workflow preview needs Nextflow and the run-env Java",
)
def test_full_data_preflight_reports_missing_exact_0_ld(tmp_path):
    publish = tmp_path / "atlas"
    expected = publish / "full" / "data"
    expected.mkdir(parents=True)
    for index in range(1, 8):
        for sub in "ABD":
            (expected / f"chr{index}{sub}.density.tsv").write_bytes(b"")

    result = _preview(tmp_path, publish, expected, "missing_exact")
    output = result.stdout + result.stderr
    assert result.returncode != 0
    assert "exact .0.ld layers required under --require-aux" in output
    assert "chr1A.0.ld" in output


@pytest.mark.skipif(
    shutil.which("nextflow") is None or not RUN_JAVA_HOME.is_dir(),
    reason="production workflow preview needs Nextflow and the run-env Java",
)
def test_full_data_preflight_accepts_complete_105_21_252_file_set(tmp_path):
    publish = tmp_path / "atlas"
    expected = publish / "full" / "data"
    _write_full_data_files(expected)

    result = _preview(tmp_path, publish, expected, "complete")
    output = result.stdout + result.stderr
    assert "all-252 burden/gene files" not in output
    assert result.returncode == 0, output


@pytest.mark.skipif(
    shutil.which("nextflow") is None or not RUN_JAVA_HOME.is_dir(),
    reason="production workflow preview needs Nextflow and the run-env Java",
)
def test_full_data_preflight_requires_all_other_ld_and_burden_files(tmp_path):
    publish = tmp_path / "atlas"
    expected = publish / "full" / "data"
    _write_full_data_files(expected)

    (expected / "chr1A.5000.ld").unlink()
    missing_layer = _preview(tmp_path, publish, expected, "missing_layer")
    layer_output = missing_layer.stdout + missing_layer.stderr
    assert "all-105 LD layers" in layer_output
    assert "chr1A.5000.ld" in layer_output

    (expected / "chr1A.5000.ld").write_bytes(b"")
    missing_burden_name = "chr1A.plof.1981.genes.tsv"
    (expected / missing_burden_name).unlink()
    missing_burden = _preview(tmp_path, publish, expected, "missing_burden")
    burden_output = missing_burden.stdout + missing_burden.stderr
    assert "all-252 burden/gene files" in burden_output
    assert missing_burden_name in burden_output


def test_only_architecture_clone_tsv_is_staged_and_passed_to_both_html_builds():
    text = WORKFLOW.read_text(encoding="utf-8")
    assert f'"${{params.src_dir}}/resource/tmp/clone_gene/{CLONE_ARCHITECTURE_NAME}"' in text
    assert "path clone_architecture" in text
    assert "wap_phenotype_clone_genes" not in text
    assert "clone_wap" not in text
    assert "--clone-wap" not in text

    html_calls = text.split("python '${html_code}'")[1:]
    assert len(html_calls) == 2
    for call in html_calls:
        before_output = call.split("--output-html", 1)[0]
        assert "--clone-architecture '${clone_architecture}'" in before_output
        assert "--clone-wap" not in before_output


@pytest.mark.skipif(
    shutil.which("nextflow") is None or not RUN_JAVA_HOME.is_dir(),
    reason="production workflow preview needs Nextflow and the run-env Java",
)
def test_architecture_clone_tsv_is_mandatory_preflight_input(tmp_path):
    publish = tmp_path / "atlas"
    expected = publish / "full" / "data"
    _write_full_data_files(expected)
    src = _clone_source(tmp_path, include_architecture=False)

    result = _preview(tmp_path, publish, expected, "missing_architecture", src_dir=src)
    output = result.stdout + result.stderr
    assert result.returncode != 0
    assert CLONE_ARCHITECTURE_NAME in output
    assert "clone_gene" in output


@pytest.mark.skipif(
    shutil.which("nextflow") is None or not RUN_JAVA_HOME.is_dir(),
    reason="production workflow preview needs Nextflow and the run-env Java",
)
def test_wap_clone_tsv_is_not_required_for_preflight(tmp_path):
    publish = tmp_path / "atlas"
    expected = publish / "full" / "data"
    _write_full_data_files(expected)
    src = _clone_source(tmp_path, include_architecture=True)
    assert not (
        src / "resource" / "tmp" / "clone_gene" / "wap_phenotype_clone_genes.tsv"
    ).exists()

    result = _preview(tmp_path, publish, expected, "architecture_only", src_dir=src)
    output = result.stdout + result.stderr
    assert result.returncode == 0, output
