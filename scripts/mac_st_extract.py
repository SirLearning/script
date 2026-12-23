#!/usr/bin/env python3
"""Extract all-sample REF/ALT depths at the fixed 1,890-site universe.

The 1,890 sites are the MAC>=3 rows of the 21run 2,520-site format subset.
This review increment permits chr001 only; multi-arm and other-arm calls are
hard errors.  Only the fixed final VCF and its already-existing TBI index are
read.  No index is created or modified.  bcftools query is used with -R on the
existing index; all output is new and confined to the authorized 67run.

The VCF sample order is authoritative.  A named query for one site is compared
field-for-field with the fast unnamed query; any mismatch is a hard error.
REF/ALT mismatches between the frame and VCF are also hard errors.  AD is
never filled as zero: absent AD is stored with ad_missing=True and depth/alt
zero placeholders that the analysis must mask.  VCF and TBI stat snapshots are
taken before and after extraction and must be identical.
"""

from __future__ import annotations

import argparse
import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from mac_st_guard import (  # noqa: E402
    require_new_directory,
    require_new_output,
    require_single_chr001,
)

DEFAULT_FORMAT_SITES = (
    "/data/home/tusr1/01projects/vmap4/20stats.genome/21run_mac_reliability/"
    "format_sites.tsv"
)
DEFAULT_VCF_DIR = "/data/home/tusr1/01projects/vmap4/04runScreens/final/VCF"
DEFAULT_BCFTOOLS = "/data/home/tusr1/miniconda3/envs/stats/bin/bcftools"


def _run(cmd: list[str], *, expected_returncode: int = 0) -> subprocess.CompletedProcess:
    proc = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    if proc.returncode != expected_returncode:
        raise RuntimeError(
            "command failed with exit {}: {}\nstderr:\n{}".format(
                proc.returncode, " ".join(map(str, cmd)),
                proc.stderr.decode("utf-8", "replace")[-4000:],
            )
        )
    return proc


def _stat_info(path: Path) -> dict:
    st = path.stat()
    return {
        "size": st.st_size,
        "mtime_ns": st.st_mtime_ns,
        "ctime_ns": st.st_ctime_ns,
        "inode": st.st_ino,
        "mode": oct(st.st_mode),
    }


def _vcf_samples(bcftools: str, vcf: Path) -> list[str]:
    proc = _run([bcftools, "query", "-l", str(vcf)])
    return [x for x in proc.stdout.decode("utf-8").splitlines() if x]


def _parse_gt(gt: str) -> tuple[bool, int]:
    """Return (missing, code); code 0/1/2 for diploid biallelic, 4 otherwise."""
    alleles = gt.replace("|", "/").split("/")
    if not alleles or any(a in {"", "."} for a in alleles):
        return True, 3
    if len(alleles) == 2 and alleles[0] in {"0", "1"} and alleles[1] in {"0", "1"}:
        n_alt = alleles.count("1")
        return False, n_alt
    return False, 4


def _parse_ad(field: str) -> tuple[bool, int, int]:
    """Return (missing, ref_count, alt_count) for a biallelic AD field.

    A malformed or non-biallelic AD field is a hard error for the selected
    biallelic sites; this is preferable to silently turning it into zero.
    """
    if field == "." or field == "":
        return True, 0, 0
    parts = field.split(",")
    if len(parts) != 2:
        raise ValueError("non-biallelic AD field: {!r}".format(field))
    try:
        a, b = int(parts[0]), int(parts[1])
    except ValueError as exc:
        raise ValueError("malformed AD field: {!r}".format(field)) from exc
    if a < 0 or b < 0:
        raise ValueError("negative AD field: {!r}".format(field))
    return False, a, b


def extract(
    format_sites: Path,
    vcf_dir: Path,
    bcftools: str,
    arms: list[str],
    out_npz: Path,
    out_sites: Path,
    out_samples: Path,
    out_meta: Path,
    work_dir: Path,
    verify_named: bool = True,
) -> dict:
    require_single_chr001(arms)
    for path in (out_npz, out_sites, out_samples, out_meta):
        require_new_output(path)
    require_new_directory(work_dir)
    frame = pd.read_csv(format_sites, sep="\t")
    if not {"arm", "chrom", "pos", "ref", "alt", "id", "mac", "site_weight"}.issubset(frame.columns):
        raise ValueError("unexpected format_sites columns")
    selected = frame.loc[frame["mac"] >= 3].copy()
    if arms:
        selected = selected.loc[selected["arm"].isin(arms)].copy()
    if selected.empty:
        raise ValueError("no MAC>=3 sites for requested arm")
    if (selected["mac"] < 3).any():
        raise ValueError("non-MAC>=3 site leaked into selected set")
    missing_arms = sorted(set(arms) - set(selected["arm"].unique()))
    if missing_arms:
        raise ValueError("requested arms absent from MAC>=3 sites: {}".format(missing_arms))
    arm_order = sorted(selected["arm"].unique(), key=lambda a: int(a[3:]))
    arm_order = [a for a in arm_order if a in set(arms)]
    if len(arm_order) != 1:
        raise ValueError("extraction resolved to multiple arms: {}".format(arm_order))
    selected["_arm_order"] = selected["arm"].map({a: i for i, a in enumerate(arm_order)})
    selected = selected.sort_values(["_arm_order", "pos", "id"], kind="mergesort").reset_index(drop=True)
    if selected.empty:
        raise ValueError("no selected sites")
    if selected.duplicated(["chrom", "pos", "ref", "alt"]).any():
        raise ValueError("duplicate selected site coordinates")

    work_dir.mkdir(parents=True, exist_ok=True)
    out_npz.parent.mkdir(parents=True, exist_ok=True)
    vcf_paths = []
    for arm in arm_order:
        vcf = vcf_dir / "{}.vcf.gz".format(arm)
        tbi = Path(str(vcf) + ".tbi")
        if not vcf.exists() or not tbi.exists():
            raise FileNotFoundError("missing VCF/TBI: {}".format(vcf))
        vcf_paths.extend([vcf, tbi])
    stat_before = {str(p): _stat_info(p) for p in vcf_paths}
    # The final VCFs are arm-specific and have different sample sets.  Build
    # one global union from each arm's keep list, then fill each arm's sites
    # for its own VCF sample columns only.  Columns not present in an arm's
    # VCF remain explicitly AD-missing and are never used for that arm.
    arm_keep_samples: dict[str, list[str]] = {}
    for arm in arm_order:
        keep_path = format_sites.parent / "format_all" / arm / "samples.txt"
        if not keep_path.exists():
            raise FileNotFoundError("missing keep sample list: {}".format(keep_path))
        keep = [x for x in keep_path.read_text(encoding="utf-8").splitlines() if x]
        if len(set(keep)) != len(keep):
            raise ValueError("duplicate keep samples for {}".format(arm))
        arm_keep_samples[arm] = keep
    samples = sorted({x for keep in arm_keep_samples.values() for x in keep})
    if not samples:
        raise ValueError("no keep samples")
    sample_index = {x: i for i, x in enumerate(samples)}
    n_samples = len(samples)
    n_sites = len(selected)

    depth = np.zeros((n_sites, n_samples), dtype=np.uint32)
    alt = np.zeros((n_sites, n_samples), dtype=np.uint32)
    ad_missing = np.ones((n_sites, n_samples), dtype=bool)
    gt_missing = np.ones((n_sites, n_samples), dtype=bool)
    gt_code = np.full((n_sites, n_samples), 3, dtype=np.uint8)

    lookups: dict[tuple[int, int], int] = {}
    for row_i, row in selected.iterrows():
        lookups[(int(row["chrom"]), int(row["pos"]))] = row_i

    commands = []
    arm_checks = []
    for arm in arm_order:
        sub = selected.loc[selected["arm"] == arm]
        if sub.empty:
            continue
        vcf = vcf_dir / "{}.vcf.gz".format(arm)
        tbi = Path(str(vcf) + ".tbi")
        if not vcf.exists() or not tbi.exists():
            raise FileNotFoundError("missing VCF/TBI: {}".format(vcf))
        arm_samples = _vcf_samples(bcftools, vcf)
        if len(set(arm_samples)) != len(arm_samples):
            raise ValueError("duplicate VCF samples for {}".format(arm))
        missing_keep = set(arm_keep_samples[arm]) - set(arm_samples)
        if missing_keep:
            raise ValueError("{} keep samples absent from VCF: {}".format(arm, sorted(missing_keep)[:5]))
        arm_global_idx = np.asarray(
            [sample_index.get(s, -1) for s in arm_samples], dtype=np.int64
        )
        region_path = work_dir / "{}_regions.tsv".format(arm)
        lines = [
            "{}\t{}\t{}".format(int(r["chrom"]), int(r["pos"]), int(r["pos"]))
            for _, r in sub.iterrows()
        ]
        region_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
        cmd = [
            bcftools, "query", "-R", str(region_path),
            "-f", "%CHROM\t%POS\t%REF\t%ALT[\t%GT:%AD]\n", str(vcf),
        ]
        proc = _run(cmd)
        commands.append({"cmd": cmd, "exit": proc.returncode})
        text = proc.stdout.decode("utf-8")
        raw_lines = [ln for ln in text.splitlines() if ln]
        if len(raw_lines) != len(sub):
            raise ValueError(
                "{} returned {} records for {} requested sites".format(
                    arm, len(raw_lines), len(sub)
                )
            )
        first_no_name = None
        for line in raw_lines:
            fields = line.split("\t")
            if len(fields) != 4 + len(arm_samples):
                raise ValueError(
                    "{} sample field count {} != {}".format(
                        arm, len(fields) - 4, len(arm_samples)
                    )
                )
            chrom, pos_s, ref, alt_s = fields[:4]
            pos = int(pos_s)
            row_i = lookups.get((int(chrom), pos))
            if row_i is None:
                raise ValueError("unexpected VCF site {}:{}".format(chrom, pos))
            row = selected.iloc[row_i]
            if chrom != str(row["chrom"]) or pos != int(row["pos"]):
                raise ValueError("site mapping mismatch {}:{}".format(chrom, pos))
            if ref != row["ref"] or alt_s != row["alt"]:
                raise ValueError(
                    "REF/ALT mismatch at {}:{}: frame {}/{} VCF {}/{}".format(
                        chrom, pos, row["ref"], row["alt"], ref, alt_s
                    )
                )
            if first_no_name is None:
                first_no_name = fields[4:]
            for j, cell in enumerate(fields[4:]):
                if ":" not in cell:
                    raise ValueError("missing GT:AD colon at {}:{} sample {}".format(chrom, pos, j))
                gt_s, ad_s = cell.split(":", 1)
                gt_bad, code = _parse_gt(gt_s)
                ad_bad, ref_n, alt_n = _parse_ad(ad_s)
                g = int(arm_global_idx[j])
                if g < 0:
                    continue
                gt_missing[row_i, g] = gt_bad
                gt_code[row_i, g] = code
                ad_missing[row_i, g] = ad_bad
                if not ad_bad:
                    depth[row_i, g] = ref_n + alt_n
                    alt[row_i, g] = alt_n
        if verify_named:
            # Compare the first record's named fields against the unnamed
            # order, and also verify that the sample names match the query -l
            # list.  This is a hard guard against sample-order drift.
            r0 = sub.iloc[0]
            named_region = work_dir / "{}_verify_region.tsv".format(arm)
            named_region.write_text(
                "{}\t{}\t{}\n".format(int(r0["chrom"]), int(r0["pos"]), int(r0["pos"])),
                encoding="utf-8",
            )
            ncmd = [
                bcftools, "query", "-R", str(named_region),
                "-f", "%CHROM\t%POS\t%REF\t%ALT[\t%SAMPLE=%GT:%AD]\n", str(vcf),
            ]
            nproc = _run(ncmd)
            nlines = [ln for ln in nproc.stdout.decode("utf-8").splitlines() if ln]
            if len(nlines) != 1:
                raise ValueError("{} named verification returned {} records".format(arm, len(nlines)))
            nf = nlines[0].split("\t")
            if nf[:4] != [str(r0["chrom"]), str(int(r0["pos"])), r0["ref"], r0["alt"]]:
                raise ValueError("{} named verification coordinate mismatch".format(arm))
            if len(nf) != 4 + len(arm_samples):
                raise ValueError("{} named verification field count mismatch".format(arm))
            names = []
            values = []
            for item in nf[4:]:
                if "=" not in item:
                    raise ValueError("{} named verification lacks '='".format(arm))
                nm, val = item.split("=", 1)
                names.append(nm)
                values.append(val)
            if names != arm_samples:
                raise ValueError("{} named verification sample-order mismatch".format(arm))
            if first_no_name is None or values != first_no_name:
                raise ValueError("{} named/unnamed field mismatch".format(arm))
            commands.append({"cmd": ncmd, "exit": nproc.returncode})
        arm_checks.append({
            "arm": arm,
            "records": len(sub),
            "keep_samples": len(arm_keep_samples[arm]),
            "vcf_samples": len(arm_samples),
            "named_verified": bool(verify_named),
        })

    stat_after = {str(p): _stat_info(p) for p in vcf_paths}
    if stat_after != stat_before:
        raise RuntimeError("VCF/TBI stat changed during extraction")
    if ad_missing.sum() == ad_missing.size:
        raise ValueError("all extraction cells have missing AD")

    meta_columns = [
        "arm", "subgenome", "split", "chrom", "pos", "id", "ref", "alt",
        "an", "ac", "mac", "mac_bin", "samples", "site_probability",
        "site_weight", "tie",
    ]
    extra_columns = [c for c in selected.columns if c not in meta_columns]
    meta_out = selected.copy()
    meta_out["_arm_order"] = meta_out["_arm_order"]
    meta_out.to_csv(out_sites, sep="\t", index=False)
    out_samples.write_text("\n".join(samples) + "\n", encoding="utf-8")
    np.savez(
        out_npz,
        depth=depth,
        alt=alt,
        ad_missing=ad_missing,
        gt_missing=gt_missing,
        gt_code=gt_code,
        site_index=np.arange(n_sites, dtype=np.int64),
    )
    meta = {
        "format_sites": str(format_sites),
        "vcf_dir": str(vcf_dir),
        "bcftools": bcftools,
        "arms": arm_order,
        "n_sites": int(n_sites),
        "n_samples_union": int(n_samples),
        "arm_keep_counts": {a: len(v) for a, v in arm_keep_samples.items()},
        "arm_vcf_sample_counts": {
            c["arm"]: c["vcf_samples"] for c in arm_checks
        },
        "n_ad_missing_cells": int(ad_missing.sum()),
        "n_ad_missing_gt_present": int((ad_missing & ~gt_missing).sum()),
        "n_gt_missing_ad_present": int((~ad_missing & gt_missing).sum()),
        "n_zero_depth_ad_present": int(((depth == 0) & ~ad_missing).sum()),
        "n_nonzero_depth_cells": int((depth > 0).sum()),
        "n_gt_code_4": int((gt_code == 4).sum()),
        "arm_checks": arm_checks,
        "vcf_tbi_stat_before": stat_before,
        "vcf_tbi_stat_after": stat_after,
        "vcf_tbi_stat_unchanged": stat_after == stat_before,
        "commands": commands,
        "outputs": {
            "npz": str(out_npz),
            "sites": str(out_sites),
            "samples": str(out_samples),
            "meta": str(out_meta),
        },
    }
    out_meta.write_text(json.dumps(meta, indent=2) + "\n", encoding="utf-8")
    return meta


def build_parser():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--format-sites", type=Path, default=Path(DEFAULT_FORMAT_SITES))
    ap.add_argument("--vcf-dir", type=Path, default=Path(DEFAULT_VCF_DIR))
    ap.add_argument("--bcftools", default=DEFAULT_BCFTOOLS)
    ap.add_argument("--arms", default="chr001", help="chr001 only; any other/multi-arm value is rejected")
    ap.add_argument("--out-npz", type=Path, required=True)
    ap.add_argument("--out-sites", type=Path, required=True)
    ap.add_argument("--out-samples", type=Path, required=True)
    ap.add_argument("--out-meta", type=Path, required=True)
    ap.add_argument("--work-dir", type=Path, required=True)
    ap.add_argument("--no-verify-named", action="store_true")
    return ap


def main(argv=None) -> int:
    args = build_parser().parse_args(argv)
    arms = [a for a in args.arms.split(",") if a]
    meta = extract(
        args.format_sites, args.vcf_dir, args.bcftools, arms,
        args.out_npz, args.out_sites, args.out_samples, args.out_meta,
        args.work_dir, verify_named=not args.no_verify_named,
    )
    print(json.dumps({k: meta[k] for k in (
        "arms", "n_sites", "n_samples_union", "n_ad_missing_cells",
        "n_gt_missing_ad_present", "n_zero_depth_ad_present",
    )}, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
