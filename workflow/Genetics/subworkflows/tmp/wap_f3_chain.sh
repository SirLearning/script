#!/usr/bin/env bash
# One plink2 pass per dataset from main_raw. Exon is not thinned; common is.
# Run from a vmap4 numbered run directory inside conda env `run`.
set -euo pipefail

NXF=/data/home/tusr1/.local/bin/nextflow
CFG=/data/home/tusr1/git/script/workflow/Genetics/nextflow.config
ROOT=/data/home/tusr1/git/script/workflow/Genetics
ROUTER="${ROOT}/subworkflows/local/entry/partial_router.nf"
OUT=/data1/dazheng_tusr1/vmap4.VCF.v1
JOB=test_plink
USER_DIR=/data/home/tusr1
HOME_DIR=/data/home/tusr1/01projects/vmap4
SRC_DIR=/data/home/tusr1/git/script/src
PUB="${OUT}/${JOB}"
PHENO="${PUB}/process/wap_f3_pheno/phenotype/wap_f3.pheno.tsv"
COMMON=test_wap_f3_common_refchr
EXON=test_wap_f3_exon
PCA="${PUB}/process/${COMMON}/assoc/pca/A.wap.pca.eigenvec"
export NXF_OFFLINE=true

common_flags=(
  -c "$CFG"
  --output_dir "$OUT"
  --job "$JOB"
  --user_dir "$USER_DIR"
  --home_dir "$HOME_DIR"
  --src_dir "$SRC_DIR"
)

echo "=== panel filter and WAP extract ==="
"$NXF" run -resume "${ROOT}/subworkflows/tmp/wap_f3_panel_extract.nf" \
  "${common_flags[@]}" \
  --mod "$EXON" \
  --main_raw_dir "${PUB}/process/main_raw"

echo "=== common GLM + GCTA, mean and BLUE ==="
covar_args=()
for trait in PH_M_cm_mean PH_M_cm_blue DTH_mean DTH_blue; do
  "$NXF" run "$ROUTER" \
    "${common_flags[@]}" \
    --partial_task assoc_wap \
    --mod "$COMMON" \
    --assoc_wap_pheno "$PHENO" \
    --assoc_wap_trait "$trait" \
    --assoc_wap_glm true \
    --assoc_wap_gcta true \
    "${covar_args[@]}"
  covar_args=(--assoc_wap_covar "$PCA")
done

echo "=== exon VEP ==="
"$NXF" run "$ROUTER" \
  "${common_flags[@]}" \
  --partial_task annotate_vep \
  --mod "$EXON" \
  --vep_from_mod "$EXON"

echo "=== exon variant sets ==="
"$NXF" run "$ROUTER" \
  "${common_flags[@]}" \
  --partial_task variant_sets \
  --mod "$EXON" \
  --variant_sets_from_mod "$EXON" \
  --variant_sets_names "plof_any,protein_altering_any,plof_rare_wap_le,protein_altering_rare_wap_le"

echo "=== exon burden, mean and BLUE ==="
for set_name in plof_any plof_rare_wap_le protein_altering_any protein_altering_rare_wap_le; do
  for trait in PH_M_cm_mean PH_M_cm_blue DTH_mean DTH_blue; do
    "$NXF" run "$ROUTER" \
      "${common_flags[@]}" \
      --partial_task assoc_wap \
      --mod "$EXON" \
      --assoc_wap_pheno "$PHENO" \
      --assoc_wap_trait "$trait" \
      --assoc_wap_burden true \
      --assoc_wap_burden_set "$set_name" \
      --assoc_wap_covar "$PCA"
  done
done

echo "=== mean versus BLUE comparison ==="
"$NXF" run "${ROOT}/subworkflows/tmp/wap_f3_mean_blue_compare.nf" \
  "${common_flags[@]}" \
  --mod test_pheno_process \
  --common_assoc_dir "${PUB}/process/${COMMON}/assoc" \
  --exon_assoc_dir "${PUB}/process/${EXON}/assoc"

echo "=== wap_f3 chain done ==="
