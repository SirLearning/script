# Wheat Atlas

The reference build is `wheat-atlas-right.html` in
`22popstruct.genome/34run_v4_tree_browser`. Open the file locally in a browser.
It embeds the sample metadata and ancestry matrices. Keep generated pages in
the run directory and treat them as data when sharing.

## Build and verify

Use the [popstruct environment](../environment_popstruct.yml) and Node.js
20 for verification. From a fresh numbered run directory in the same
population structure module, run

```bash
repo=/data/home/tusr1/git/script
conda run -n popstruct python -B "$repo/scripts/build_wheat_browser.py"
node "$repo/scripts/check_wheat_browser.cjs" wheat-atlas-right.html
```

The optional positional argument selects a new local HTML filename.
Existing files are protected. The checker uses a simulated DOM and canvas.
Run `python -m pytest tests/test_wheat_atlas.py` from the repository in
the stats environment for unit tests without the full export.

## Source and input contract

The [entry point](../scripts/build_wheat_browser.py) supplies run paths to
[`build_wheat_atlas`](../src/python/genetics/genomics/population/wheat_atlas.py).
The [offline template](../scripts/wheat_browser.html) contains the renderer.
The CLI expects the following siblings of the run directory.

| Override | Default input |
| --- | --- |
| `--metadata` | `16run_v3_meta_refresh/info/v3.4dtv.sample.popstruct.meta.tsv` |
| `--composites` | `20run_v4_composites` with Q matrices under `info/` and tip and country tables under `plots/k{5,10}/` |
| `--trees` | `31run_v4_tree_delivery/FastTree` with `{A,B,D}/full.nwk` |
| `--pca-dir` | `22run_v4_pca/info` with `{A,B,D}.pca.scores.tsv` and `{A,B,D}.pca.variance.tsv` |

The v4 CLI checks for 5,704 distinct samples. The [integration checker](../scripts/check_wheat_browser.cjs)
also asserts reference cohort counts. It checks all six panels, including
country fractions and the mapping between raw ancestry components and clusters.

## Display conventions

The original tree order must match the composite tips before rotation.
Each node orders its children by descending leaf count, with the smallest
sample ID in each subtree breaking ties. K5 and K10 share the same display
order. The displayed root is a drawing reference. Select a row to highlight
its path, ancestry, annotation strips and dominant Q sector. The legend
below the panels expands on demand.

The PCA panels follow the current subgenome and show both PC1-PC2 and PC1-PC3
views. Scores are matched to atlas samples by sample ID, so IDs missing from a
subgenome have no point there. Points use the same evolution classification
colours as the other panels. Selecting a sample (clicking a row or tree leaf)
highlights its PCA point with a ring. Explained-variance percentages use the
`variance_pct` column of the variance tables; the denominator is the sum of
the first 20 PC eigenvalues, not the total variance.

Country pies use normalized sums of Q. Missing modern anchors use polygon
interior points. Historical anchors are schematic. Yugoslavia and
Czechoslovakia are grouped under Europe, Soviet aliases under Eurasia.
Records without a country stay unplaced.

## World map

The offline map uses the Natural Earth 1:10m China point-of-view layer
[`ne_10m_admin_0_countries_chn`](https://github.com/nvkelso/natural-earth-vector/blob/master/geojson/ne_10m_admin_0_countries_chn.geojson).
The source SHA-256 is `a13bf5f310fde87bc0a5f994f8ce9bd706cc198d8ee37d221e61c2546b945372`.
Taiwan is part of the China geometry. The display resource omits Antarctica,
repairs Egypt with a zero-distance buffer, dissolves CH1 geometries, and
uses GEOS 3.12 coverage simplification (Visvalingam–Whyatt, tolerance 0.035
degrees) to keep neighboring polygons aligned. It retains ADMIN and NAME.
The viewer fills interior rings using the even-odd rule. The supplemental
area table colors additional map units for display only. The original
1:110m layer still supplies fallback pie anchors. This generalized research
map has no official map approval number.

## Nextflow integration

The publish entry point `workflow/Genetics/subworkflows/tmp/publish_v4_popstruct.nf`
runs `RUN_WHEAT_ATLAS` automatically for the complete v4 release when
`--composite_dir` is given. Set `--wheat_atlas_enabled false` to skip it.
Parameters defined in `workflow/Genetics/conf/base.config`:

| Parameter | Default | Purpose |
| --- | --- | --- |
| `wheat_atlas_enabled` | `true` | Enable the automatic v4 publish call. |
| `wheat_atlas_meta` | `null` | Override the metadata table; otherwise the sibling `16run_v3_meta_refresh/info/v3.4dtv.sample.popstruct.meta.tsv` under the composite directory's parent is used. |
| `wheat_atlas_pca_dir` | `null` | Override the PCA score and variance directory; otherwise the sibling `22run_v4_pca/info` under the composite directory's parent is used. |

The same workflow can be run alone through the router with
`--partial_task wheat_atlas`. Required parameters are `--output_dir`, `--job`,
`--mod`, `--user_dir`, `--tree_dir` and `--composite_dir`. It reads FastTree
`{A,B,D}.ml20k.support.nwk` trees, K5/K10 common-admixture Q tables, the
FastTree composite tip/country tables and `{A,B,D}.pca.scores.tsv` plus
`{A,B,D}.pca.variance.tsv` PCA tables (set `--wheat_atlas_pca_dir` to override
the default directory). The subworkflow explicitly stages all six PCA tables
into `pca/`. The `WHEAT_ATLAS` process uses 1 CPU and 3 GB, builds
`v4.4dtv.fasttree.wheat_atlas.html`, and publishes it under
`${output_dir}/${job}/stats/${mod}/interactive/`.
