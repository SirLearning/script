"""Reporting helpers for the sourmash k-mer taxonomic screen."""

import matplotlib

matplotlib.use("Agg")

import pandas as pd
import pytest

from genetics.genomics.sample.kmer_taxonomy import (
    assign_taxon_group,
    load_containment_table,
    load_gather_table,
    plot_explained_composition,
    plot_reference_containment,
    plot_top_containment,
    run_kmer_taxonomy_report,
    summarise_explained,
)

SEARCH_CSV = """similarity,md5,filename,name,query_filename,query_name,query_md5,ani
0.8421,aaa,/db/euk-plants.zip,GCF_018294505.1 IWGSC CS RefSeq v2.1 Triticum aestivum,query.sig,,qq,0.9966
0.5841,bbb,/db/euk-plants.zip,GCA_000576065.2 OnivRS2 Oryza nivara,query.sig,,qq,0.9895
0.2000,ccc,/db/euk-plants.zip,GCA_964417155.1 Carex acutiformis,query.sig,,qq,0.9700
"""

GATHER_CSV = """intersect_bp,f_orig_query,f_match,f_unique_to_query,average_abund,median_abund,std_abund,filename,name,md5,query_filename,query_name,query_md5
100000,0.5,0.01,0.4,1.0,1.0,0.0,/db/euk-plants.zip,GCF_018294505.1 Triticum aestivum,aaa,query.sig,,qq
50000,0.2,0.02,0.2,1.0,1.0,0.0,/db/euk-plants.zip,GCA_000576065.2 OnivRS2 Oryza nivara,bbb,query.sig,,qq
"""


def _write(tmp_path, name, text):
    path = tmp_path / name
    path.write_text(text)
    return path


def test_assign_taxon_group_splits_triticeae_from_rice():
    assert assign_taxon_group("GCF_018294505.1 IWGSC CS RefSeq v2.1 Triticum aestivum") == "Triticeae"
    assert assign_taxon_group("GCA_900231445.1 Svevo.v1 Triticum turgidum") == "Triticeae"
    assert assign_taxon_group("GCA_002575655.3 Aegilops tauschii") == "Triticeae"
    assert assign_taxon_group("GCA_000576065.2 OnivRS2 Oryza nivara") == "Oryza"
    assert assign_taxon_group("GCF_034140825.1 Japanese rice (Oryza sativa)") == "Oryza"
    # anything unrecognised must stay visibly "other" rather than be folded in
    assert assign_taxon_group("GCA_964417155.1 Carex acutiformis") == "other plants"


def test_load_containment_table_renames_similarity(tmp_path):
    path = _write(tmp_path, "search.csv", SEARCH_CSV)
    frame = load_containment_table(path, "p0255", "plants")
    assert list(frame.columns) == ["query", "database", "reference", "containment", "ani"]
    assert frame["query"].unique().tolist() == ["p0255"]
    assert frame["containment"].max() == pytest.approx(0.8421)
    assert frame["reference"].iloc[0].startswith("GCF_018294505.1")


def test_load_gather_table_derives_group(tmp_path):
    path = _write(tmp_path, "gather.csv", GATHER_CSV)
    frame = load_gather_table(path, "p0255", "plants")
    assert frame["f_unique_to_query"].sum() == pytest.approx(0.6)
    assert set(frame["group"]) == {"Triticeae", "Oryza"}


def test_summarise_explained_adds_unexplained_and_sums_to_one(tmp_path):
    rows = []
    for label, path in (("p0255", _write(tmp_path, "g1.csv", GATHER_CSV)),
                        ("ctrl", _write(tmp_path, "g2.csv", GATHER_CSV))):
        rows.append(load_gather_table(path, label, "plants"))
    gather = pd.concat(rows, ignore_index=True)

    wide = summarise_explained(gather)
    # groups present in the data, plus the unexplained tail; a group with no hits
    # (e.g. "other plants" here) must not be invented as a zero column
    assert {"Oryza", "Triticeae", "unexplained"} <= set(wide.columns)
    assert "other plants" not in wide.columns
    assert wide.sum(axis=1).round(6).tolist() == [1.0, 1.0]
    # 0.4 Triticeae + 0.2 Oryza explained, the rest is the unexplained tail
    assert wide.loc["p0255", "unexplained"] == pytest.approx(0.4)
    assert wide.loc["p0255", "Oryza"] == pytest.approx(0.2)


def test_summarise_explained_maps_non_plant_databases(tmp_path):
    plants = load_gather_table(_write(tmp_path, "g.csv", GATHER_CSV), "p0255", "plants")
    fungi = plants.assign(database="fungi")
    wide = summarise_explained(
        pd.concat([plants, fungi], ignore_index=True), {"fungi": "fungi"}
    )
    assert "fungi" in wide.columns
    assert wide["fungi"].iloc[0] == pytest.approx(0.6)


def test_plot_top_containment_writes_one_file_per_query(tmp_path):
    frame = pd.concat(
        [
            load_containment_table(_write(tmp_path, "s1.csv", SEARCH_CSV), "p0255", "plants"),
            load_containment_table(_write(tmp_path, "s2.csv", SEARCH_CSV), "ctrl", "plants"),
        ],
        ignore_index=True,
    )
    written = plot_top_containment(frame, tmp_path / "kmer_taxonomy", top_n=3)
    assert len(written) == 2
    assert all(path.exists() and path.stat().st_size > 0 for path in written)


def test_plot_explained_composition_and_reference_bars(tmp_path):
    gather = load_gather_table(_write(tmp_path, "g.csv", GATHER_CSV), "p0255", "plants")
    composition = summarise_explained(gather)
    composition_plot = plot_explained_composition(composition, tmp_path / "kmer_taxonomy")
    assert composition_plot is not None and composition_plot.exists()

    ref = pd.DataFrame(
        {"query": ["p0255", "ctrl"], "reference": ["wheat", "wheat"],
         "containment": [0.0013, 0.8469], "ani": [0.878, 0.9967]}
    )
    ref_plot = plot_reference_containment(ref, tmp_path / "kmer_taxonomy")
    assert ref_plot is not None and ref_plot.exists()


def test_run_kmer_taxonomy_report_end_to_end(tmp_path):
    search = _write(
        tmp_path,
        "search.manifest.tsv",
        "label\tdatabase\tpath\n"
        f"p0255\tplants\t{_write(tmp_path, 'a.search.csv', SEARCH_CSV)}\n",
    )
    gather = _write(
        tmp_path,
        "gather.manifest.tsv",
        "label\tdatabase\tpath\n"
        f"p0255\tplants\t{_write(tmp_path, 'a.gather.csv', GATHER_CSV)}\n",
    )
    reference = _write(
        tmp_path,
        "reference.manifest.tsv",
        "label\treference\tpath\n"
        f"p0255\tTriticum aestivum\t{_write(tmp_path, 'a.ref.csv', SEARCH_CSV)}\n",
    )

    result = run_kmer_taxonomy_report(
        search,
        gather,
        tmp_path / "kmer_taxonomy",
        reference_manifest=reference,
        top_n=3,
    )

    assert result["containment"].endswith("kmer_taxonomy.containment.tsv")
    assert result["reference_containment"].endswith(
        "kmer_taxonomy.reference_containment.tsv"
    )
    assert len(result["plots"]) == 3
    # the explained table keeps its sample label as a column
    explained = pd.read_csv(result["explained"], sep="\t")
    assert explained["query"].tolist() == ["p0255"]


def test_empty_sourmash_output_is_no_hits_not_an_error(tmp_path):
    """sourmash writes a zero-byte file when nothing passes the threshold."""
    empty = tmp_path / "empty.csv"
    empty.write_text("")
    assert load_containment_table(empty, "q", "fungi").empty
    assert load_gather_table(empty, "q", "fungi").empty
    # and the composition figure must still work when one database has no hits
    gather = load_gather_table(_write(tmp_path, "g.csv", GATHER_CSV), "q", "plants")
    composition = summarise_explained(gather)
    assert plot_explained_composition(composition, tmp_path / "kmer_taxonomy").exists()
