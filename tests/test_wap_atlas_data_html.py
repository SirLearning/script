"""Tests for WAP Association Atlas template injection."""

from __future__ import annotations

import base64
import gzip
import hashlib
import importlib.util
import json
import subprocess
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
SCRIPT = REPO / "scripts/wap_atlas_data_html.py"
SPEC = importlib.util.spec_from_file_location("wap_atlas_data_html", SCRIPT)
HTML = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(HTML)

TEMPLATE = """<!doctype html>
<script>
/*__WAP_TILES__*/
</script>
<script>
/*__WAP_DATA__*/
</script>
<script>
const WapData = window.WapData;
</script>
"""


def test_render_injects_tiles_and_data_in_order():
    html = HTML.render_atlas_html(
        TEMPLATE,
        'window.WapTiles = {attach() {}, query() {}};',
        'window.WapData = {load() {}, points() {}};',
    )
    assert "/*__WAP_" not in html
    assert html.index("window.WapTiles") < html.index("window.WapData")
    assert "const WapData = window.WapData;" in html
    assert html.count("window.WapData = {load()") == 1


@pytest.mark.parametrize(
    ("template", "message"),
    [
        (TEMPLATE.replace("/*__WAP_TILES__*/", ""), "tiles marker"),
        (TEMPLATE.replace("/*__WAP_DATA__*/", ""), "data marker"),
        (TEMPLATE.replace("/*__WAP_TILES__*/", "/*__WAP_TILES__*//*__WAP_TILES__*/"), "tiles marker"),
        (TEMPLATE.replace("/*__WAP_DATA__*/", "/*__WAP_DATA__*//*__WAP_DATA__*/"), "data marker"),
        (
            TEMPLATE.replace("/*__WAP_TILES__*/", "DATA_TMP")
            .replace("/*__WAP_DATA__*/", "/*__WAP_TILES__*/")
            .replace("DATA_TMP", "/*__WAP_DATA__*/"),
            "before",
        ),
    ],
)
def test_render_rejects_bad_markers(template, message):
    with pytest.raises(HTML.WapAtlasHtmlError, match=message):
        HTML.render_atlas_html(template, "TILES", "DATA")


@pytest.mark.parametrize("field", ("tiles", "data"))
def test_render_rejects_script_end_tag(field):
    args = {"tiles": "TILES", "data": "DATA"}
    args[field] = "console.log('</script>');"
    with pytest.raises(HTML.WapAtlasHtmlError, match="script end tag"):
        HTML.render_atlas_html(TEMPLATE, args["tiles"], args["data"])


def test_cli_writes_new_html_and_refuses_overwrite(tmp_path):
    template = tmp_path / "template.html"
    tiles = tmp_path / "tiles.js"
    data = tmp_path / "data.js"
    target = tmp_path / "WAP_Atlas.html"
    template.write_text(TEMPLATE, encoding="utf-8")
    tiles.write_text("TILES", encoding="utf-8")
    data.write_text("DATA", encoding="utf-8")
    command = [
        sys.executable,
        str(SCRIPT),
        "--template", str(template),
        "--tiles-js", str(tiles),
        "--data-js", str(data),
        "--output-html", str(target),
    ]
    first = subprocess.run(command, cwd=str(REPO), text=True, capture_output=True, check=False)
    assert first.returncode == 0, first.stderr
    report = json.loads(first.stdout)
    assert report["output_html"] == str(target)
    assert report["bytes"] == target.stat().st_size
    assert target.read_text(encoding="utf-8") == HTML.render_atlas_html(TEMPLATE, "TILES", "DATA")
    assert "window.WapClones" not in target.read_text(encoding="utf-8")
    second = subprocess.run(command, cwd=str(REPO), text=True, capture_output=True, check=False)
    assert second.returncode != 0
    assert "Refusing to overwrite" in second.stderr
    assert target.read_text(encoding="utf-8") == HTML.render_atlas_html(TEMPLATE, "TILES", "DATA")


WAP_COLUMNS = (
    "phenotype_slug",
    "variable_name",
    "match_level",
    "matched_text",
    "gene",
    "phenotype",
    "evidence",
    "doi",
    "source_sheet",
    "source_row",
    "chromosome",
    "arm",
    "region",
    "gene_id",
    "assembly",
    "start_bp",
    "end_bp",
    "interval_type",
    "location_status",
    "location_source",
    "location_note",
)
ARCH_COLUMNS = (
    "category",
    "relevance",
    "gene",
    "phenotype",
    "evidence",
    "doi",
    "source_sheet",
    "source_row",
    "chromosome",
    "arm",
    "region",
    "gene_id",
    "assembly",
    "start_bp",
    "end_bp",
    "interval_type",
    "location_status",
    "location_source",
    "location_note",
)
REAL_CLONE_DIR = REPO / "src/resource/tmp/clone_gene"
REAL_WAP = REAL_CLONE_DIR / "wap_phenotype_clone_genes.tsv"
REAL_ARCH = REAL_CLONE_DIR / "plant_architecture_clone_genes.tsv"
REAL_META = Path(
    "/data/home/tusr1/01projects/vmap4/20stats.genome/63run_wap_atlas_data/"
    "full_qa/meta.json"
)


def write_tsv(path, columns, rows):
    lines = ["\t".join(columns)]
    for row in rows:
        lines.append("\t".join(row.get(column, "") for column in columns))
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def run_html_cli(template, tiles, data, target, *extra):
    command = [
        sys.executable,
        str(SCRIPT),
        "--template", str(template),
        "--tiles-js", str(tiles),
        "--data-js", str(data),
        "--output-html", str(target),
        *extra,
    ]
    return subprocess.run(command, cwd=str(REPO), text=True, capture_output=True, check=False)


def test_extract_traes_gene_ids_preserves_whole_ids_and_punctuation():
    text = (
        "TraesCS4B02G043100；TraesCS4D02G040400，"
        "TraesCS2A02G116900（WFZP-A；D拷贝编号待核实）；"
        "TraesCS5A01G102000；TraesCS5B02G164200LC；"
        "TraesCS5B03G1243200.1；v2.1: TraesCSU03G0022100"
    )
    assert HTML.extract_traes_gene_ids(text) == [
        "TraesCS4B02G043100",
        "TraesCS4D02G040400",
        "TraesCS2A02G116900",
        "TraesCS5A01G102000",
        "TraesCS5B02G164200LC",
        "TraesCS5B03G1243200.1",
        "TraesCSU03G0022100",
    ]
    assert HTML.extract_traes_gene_ids("TraesCS1A01G000100；TraesCS2B03G000200LC") == [
        "TraesCS1A01G000100",
        "TraesCS2B03G000200LC",
    ]
    assert HTML.extract_traes_gene_ids("XTraesCS1A02G000100 TraesCS1A02G000100XYZ") == []


def test_build_clone_index_contract_fields_and_sources(tmp_path):
    wap = tmp_path / "wap.tsv"
    architecture = tmp_path / "architecture.tsv"
    write_tsv(wap, WAP_COLUMNS, [
        {
            "phenotype_slug": "plant_height",
            "match_level": "text_match",
            "gene": "Rht-B1, Rht-D1",
            "phenotype": "Plant height",
            "doi": "doi:10.1038/22307",
            "source_sheet": "S1:Func",
            "source_row": "18",
            "gene_id": "TraesCS4B02G043100；TraesCS4D02G040400",
        },
        {
            "phenotype_slug": "anthesis_date",
            "match_level": "proxy",
            "gene": "TaProxy",
            "phenotype": "Flowering",
            "doi": "doi:proxy",
            "source_sheet": "S1:Proxy",
            "source_row": "23",
            "gene_id": "TraesCS1A01G000100",
        },
        {
            "phenotype_slug": "days_to_anthesis",
            "match_level": "derived_trait_proxy",
            "gene": "TaDerived",
            "phenotype": "Flowering response",
            "doi": "doi:derived",
            "source_sheet": "S1:Derived",
            "source_row": "29",
            "gene_id": "TraesCS1A03G000200LC",
        },
        {
            "phenotype_slug": "unmapped",
            "match_level": "text_match",
            "gene": "TaNoId",
            "phenotype": "No identifier",
            "doi": "doi:none",
            "source_sheet": "S1:NoId",
            "source_row": "30",
            "gene_id": "",
        },
    ])
    write_tsv(architecture, ARCH_COLUMNS, [
        {
            "category": "株高与节间伸长",
            "relevance": "直接表型",
            "gene": "Rht-B1, Rht-D1",
            "phenotype": "Plant height",
            "evidence": "植株内功能验证（物种见Validated in）",
            "location_note": "原行含两个独立基因，未合并成单一位置。",
            "doi": "doi:arch",
            "source_sheet": "S2:Func",
            "source_row": "18",
            "gene_id": "TraesCS4B02G043100；TraesCS4D02G040400",
        },
        {
            "category": "产量与脱粒",
            "relevance": "直接表型",
            "gene": "Q",
            "phenotype": "Threshing character",
            "evidence": "无功能验证",
            "location_note": "测试位置注记",
            "doi": "doi:q",
            "source_sheet": "S2:Q",
            "source_row": "31",
            "gene_id": "TraesCS5A02G473800",
        },
        {
            "gene": "TaArchNoId",
            "phenotype": "No identifier",
            "doi": "doi:arch-none",
            "source_sheet": "S2:NoId",
            "source_row": "32",
            "gene_id": "",
        },
    ])
    clones = HTML.build_clone_index(wap, architecture)
    rht = "TraesCS4B02G043100"
    rht_d = "TraesCS4D02G040400"
    proxy = "TraesCS1A01G000100"
    derived = "TraesCS1A03G000200LC"
    q = "TraesCS5A02G473800"

    assert set(clones) == {rht, rht_d, proxy, derived, q}
    assert all(isinstance(records, list) for records in clones.values())
    assert "caution" not in clones[rht][0]
    assert "category" not in clones[rht][0]
    assert "location_note" not in clones[rht][0]
    assert "Rht-B1, Rht-D1" not in clones
    assert "TaNoId" not in clones
    assert "TaArchNoId" not in clones
    assert clones[rht] == [
        {
            "gene": "Rht-B1, Rht-D1",
            "phenotype": "Plant height",
            "source": "WAP",
            "trait": "plant_height",
            "match": "text_match",
            "doi": "doi:10.1038/22307",
            "sheet": "S1:Func",
            "row": "18",
            "ids": [rht, rht_d],
        },
        {
            "gene": "Rht-B1, Rht-D1",
            "phenotype": "Plant height",
            "source": "Architecture",
            "trait": "",
            "match": "",
            "doi": "doi:arch",
            "sheet": "S2:Func",
            "row": "18",
            "ids": [rht, rht_d],
            "category": "株高与节间伸长",
            "relevance": "直接表型",
            "evidence": "植株内功能验证（物种见Validated in）",
            "location_note": "原行含两个独立基因，未合并成单一位置。",
        },
    ]
    assert clones[rht_d] == clones[rht]
    assert clones[proxy] == [
        {
            "gene": "TaProxy",
            "phenotype": "Flowering",
            "source": "WAP",
            "trait": "anthesis_date",
            "match": "proxy",
            "doi": "doi:proxy",
            "sheet": "S1:Proxy",
            "row": "23",
            "ids": [proxy],
        }
    ]
    assert clones[derived] == [
        {
            "gene": "TaDerived",
            "phenotype": "Flowering response",
            "source": "WAP",
            "trait": "days_to_anthesis",
            "match": "derived_trait_proxy",
            "doi": "doi:derived",
            "sheet": "S1:Derived",
            "row": "29",
            "ids": [derived],
        }
    ]
    assert clones[q] == [
        {
            "gene": "Q",
            "phenotype": "Threshing character",
            "source": "Architecture",
            "trait": "",
            "match": "",
            "doi": "doi:q",
            "sheet": "S2:Q",
            "row": "31",
            "ids": [q],
            "category": "产量与脱粒",
            "relevance": "直接表型",
            "evidence": "无功能验证",
            "location_note": "测试位置注记",
        }
    ]


def test_build_clone_index_preserves_raw_match_and_adds_optional_cautions(tmp_path):
    wap = tmp_path / "wap.tsv"
    architecture = tmp_path / "architecture.tsv"
    write_tsv(wap, WAP_COLUMNS, [
        {
            "phenotype_slug": "thousand_grain_weight",
            "match_level": "proxy",
            "gene": "TraesCS4B02G376400",
            "phenotype": "Grain weight and size",
            "doi": "doi:caution",
            "source_sheet": "S1:No Functional Validation",
            "source_row": "261",
            "location_status": "chromosome_from_source_gene_id",
            "gene_id": "TraesCS4B02G376400",
        },
    ])
    write_tsv(architecture, ARCH_COLUMNS, [
        {
            "category": "细胞壁/木质素",
            "relevance": "间接候选",
            "gene": "TaMYB4",
            "phenotype": "Reduced lignin",
            "evidence": "植株内功能验证（物种见Validated in）",
            "location_note": "2025后续TaMYB4-1A记录；与2011克隆序列同一性尚待序列复核。",
            "doi": "doi:uncertain",
            "source_sheet": "Func. Val._In-planta",
            "source_row": "55",
            "location_status": "后续同名位点；原条目映射待复核",
            "gene_id": "TraesCS1A02G155300",
        },
    ])
    clones = HTML.build_clone_index(wap, architecture)
    assert clones["TraesCS4B02G376400"] == [
        {
            "gene": "TraesCS4B02G376400",
            "phenotype": "Grain weight and size",
            "source": "WAP",
            "trait": "thousand_grain_weight",
            "match": "proxy",
            "doi": "doi:caution",
            "sheet": "S1:No Functional Validation",
            "row": "261",
            "ids": ["TraesCS4B02G376400"],
            "caution": "No functional validation",
        }
    ]
    assert clones["TraesCS1A02G155300"] == [
        {
            "gene": "TaMYB4",
            "phenotype": "Reduced lignin",
            "source": "Architecture",
            "trait": "",
            "match": "",
            "doi": "doi:uncertain",
            "sheet": "Func. Val._In-planta",
            "row": "55",
            "ids": ["TraesCS1A02G155300"],
            "category": "细胞壁/木质素",
            "relevance": "间接候选",
            "evidence": "植株内功能验证（物种见Validated in）",
            "location_note": "2025后续TaMYB4-1A记录；与2011克隆序列同一性尚待序列复核。",
            "caution": "Original mapping uncertain",
        }
    ]


def test_render_prepends_safe_clone_json_only_when_requested():
    clones = {
        "TraesCS1A02G000100": [
            {
                "gene": "<script>alert(1)</script>",
                "phenotype": "line\u2028separator\u2029",
                "source": "WAP",
                "trait": "plant_height",
                "match": "text_match",
                "doi": "</script><!--",
                "sheet": "S1",
                "row": "1",
                "ids": ["TraesCS1A02G000100"],
            }
        ]
    }
    prelude = HTML.clone_prelude(clones)
    assert prelude.startswith("window.WapClones = ")
    assert prelude.endswith(";\n")
    payload = prelude.removeprefix("window.WapClones = ").removesuffix(";\n")
    assert json.loads(payload) == clones
    assert "<" not in payload
    assert ">" not in payload
    assert "</script" not in payload.lower()
    assert "\u2028" not in payload
    assert "\u2029" not in payload

    legacy = HTML.render_atlas_html(TEMPLATE, "TILES", "DATA")
    assert "WapClones" not in legacy
    rendered = HTML.render_atlas_html(TEMPLATE, "TILES", "DATA", clones=clones)
    assert HTML.clone_prelude(clones) + "DATA" in rendered
    assert rendered.count("<script>") == TEMPLATE.count("<script>")


def test_cli_clone_wap_alone_is_rejected(tmp_path):
    template = tmp_path / "template.html"
    tiles = tmp_path / "tiles.js"
    data = tmp_path / "data.js"
    target = tmp_path / "WAP_Atlas.html"
    wap = tmp_path / "wap.tsv"
    template.write_text(TEMPLATE, encoding="utf-8")
    tiles.write_text("TILES", encoding="utf-8")
    data.write_text("DATA", encoding="utf-8")
    write_tsv(wap, WAP_COLUMNS, [
        {
            "phenotype_slug": "plant_height",
            "match_level": "text_match",
            "gene": "Rht-B1, Rht-D1",
            "phenotype": "Plant height",
            "doi": "doi:test",
            "source_sheet": "S1",
            "source_row": "18",
            "gene_id": "TraesCS4B02G043100；TraesCS4D02G040400",
        }
    ])
    result = run_html_cli(template, tiles, data, target, "--clone-wap", str(wap))
    assert result.returncode != 0
    assert "--clone-wap requires --clone-architecture" in result.stderr
    assert not target.exists()


def test_cli_injects_clone_payload_when_both_flags_given(tmp_path):
    template = tmp_path / "template.html"
    tiles = tmp_path / "tiles.js"
    data = tmp_path / "data.js"
    target = tmp_path / "WAP_Atlas.html"
    wap = tmp_path / "wap.tsv"
    architecture = tmp_path / "architecture.tsv"
    template.write_text(TEMPLATE, encoding="utf-8")
    tiles.write_text("TILES", encoding="utf-8")
    data.write_text("DATA", encoding="utf-8")
    write_tsv(wap, WAP_COLUMNS, [
        {
            "phenotype_slug": "plant_height",
            "match_level": "text_match",
            "gene": "Rht-B1, Rht-D1",
            "phenotype": "Plant height",
            "doi": "doi:wap",
            "source_sheet": "S1",
            "source_row": "18",
            "gene_id": "TraesCS4B02G043100；TraesCS4D02G040400",
        }
    ])
    write_tsv(architecture, ARCH_COLUMNS, [
        {
            "gene": "Rht-B1, Rht-D1",
            "phenotype": "Plant height",
            "doi": "doi:architecture",
            "source_sheet": "S2",
            "source_row": "18",
            "gene_id": "TraesCS4B02G043100；TraesCS4D02G040400",
        }
    ])
    result = run_html_cli(
        template,
        tiles,
        data,
        target,
        "--clone-wap", str(wap),
        "--clone-architecture", str(architecture),
    )
    assert result.returncode == 0, result.stderr
    html = target.read_text(encoding="utf-8")
    assert "window.WapClones = " in html
    assert html.count("window.WapClones") == 1
    assert html.count("<script>") == TEMPLATE.count("<script>")
    assert '"source":"WAP"' in html
    assert '"source":"Architecture"' in html
    prefix = "window.WapClones = "
    start = html.index(prefix) + len(prefix)
    payload, _ = json.JSONDecoder().raw_decode(html[start:])
    assert payload == HTML.build_clone_index(wap, architecture)
    assert html.index("window.WapClones") < html.index("DATA")


def test_cli_clone_architecture_alone_injects_architecture_only(tmp_path):
    template = tmp_path / "template.html"
    tiles = tmp_path / "tiles.js"
    data = tmp_path / "data.js"
    target = tmp_path / "WAP_Atlas.html"
    architecture = tmp_path / "architecture.tsv"
    template.write_text(TEMPLATE, encoding="utf-8")
    tiles.write_text("TILES", encoding="utf-8")
    data.write_text("DATA", encoding="utf-8")
    write_tsv(architecture, ARCH_COLUMNS, [
        {
            "category": "株高与节间伸长",
            "relevance": "直接表型",
            "gene": "Rht-B1, Rht-D1",
            "phenotype": "Plant height",
            "evidence": "植株内功能验证（物种见Validated in）",
            "location_note": "原行含两个独立基因，未合并成单一位置。",
            "doi": "doi:architecture",
            "source_sheet": "S2",
            "source_row": "18",
            "gene_id": "TraesCS4B02G043100；TraesCS4D02G040400",
        }
    ])
    result = run_html_cli(
        template, tiles, data, target, "--clone-architecture", str(architecture)
    )
    assert result.returncode == 0, result.stderr
    html = target.read_text(encoding="utf-8")
    assert "window.WapClones = " in html
    assert html.count("window.WapClones") == 1
    assert html.count("<script>") == TEMPLATE.count("<script>")
    assert '"source":"Architecture"' in html
    assert '"source":"WAP"' not in html
    prefix = "window.WapClones = "
    start = html.index(prefix) + len(prefix)
    payload, _ = json.JSONDecoder().raw_decode(html[start:])
    assert payload == HTML.build_clone_index(architecture_path=architecture)
    assert html.index("window.WapClones") < html.index("DATA")


@pytest.mark.skipif(
    not (REAL_WAP.exists() and REAL_ARCH.exists() and REAL_META.exists()),
    reason="real clone inputs or meta.json are unavailable",
)
def test_real_clone_ids_map_exactly_to_meta_genes():
    clones = HTML.build_clone_index(REAL_WAP, REAL_ARCH)
    meta = json.loads(REAL_META.read_text(encoding="utf-8"))
    meta_ids = {
        entry[0]
        for entries in meta["genes"].values()
        for entry in entries
    }
    mapped = sorted(set(clones) & meta_ids)
    assert len(meta_ids) == 83184
    assert len(mapped) == 44
    assert "TraesCS4B02G043100" in mapped
    assert "TraesCS4D02G040400" in mapped

    example = clones["TraesCS4B02G043100"]
    assert [entry["source"] for entry in example] == ["WAP", "Architecture"]
    assert example[0]["gene"] == "Rht-B1, Rht-D1"
    assert example[0]["phenotype"] == "Plant height"
    assert example[0]["trait"] == "plant_height"
    assert example[0]["match"] == "text_match"
    assert example[0]["ids"] == ["TraesCS4B02G043100", "TraesCS4D02G040400"]
    assert example[0]["doi"] == (
        "doi.org/10.1038/22307, 10.1186/s12864-021-07367-x, "
        "10.1093/plphys/kiad636"
    )
    assert example[0]["sheet"] == "S1:Func. Val._In-planta"
    assert example[0]["row"] == "18"
    assert example[1]["source"] == "Architecture"
    assert example[1]["trait"] == ""
    assert example[1]["match"] == ""
    assert example[1]["category"] == "株高与节间伸长"
    assert example[1]["relevance"] == "直接表型"
    assert example[1]["evidence"] == "植株内功能验证（物种见Validated in）"
    assert example[1]["location_note"] == "原行含两个独立基因，未合并成单一位置。"
    assert "caution" not in example[1]

    assert len(clones) == 61
    assert len(set(clones) - meta_ids) == 17
    matches = {record["match"] for records in clones.values() for record in records}
    assert {"text_match", "proxy", "derived_trait_proxy"} <= matches
    assert "proxy_match" not in matches
    assert clones["TraesCS4B02G376400"][0]["match"] == "proxy"
    assert clones["TraesCS4B02G376400"][0]["caution"] == "No functional validation"
    assert clones["TraesCS1A02G155300"][0]["match"] == ""
    assert clones["TraesCS1A02G155300"][0]["caution"] == "Original mapping uncertain"


@pytest.mark.skipif(
    not (REAL_ARCH.exists() and REAL_META.exists()),
    reason="real architecture input or meta.json are unavailable",
)
def test_real_architecture_only_ids_intersect_meta_genes():
    clones = HTML.build_clone_index(architecture_path=REAL_ARCH)
    meta = json.loads(REAL_META.read_text(encoding="utf-8"))
    meta_ids = {
        entry[0]
        for entries in meta["genes"].values()
        for entry in entries
    }
    mapped = sorted(set(clones) & meta_ids)
    assert len(meta_ids) == 83184
    assert len(clones) == 60
    assert len(mapped) == 43
    assert "TraesCS4B02G043100" in mapped
    assert "TraesCS4D02G040400" in mapped
    assert "TraesCS4B02G376400" not in clones

    rht = clones["TraesCS4B02G043100"]
    assert len(rht) == 1
    assert rht[0]["gene"] == "Rht-B1, Rht-D1"
    assert rht[0]["phenotype"] == "Plant height"
    assert rht[0]["source"] == "Architecture"
    assert rht[0]["category"] == "株高与节间伸长"
    assert rht[0]["relevance"] == "直接表型"
    assert rht[0]["evidence"] == "植株内功能验证（物种见Validated in）"
    assert rht[0]["trait"] == ""
    assert rht[0]["match"] == ""
    assert rht[0]["sheet"] == "Func. Val._In-planta"
    assert rht[0]["row"] == "18"
    assert rht[0]["ids"] == ["TraesCS4B02G043100", "TraesCS4D02G040400"]
    assert rht[0]["location_note"] == "原行含两个独立基因，未合并成单一位置。"
    assert "caution" not in rht[0]

    expb1 = clones["TraesCS5D03G0208600"]
    assert len(expb1) == 1
    assert expb1[0]["gene"] == "TaEXPB1"
    assert expb1[0]["category"] == "细胞壁伸展"
    assert expb1[0]["relevance"] == "间接候选"
    assert expb1[0]["evidence"] == "无功能验证"
    assert expb1[0]["sheet"] == "No Functional Validation"
    assert expb1[0]["match"] == ""
    assert expb1[0]["caution"] == "No functional validation"
    assert expb1[0]["location_note"] == (
        "NCBI记录明确列beta-expansin TaEXPB1为名称，并关联2006原文；"
        "未将TaEXPB2合并进来。"
    )

    assert clones["TraesCS1A02G155300"][0]["caution"] == "Original mapping uncertain"


ALL_TRAITS_LOCUS_COLUMNS = (
    "source_sheet",
    "source_row",
    "gene_id",
    "gene",
    "mapped_name",
    "category",
    "phenotype",
    "evidence",
    "validated_in",
    "doi",
    "location_status",
    "seqid",
    "start_bp",
    "end_bp",
    "strand",
)
ALL_TRAITS_INTERVAL_COLUMNS = (
    "gene_id",
    "seqid",
    "start_bp",
    "end_bp",
    "strand",
    "model_confidence",
)


def test_build_all_traits_index_contract_and_cautions(tmp_path):
    loci = tmp_path / "wheat_gene_loci.tsv"
    intervals = tmp_path / "cs10_v11_anchored_gene_intervals.tsv"
    write_tsv(loci, ALL_TRAITS_LOCUS_COLUMNS, [
        {
            "source_sheet": "S1:Func. Val._In-planta",
            "source_row": "18",
            "gene_id": "TraesCS4B02G043100",
            "gene": "Rht-B1, Rht-D1",
            "mapped_name": "Rht-B1",
            "category": "Morphology and domestication",
            "phenotype": "Plant height",
            "evidence": "in_planta",
            "validated_in": "Wheat",
            "doi": "10.1038/22307",
            "location_status": "literature_model",
            "seqid": "chr4B",
            "start_bp": "30861268",
            "end_bp": "30863723",
            "strand": "+",
        },
        {
            "source_sheet": "S1:Func. Val._In-planta",
            "source_row": "55",
            "gene_id": "TraesCS1A02G155300",
            "gene": "TaMYB4",
            "mapped_name": "",
            "category": "Morphology and domestication",
            "phenotype": "Reduced lignin",
            "evidence": "in_planta",
            "validated_in": "Tobacco",
            "doi": "10.1016/j.biochi.2011.04.012",
            "location_status": "symbol_candidate",
            "seqid": "chr1A",
            "start_bp": "272983850",
            "end_bp": "272985600",
            "strand": "-",
        },
        {
            "source_sheet": "S1:No Functional Validation",
            "source_row": "35",
            "gene_id": "TraesCS5D03G0208600",
            "gene": "TaEXPB1",
            "mapped_name": "",
            "category": "Physiology and metabolic processes",
            "phenotype": "Cell wall extension",
            "evidence": "no_functional_validation",
            "validated_in": "",
            "doi": "10.1007/s00709-006-0176-0",
            "location_status": "literature_model",
            "seqid": "chr5D",
            "start_bp": "91405168",
            "end_bp": "91407864",
            "strand": "-",
        },
    ])
    write_tsv(intervals, ALL_TRAITS_INTERVAL_COLUMNS, [
        {
            "gene_id": "TraesCS4B02G043100",
            "seqid": "chr4B",
            "start_bp": "30861268",
            "end_bp": "30863723",
            "strand": "+",
            "model_confidence": "HC",
        },
        {
            "gene_id": "TraesCS1A02G155300",
            "seqid": "chr1A",
            "start_bp": "272983850",
            "end_bp": "272985600",
            "strand": "-",
            "model_confidence": "HC",
        },
        {
            "gene_id": "TraesCS5D03G0208600",
            "seqid": "chr5D",
            "start_bp": "91405168",
            "end_bp": "91407864",
            "strand": "-",
            "model_confidence": "HC",
        },
    ])
    index = HTML.build_all_traits_index(loci, intervals)
    assert index == {
        "TraesCS4B02G043100": [
            {
                "source": "AllTraits",
                "gene": "Rht-B1, Rht-D1",
                "mapped_name": "Rht-B1",
                "category": "Morphology and domestication",
                "phenotype": "Plant height",
                "evidence": "in_planta",
                "validated_in": "Wheat",
                "doi": "10.1038/22307",
                "sheet": "S1:Func. Val._In-planta",
                "row": "18",
                "location_status": "literature_model",
                "model_confidence": "HC",
                "chrom": "chr4B",
                "start": 30861268,
                "end": 30863723,
                "strand": "+",
                "caution": "",
            }
        ],
        "TraesCS1A02G155300": [
            {
                "source": "AllTraits",
                "gene": "TaMYB4",
                "mapped_name": "",
                "category": "Morphology and domestication",
                "phenotype": "Reduced lignin",
                "evidence": "in_planta",
                "validated_in": "Tobacco",
                "doi": "10.1016/j.biochi.2011.04.012",
                "sheet": "S1:Func. Val._In-planta",
                "row": "55",
                "location_status": "symbol_candidate",
                "model_confidence": "HC",
                "chrom": "chr1A",
                "start": 272983850,
                "end": 272985600,
                "strand": "-",
                "caution": "symbol_candidate",
            }
        ],
        "TraesCS5D03G0208600": [
            {
                "source": "AllTraits",
                "gene": "TaEXPB1",
                "mapped_name": "",
                "category": "Physiology and metabolic processes",
                "phenotype": "Cell wall extension",
                "evidence": "no_functional_validation",
                "validated_in": "",
                "doi": "10.1007/s00709-006-0176-0",
                "sheet": "S1:No Functional Validation",
                "row": "35",
                "location_status": "literature_model",
                "model_confidence": "HC",
                "chrom": "chr5D",
                "start": 91405168,
                "end": 91407864,
                "strand": "-",
                "caution": "no_functional_validation",
            }
        ],
    }


def test_burden_prelude_filters_files_and_roundtrips_gzip(tmp_path):
    data_dir = tmp_path / "data"
    data_dir.mkdir()
    raw_files = {
        "alpha.bc": b"\x00\x01alpha\xff",
        "beta.genes.tsv": b"gene\tstart\nTraesCS1A02G000100\t1\n",
        "danger<>.bc": b"<script>alert(1)</script>\x00",
    }
    for name, raw in raw_files.items():
        (data_dir / name).write_bytes(raw)
    (data_dir / "gamma.tsv").write_bytes(b"excluded")
    (data_dir / "delta.ld").write_bytes(b"excluded")
    (data_dir / "zeta.bc.tmp").write_bytes(b"excluded")
    (data_dir / "subdir.bc").mkdir()
    (data_dir / "nested").mkdir()
    (data_dir / "nested" / "epsilon.bc").write_bytes(b"excluded")
    prelude = HTML.burden_prelude(data_dir)
    assert prelude.startswith("window.WapBurdenFiles = ")
    assert prelude.endswith(";\n")
    payload_text = prelude.removeprefix("window.WapBurdenFiles = ").removesuffix(";\n")
    payload = json.loads(payload_text)
    assert set(payload) == set(raw_files)
    assert "<" not in payload_text
    assert ">" not in payload_text
    for name, raw in raw_files.items():
        compressed = base64.b64decode(payload[name], validate=True)
        assert compressed[4:8] == b"\x00\x00\x00\x00"
        assert gzip.decompress(compressed) == raw
    assert HTML.burden_prelude(data_dir) == prelude
    assert "gamma.tsv" not in payload
    assert "delta.ld" not in payload
    assert "zeta.bc.tmp" not in payload
    assert "epsilon.bc" not in payload


def expected_burden_names():
    return sorted(
        f"chr{number}{subgenome}.{mask}.{threshold}{suffix}"
        for number in range(1, 8)
        for subgenome in "ABD"
        for mask in ("plof", "protein")
        for threshold in ("1965", "1980", "1981")
        for suffix in (".bc", ".genes.tsv")
    )


def make_burden_manifest_fixture(
    tmp_path, *, omit=None, add_extra=False, symlink_name=None
):
    data_dir = tmp_path / "data"
    data_dir.mkdir()
    manifest = tmp_path / "full_outputs.sha256"
    lines = []
    raw_by_name = {}
    for index, name in enumerate(expected_burden_names()):
        raw = f"{index}:{name}\n".encode("utf-8") + bytes([index % 256])
        raw_by_name[name] = raw
        if name != omit:
            if name == symlink_name:
                target = data_dir / "payload-target.bin"
                target.write_bytes(raw)
                (data_dir / name).symlink_to(target)
            else:
                (data_dir / name).write_bytes(raw)
        lines.append(f"{hashlib.sha256(raw).hexdigest()}  {name}")
    if add_extra:
        (data_dir / "chr1A.plof.1962.bc").write_bytes(b"unexpected")
    manifest.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return data_dir, manifest, raw_by_name


def test_burden_prelude_manifest_validates_exact_files(tmp_path):
    data_dir, manifest, raw_by_name = make_burden_manifest_fixture(tmp_path)
    assert len(raw_by_name) == 252
    with pytest.raises(TypeError):
        HTML.burden_prelude(data_dir, manifest)
    prelude = HTML.burden_prelude(data_dir, manifest_path=manifest)
    assert prelude == HTML.burden_prelude(data_dir)
    payload_text = prelude.removeprefix("window.WapBurdenFiles = ").removesuffix(";\n")
    payload = json.loads(payload_text)
    assert set(payload) == set(raw_by_name)
    for name, raw in raw_by_name.items():
        compressed = base64.b64decode(payload[name], validate=True)
        assert compressed[4:8] == b"\x00\x00\x00\x00"
        assert gzip.decompress(compressed) == raw


@pytest.mark.parametrize(
    ("problem", "pattern"),
    [
        ("missing", "missing"),
        ("extra", "extra"),
        ("symlink", "symlink"),
    ],
)
def test_burden_prelude_manifest_rejects_missing_extra_symlink(
    tmp_path, problem, pattern
):
    filename = expected_burden_names()[0]
    kwargs = {}
    if problem == "missing":
        kwargs["omit"] = filename
    elif problem == "extra":
        kwargs["add_extra"] = True
    else:
        kwargs["symlink_name"] = filename
    data_dir, manifest, _ = make_burden_manifest_fixture(tmp_path, **kwargs)
    with pytest.raises(HTML.WapAtlasHtmlError, match=pattern):
        HTML.burden_prelude(data_dir, manifest_path=manifest)


def test_burden_prelude_manifest_requires_exact_expected_names(tmp_path):
    data_dir, manifest, _ = make_burden_manifest_fixture(tmp_path)
    lines = manifest.read_text(encoding="utf-8").splitlines()
    dropped_name = expected_burden_names()[1]
    missing_lines = [
        line for line in lines if not line.endswith(f"  {dropped_name}")
    ]
    missing_manifest = tmp_path / "missing-entry.sha256"
    missing_manifest.write_text(
        "\n".join(missing_lines) + "\n", encoding="utf-8"
    )
    with pytest.raises(HTML.WapAtlasHtmlError, match="manifest"):
        HTML.burden_prelude(data_dir, manifest_path=missing_manifest)
    extra_lines = lines + [f"{'0' * 64}  chr1A.0.ld"]
    extra_manifest = tmp_path / "extra-entry.sha256"
    extra_manifest.write_text("\n".join(extra_lines) + "\n", encoding="utf-8")
    with pytest.raises(HTML.WapAtlasHtmlError, match="manifest"):
        HTML.burden_prelude(data_dir, manifest_path=extra_manifest)
    with pytest.raises(HTML.WapAtlasHtmlError, match="manifest"):
        HTML.burden_prelude(data_dir, manifest_path=tmp_path / "absent.sha256")


def test_burden_prelude_validates_raw_hashes_before_compression(tmp_path, monkeypatch):
    data_dir, manifest, _ = make_burden_manifest_fixture(tmp_path)
    last_name = expected_burden_names()[-1]
    lines = manifest.read_text(encoding="utf-8").splitlines()
    bad_lines = [
        f"{'0' * 64}  {last_name}" if line.endswith(f"  {last_name}") else line
        for line in lines
    ]
    bad_manifest = tmp_path / "bad-raw.sha256"
    bad_manifest.write_text("\n".join(bad_lines) + "\n", encoding="utf-8")
    compression_calls = []

    def fail_compress(*args, **kwargs):
        compression_calls.append((args, kwargs))
        raise AssertionError("compression must not start before raw hashes validate")

    monkeypatch.setattr(HTML.gzip, "compress", fail_compress)
    with pytest.raises(HTML.WapAtlasHtmlError, match="raw SHA-256"):
        HTML.burden_prelude(data_dir, manifest_path=bad_manifest)
    assert compression_calls == []


def test_burden_prelude_manifest_verifies_gzip_base64_roundtrip(tmp_path, monkeypatch):
    data_dir, manifest, _ = make_burden_manifest_fixture(tmp_path)
    original_compress = HTML.gzip.compress

    def tampering_compress(data, *args, **kwargs):
        return original_compress(data + b"tampered", *args, **kwargs)

    monkeypatch.setattr(HTML.gzip, "compress", tampering_compress)
    with pytest.raises(HTML.WapAtlasHtmlError, match="roundtrip SHA-256"):
        HTML.burden_prelude(data_dir, manifest_path=manifest)


def all_traits_row(gene_id, seqid, start_bp, end_bp, strand, **overrides):
    row = {
        "source_sheet": "S1:Func. Val._In-planta",
        "source_row": "1",
        "gene_id": gene_id,
        "gene": f"Gene-{gene_id}",
        "mapped_name": "",
        "category": "Category",
        "phenotype": "Phenotype",
        "evidence": "in_planta",
        "validated_in": "Wheat",
        "doi": "doi:test",
        "location_status": "literature_model",
        "seqid": seqid,
        "start_bp": str(start_bp),
        "end_bp": str(end_bp),
        "strand": strand,
    }
    row.update(overrides)
    return row


def test_build_all_traits_index_filters_and_keeps_distinct_locus_mappings(tmp_path):
    loci = tmp_path / "wheat_gene_loci.tsv"
    intervals = tmp_path / "cs10_v11_anchored_gene_intervals.tsv"
    write_tsv(intervals, ALL_TRAITS_INTERVAL_COLUMNS, [
        {
            "gene_id": "TraesCS2B02G401300",
            "seqid": "chr2B",
            "start_bp": "50000000",
            "end_bp": "50001000",
            "strand": "+",
            "model_confidence": "HC",
        },
        {
            "gene_id": "TraesCS5B02G212800",
            "seqid": "chr5B",
            "start_bp": "60000000",
            "end_bp": "60001000",
            "strand": "+",
            "model_confidence": "HC",
        },
        {
            "gene_id": "TraesCS4B02G999900",
            "seqid": "chr4B",
            "start_bp": "3000",
            "end_bp": "4000",
            "strand": "+",
            "model_confidence": "HC",
        },
        {
            "gene_id": "TraesCSU03G000100",
            "seqid": "chrUn",
            "start_bp": "5000",
            "end_bp": "6000",
            "strand": "+",
            "model_confidence": "HC",
        },
        {
            "gene_id": "TraesCS6B02G000200",
            "seqid": "chr6B",
            "start_bp": "7000",
            "end_bp": "8000",
            "strand": "+",
            "model_confidence": "HC",
        },
    ])
    rga = all_traits_row(
        "TraesCS2B02G401300", "chr2B", 50000000, 50001000, "+",
        source_row="1", gene="TraesCS2B02G401300", mapped_name="TaRGA",
    )
    rps = all_traits_row(
        "TraesCS2B02G401300", "chr2B", 50000000, 50001000, "+",
        source_row="2", gene="TraesCS2B02G401300", mapped_name="TaRPS2",
    )
    ne1 = all_traits_row(
        "TraesCS5B02G212800", "chr5B", 60000000, 60001000, "+",
        source_sheet="S1:No Functional Validation", source_row="3", gene="Ne1",
        mapped_name="Ne1", evidence="no_functional_validation", validated_in="",
        location_status="symbol_candidate",
    )
    write_tsv(loci, ALL_TRAITS_LOCUS_COLUMNS, [
        rga,
        rps,
        dict(rga),
        ne1,
        all_traits_row(
            "TraesCS2B02G401300", "chr2B", 50000000, 50001000, "+",
            source_sheet="S2:Table_2", source_row="4",
        ),
        all_traits_row(
            "TraesCS4B02G999900", "chr4B", 3001, 4000, "+", source_row="5",
        ),
        all_traits_row(
            "TraesCSU03G000100", "chrUn", 5000, 6000, "+", source_row="6",
        ),
        all_traits_row(
            "TraesCS6B02G000200", "chr6B", 7000, 8000, "+",
            source_row="7", location_status="symbol_hint_unverified",
        ),
        all_traits_row(
            "", "", "", "", "", source_row="8", location_status="unresolved",
            gene="No model",
        ),
    ])
    index = HTML.build_all_traits_index(loci, intervals)
    assert set(index) == {"TraesCS2B02G401300", "TraesCS5B02G212800"}
    assert len(index["TraesCS2B02G401300"]) == 2
    assert {record["mapped_name"] for record in index["TraesCS2B02G401300"]} == {
        "TaRGA", "TaRPS2"
    }
    assert {record["row"] for record in index["TraesCS2B02G401300"]} == {"1", "2"}
    assert index["TraesCS5B02G212800"][0]["caution"] == (
        "symbol_candidate; no_functional_validation"
    )
    assert index["TraesCS5B02G212800"][0]["validated_in"] == ""
    assert "TraesCSU03G000100" not in index
    assert "TraesCS6B02G000200" not in index
    assert "TraesCS4B02G999900" not in index
    assert "" not in index


def test_build_all_traits_index_rejects_duplicate_interval_model(tmp_path):
    loci = tmp_path / "wheat_gene_loci.tsv"
    intervals = tmp_path / "cs10_v11_anchored_gene_intervals.tsv"
    write_tsv(loci, ALL_TRAITS_LOCUS_COLUMNS, [])
    duplicate = {
        "gene_id": "TraesCS1A02G000100",
        "seqid": "chr1A",
        "start_bp": "1000",
        "end_bp": "2000",
        "strand": "+",
        "model_confidence": "HC",
    }
    write_tsv(intervals, ALL_TRAITS_INTERVAL_COLUMNS, [duplicate, dict(duplicate)])
    with pytest.raises(HTML.WapAtlasHtmlError, match="duplicate gene_id"):
        HTML.build_all_traits_index(loci, intervals)


def test_burden_prelude_empty_and_missing_directory(tmp_path):
    empty = tmp_path / "empty"
    empty.mkdir()
    assert HTML.burden_prelude(empty) == "window.WapBurdenFiles = {};\n"
    with pytest.raises(HTML.WapAtlasHtmlError, match="burden data directory"):
        HTML.burden_prelude(tmp_path / "missing")


REAL_ALL_TRAITS_DIR = Path(
    "/data/home/tusr1/01projects/vmap4/00data/08cloned_gene"
)
REAL_ALL_TRAITS_LOCI = REAL_ALL_TRAITS_DIR / "wheat_gene_loci.tsv"
REAL_ALL_TRAITS_INTERVALS = REAL_ALL_TRAITS_DIR / "cs10_v11_anchored_gene_intervals.tsv"
REAL_BURDEN_DIR = Path(
    "/data1/dazheng_tusr1/vmap4.VCF.v1/test_plink/stats/v1_1_exon/atlas/full/data"
)
REAL_BURDEN_MANIFEST = Path(
    "/data/home/tusr1/01projects/vmap4/20stats.genome/62run_wap_atlas_burden/"
    "inventory/full_outputs.sha256"
)


@pytest.mark.skipif(
    not (REAL_ALL_TRAITS_LOCI.exists() and REAL_ALL_TRAITS_INTERVALS.exists()),
    reason="real AllTraits inputs are unavailable",
)
def test_real_all_traits_index_anchored_s1_contract():
    index = HTML.build_all_traits_index(REAL_ALL_TRAITS_LOCI, REAL_ALL_TRAITS_INTERVALS)
    records = [record for entries in index.values() for record in entries]
    anchored = {f"chr{number}{subgenome}" for number in range(1, 8) for subgenome in "ABD"}
    expected_fields = {
        "source", "gene", "mapped_name", "category", "phenotype", "evidence",
        "validated_in", "doi", "sheet", "row", "location_status",
        "model_confidence", "chrom", "start", "end", "strand", "caution",
    }
    assert len(index) == 809
    assert len(records) == 856
    assert all(set(record) == expected_fields for record in records)
    assert {record["chrom"] for record in records} == anchored
    assert all(record["source"] == "AllTraits" for record in records)
    assert all(isinstance(record["start"], int) for record in records)
    assert all(isinstance(record["end"], int) for record in records)
    assert all(record["start"] <= record["end"] for record in records)
    assert all(record["strand"] in {"+", "-"} for record in records)
    assert all(record["chrom"] != "chrUn" for record in records)
    assert all(
        record["location_status"] not in {"unresolved", "symbol_hint_unverified", "unanchored_model"}
        for record in records
    )
    assert sum("symbol_candidate" in record["caution"] for record in records) == 24
    assert sum("no_functional_validation" in record["caution"] for record in records) == 67
    assert sum(
        "symbol_candidate" in record["caution"] and "no_functional_validation" in record["caution"]
        for record in records
    ) == 1
    assert all(
        len(entries) == len({json.dumps(entry, sort_keys=True) for entry in entries})
        for entries in index.values()
    )
    assert {entry["mapped_name"] for entry in index["TraesCS2B02G401300"]} == {
        "TaRGA", "TaRPS2"
    }
    assert index["TraesCS5B02G212800"][0]["caution"] == (
        "symbol_candidate; no_functional_validation"
    )
    assert "TraesCS1A02G131600" not in index


@pytest.mark.skipif(not REAL_BURDEN_DIR.is_dir(), reason="real burden data is unavailable")
def test_real_burden_prelude_includes_only_burden_files():
    prelude = HTML.burden_prelude(REAL_BURDEN_DIR)
    payload_text = prelude.removeprefix("window.WapBurdenFiles = ").removesuffix(";\n")
    payload = json.loads(payload_text)
    assert len(payload) == 252
    assert sum(name.endswith(".bc") for name in payload) == 126
    assert sum(name.endswith(".genes.tsv") for name in payload) == 126
    assert not any(name.endswith(".ld") for name in payload)
    assert "chr1A.density.tsv" not in payload
    assert "chr1A.plof.1965.bc" in payload
    assert "chr1A.plof.1965.genes.tsv" in payload
    for encoded in payload.values():
        compressed = base64.b64decode(encoded, validate=True)
        assert compressed[:2] == b"\x1f\x8b"
        assert compressed[4:8] == b"\x00\x00\x00\x00"
    sample = "chr1A.plof.1965.bc"
    sample_raw = (REAL_BURDEN_DIR / sample).read_bytes()
    assert gzip.decompress(base64.b64decode(payload[sample], validate=True)) == sample_raw


@pytest.mark.skipif(
    not (REAL_BURDEN_DIR.is_dir() and REAL_BURDEN_MANIFEST.is_file()),
    reason="real burden data or manifest is unavailable",
)
def test_real_burden_prelude_validates_production_manifest():
    prelude = HTML.burden_prelude(
        REAL_BURDEN_DIR, manifest_path=REAL_BURDEN_MANIFEST
    )
    payload_text = prelude.removeprefix("window.WapBurdenFiles = ").removesuffix(";\n")
    payload = json.loads(payload_text)
    assert set(payload) == set(expected_burden_names())
    assert len(payload) == 252
    assert not any(name.endswith(".ld") for name in payload)
    sample = "chr1A.protein.1981.bc"
    sample_raw = (REAL_BURDEN_DIR / sample).read_bytes()
    assert gzip.decompress(base64.b64decode(payload[sample], validate=True)) == sample_raw
