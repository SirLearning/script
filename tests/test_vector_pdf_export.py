"""Optional sibling PDF: editable text, PNG by default, dense points rasterized."""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from infra.utils import graph
from infra.utils.graph import (
    PDF_DPI,
    plot_gwas_qq,
    plot_manhattan,
    save_figure,
    vector_pdf,
)


def _pdf_blob(path: Path) -> bytes:
    blob = path.read_bytes()
    assert blob.startswith(b"%PDF")
    return blob


def test_default_savefig_writes_png_only(tmp_path: Path):
    fig, ax = plt.subplots()
    ax.plot([0, 1], [0, 1])
    ax.set_title("Preview")
    png = tmp_path / "preview.png"
    fig.savefig(png, dpi=40)
    plt.close(fig)
    assert png.is_file()
    assert not (tmp_path / "preview.pdf").exists()


def test_pdf_switch_keeps_truetype_text(tmp_path: Path):
    fig, ax = plt.subplots()
    ax.scatter([0, 1, 2], [1, 0, 1], s=20)
    ax.set_xlabel("Depth")
    ax.set_title("Panel")
    png = tmp_path / "panel.png"
    save_figure(fig, png, dpi=40, pdf=True)
    plt.close(fig)
    pdf = tmp_path / "panel.pdf"
    assert png.is_file()
    blob = _pdf_blob(pdf)
    assert b"FontFile2" in blob or b"/TrueType" in blob
    assert b"/Subtype /Image" not in blob


def test_vector_pdf_context_and_explicit_off(tmp_path: Path):
    png = tmp_path / "ctx.png"
    fig, ax = plt.subplots()
    ax.plot([0, 1], [1, 0])
    ax.set_ylabel("Rate")
    with vector_pdf():
        fig.savefig(png, dpi=40, pdf=False)
    plt.close(fig)
    assert png.is_file()
    assert not (tmp_path / "ctx.pdf").exists()

    fig, ax = plt.subplots()
    ax.set_title("Context")
    ax.plot([0, 1], [0, 1])
    with vector_pdf():
        fig.savefig(tmp_path / "on.png", dpi=40)
    plt.close(fig)
    assert (tmp_path / "on.pdf").is_file()


def test_env_switch_writes_pdf(tmp_path: Path, monkeypatch):
    monkeypatch.setenv("VMAP_PLOT_PDF", "1")
    fig, ax = plt.subplots()
    ax.set_xlabel("Position")
    ax.plot([1, 2], [2, 3])
    png = tmp_path / "env.png"
    fig.savefig(png, dpi=40)
    plt.close(fig)
    assert _pdf_blob(tmp_path / "env.pdf")


def test_dense_scatter_pdf_rasterizes_points_only(tmp_path: Path, monkeypatch):
    monkeypatch.setattr(graph, "PDF_RASTER_MIN_POINTS", 30)
    rng = np.random.default_rng(0)
    fig, ax = plt.subplots()
    ax.scatter(rng.normal(size=40), rng.normal(size=40), s=4)
    ax.axhline(0.0, color="red", linestyle="--", label="threshold")
    ax.set_xlabel("PC1")
    ax.legend()
    png = tmp_path / "cloud.png"
    fig.savefig(png, dpi=40, pdf=True)
    plt.close(fig)
    blob = _pdf_blob(tmp_path / "cloud.pdf")
    assert b"/Subtype /Image" in blob
    assert b"FontFile2" in blob or b"/TrueType" in blob
    assert png.stat().st_size > 0


def test_direct_pdf_uses_raster_dpi_and_editable_font(tmp_path: Path, monkeypatch):
    monkeypatch.setattr(graph, "PDF_RASTER_MIN_POINTS", 30)
    recorded = {}
    orig = graph._ORIG_FIGURE_SAVEFIG

    def wrapped(self, fname, *args, **kwargs):
        if str(fname).endswith(".pdf"):
            recorded["dpi"] = kwargs.get("dpi")
        return orig(self, fname, *args, **kwargs)

    monkeypatch.setattr(graph, "_ORIG_FIGURE_SAVEFIG", wrapped)
    rng = np.random.default_rng(1)
    fig, ax = plt.subplots()
    ax.scatter(rng.normal(size=40), rng.normal(size=40), s=3)
    ax.set_title("Direct")
    fig.savefig(tmp_path / "direct.pdf")
    plt.close(fig)
    assert recorded["dpi"] == PDF_DPI
    blob = _pdf_blob(tmp_path / "direct.pdf")
    assert b"/Subtype /Image" in blob


def test_manhattan_and_qq_write_png_and_pdf(tmp_path: Path):
    chroms = ["1A", "1A", "2A"]
    pos = [10, 20, 5]
    values = [1.0, 2.0, 0.5]
    manhattan = tmp_path / "hit.manhattan.png"
    plot_manhattan(chroms, pos, values, "Manhattan", manhattan, pdf=True)
    qq = tmp_path / "hit.qq.png"
    plot_gwas_qq(
        np.array([0.1, 0.5, 1.2]),
        np.array([0.2, 0.4, 2.0]),
        "QQ",
        qq,
        pdf=True,
    )
    assert manhattan.is_file() and manhattan.with_suffix(".pdf").is_file()
    assert qq.is_file() and qq.with_suffix(".pdf").is_file()
    assert b"FontFile2" in manhattan.with_suffix(".pdf").read_bytes() or b"/TrueType" in manhattan.with_suffix(".pdf").read_bytes()
