#!/usr/bin/env python3
"""Read-only tests for R102b LR24 directed copying-profile construction."""
from __future__ import annotations

import csv
import hashlib
import io
import json
import math
import unittest
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import seaborn as sns

import lr24_copy_figure as cf


V1_OUTPUT_SHA256 = {
    "lr24_copy_figure.pdf": "0e4a37c34a42f9a739d0a6fb0ffc3ac922f002108860b291963196ce65f1a045",
    "lr24_copy_figure.png": "4785d2820dc55af088bf01065e870f7c35f42497a09e75c0f0d7d042296321e1",
    "lr24_k_sensitivity.pdf": "5a614d73c4b8011b11c8176e3c0ba1fe2fea3135bbb03307f2159ccb39f00a87",
    "lr24_k_sensitivity.png": "b5a137779821dac318b7792ecfa56026beaf47f6c3e5a2c3d9c70e901732e308",
    "recipient_donor_k5.tsv": "5703685a4ddd6b5c00fe167bd214dd47064ad5be083cc728f49c7a3fda96471d",
    "k_sensitivity.tsv": "e93eec2d96fc5cd4bb6b692b58d1b54a4fa15c3b511edf68ace1048eb730e73b",
    "README.md": "11b25323b0da3b51575697b0b24ab0d01edbced7ec05cf6d09d88fe72b944b60",
    "summary.json": "e1690feb6a425ea4d04ba0ea5e4da2a7e342c0d1a54a910555c6f5f2ca553949",
}


class TestLr24CopyFigure(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.data = cf.validate_r100()
        cls.main = cf._normalized_main_data(cls.data)

    def tearDown(self) -> None:
        plt.close("all")

    def test_r92_ids_are_the_exact_frozen_24(self) -> None:
        donors = cf.load_r92_ids()
        self.assertEqual(len(donors), 24)
        self.assertEqual(donors, cf.EXPECTED_DONORS)
        self.assertEqual(len(set(donors)), 24)
        self.assertEqual(
            hashlib.sha256(cf.DEFAULT_R92_IDS.read_bytes()).hexdigest(),
            cf.R92_IDS_SHA256,
        )
        self.assertEqual(self.data["r92_ids"]["sha256"], cf.R92_IDS_SHA256)
        self.assertTrue(self.data["r92_ids"]["exact_order"])

    def test_r100_has_45_cells_and_9_combines_completed(self) -> None:
        completion = self.data["completion"]
        self.assertEqual(completion["completed_cells"], 45)
        self.assertEqual(completion["validated_cells"], 45)
        self.assertEqual(completion["completed_combines"], 9)
        self.assertEqual(completion["validated_combines"], 9)
        self.assertTrue(completion["all_status_validated"])
        self.assertTrue(completion["all_exit_zero"])
        self.assertEqual(self.data["r100_summary"]["status"], "COMPLETED")
        self.assertFalse(self.data["main_k5"]["A"]["old_gate_pass"])
        self.assertEqual(self.data["r100_summary"]["status"], "COMPLETED")

    def test_r100_counts_and_matrix_invariants(self) -> None:
        checks = self.data["count_checks"]
        self.assertLessEqual(checks["max_window_row_sum_difference_across_k"], 1e-6)
        self.assertLessEqual(checks["max_combine_chunk_sum_difference"], 1e-5)
        self.assertLessEqual(checks["max_combine_region_sum_difference"], 1e-5)
        self.assertEqual(checks["max_combine_block_difference"], 0)
        for sg in cf.SG_NAMES:
            for k in cf.KS:
                matrix = self.data["combine_data"][(sg, k)]["matrix"]
                self.assertEqual(matrix.shape, (24, 24))
                self.assertTrue(np.all(np.isfinite(matrix)))
                self.assertTrue(np.all(matrix >= 0.0))
                self.assertTrue(np.all(np.diag(matrix) == 0.0))
                self.assertTrue(np.all(matrix.sum(axis=1) > 0.0))
        for row in self.data["diagnostics"]["rows"]:
            self.assertEqual(row["parameter_mode"], "conditional_exploratory")
            self.assertEqual(row["windows_complete"], "5")
            self.assertEqual(row["recipients"], "24")
            self.assertEqual(row["old_gate_pass"], "false")

    def test_main_k5_is_row_normalized_and_keeps_fixed_order(self) -> None:
        for sg in cf.SG_NAMES:
            percentages = self.main["arrays"][sg]
            self.assertEqual(percentages.shape, (24, 24))
            self.assertTrue(np.all(np.isfinite(percentages)))
            self.assertTrue(np.all(percentages >= 0.0))
            self.assertTrue(np.allclose(percentages.sum(axis=1), 100.0, atol=1e-9))
            self.assertTrue(np.all(np.diag(percentages) == 0.0))
            self.assertEqual(
                self.data["combine_data"][(sg, cf.MAIN_K)]["chunkcounts"][
                    "recipients"
                ],
                cf.EXPECTED_DONORS,
            )
            self.assertEqual(
                self.data["combine_data"][(sg, cf.MAIN_K)]["chunkcounts"]["donors"],
                cf.EXPECTED_DONORS,
            )
        self.assertAlmostEqual(self.main["global_max_percent"], 27.01256543607876)
        self.assertEqual(self.main["global_max_position"]["sg"], "D")
        self.assertEqual(self.main["global_max_position"]["recipient"], "ABD_0778")
        self.assertEqual(self.main["global_max_position"]["donor"], "ABD_1115")
        self.assertGreater(self.main["global_max_percent"], cf.MAIN_VMAX_PERCENT)
        self.assertGreater(self.main["clipped_total"], 0)

    def test_main_k5_diagnostic_values(self) -> None:
        expected = {
            "A": (0.899098, 0.89909784, 11),
            "B": (0.830195, 0.830195495, 4),
            "D": (0.708408, 0.708407868, 0),
        }
        for sg, (c_log, c_factor, ge20) in expected.items():
            self.assertAlmostEqual(self.data["main_k5"][sg]["c_log"], c_log)
            self.assertAlmostEqual(self.data["main_k5"][sg]["c_factor"], c_factor)
            self.assertEqual(self.data["main_k5"][sg]["recipients_ge20"], ge20)

    def test_main_figure_renders_in_memory(self) -> None:
        fig, stats = cf.build_main_figure(self.data)
        self.assertEqual(len(fig.axes), 4)
        expected_titles = {
            "A": "Subgenome A | >=20 actual blocks: 11/24 | formal gate: not passed",
            "B": "Subgenome B | >=20 actual blocks: 4/24 | formal gate: not passed",
            "D": "Subgenome D | >=20 actual blocks: 0/24 | formal gate: not passed",
        }
        self.assertEqual(stats["panel_titles"], expected_titles)
        self.assertEqual(
            [ax.get_title() for ax in fig.axes[:3]],
            list(expected_titles.values()),
        )
        for ax in fig.axes[:3]:
            self.assertEqual(
                [tick.get_text() for tick in ax.get_xticklabels()],
                list(cf.EXPECTED_DONORS),
            )
        self.assertEqual(
            [tick.get_text() for tick in fig.axes[0].get_yticklabels()],
            list(cf.EXPECTED_DONORS),
        )
        self.assertEqual(len(fig.axes[0].get_yticklabels()), 24)
        self.assertEqual(stats["vmin"], 0.0)
        self.assertEqual(stats["vmax"], cf.MAIN_VMAX_PERCENT)
        self.assertEqual(stats["cmap"], cf.MAIN_COLOR_MAP)
        self.assertEqual(stats["clipped_threshold"], 15.0)
        self.assertEqual(stats["donor_count"], 24)
        self.assertEqual(fig.get_size_inches()[1], 8.6)
        fig.canvas.draw()
        renderer = fig.canvas.get_renderer()
        for ax in fig.axes[:3]:
            axes_box = ax.get_window_extent(renderer)
            title_box = ax.title.get_window_extent(renderer)
            self.assertGreaterEqual(title_box.x0, axes_box.x0)
            self.assertLessEqual(title_box.x1, axes_box.x1)
        all_text = (
            " ".join(t.get_text() for t in fig.texts)
            + " "
            + fig._suptitle.get_text()
            + " "
            + " ".join(ax.get_title() for ax in fig.axes[:3])
        )
        for phrase in (
            "directed copying profiles",
            "Conditional exploratory only",
            "5 windows per subgenome",
            "k=5 primary",
            "ChromoPainter-only; no fineSTRUCTURE",
            "not ancestry or clustering",
            "Fixed sample order",
            "clipped above 15%",
            "global maximum 27.01% at D recipient ABD_0778, donor ABD_1115",
            "gray diagonal",
            "formal gate: not passed",
        ):
            self.assertIn(phrase, all_text)
        for forbidden in ("R92", "->", "reciprocal"):
            self.assertNotIn(forbidden, all_text)
        self.assertEqual(
            len([text for text in fig.texts if text.get_position()[1] < 0.2]),
            2,
        )
        colorbar = fig.axes[-1]
        self.assertEqual(colorbar.get_ylabel(), "Row-normalized chunks (%) - clipped above 15%")
        pdf, png = cf._save_figure_bytes(fig)
        self.assertTrue(pdf.startswith(b"%PDF"))
        self.assertTrue(png.startswith(b"\x89PNG\r\n\x1a\n"))
        self.assertGreater(len(pdf), 20_000)
        self.assertGreater(len(png), 50_000)

    def test_footer_does_not_overlap_x_labels(self) -> None:
        for builder in (cf.build_main_figure, cf.build_sensitivity_figure):
            fig, _ = builder(self.data)
            fig.canvas.draw()
            renderer = fig.canvas.get_renderer()
            footers = [text for text in fig.texts if text.get_position()[1] < 0.2]
            self.assertTrue(footers)
            label_boxes = []
            for ax in fig.axes:
                candidates = [ax.xaxis.label, *ax.get_xticklabels()]
                for label in candidates:
                    if label.get_visible() and label.get_text().strip():
                        label_boxes.append(label.get_window_extent(renderer))
            self.assertTrue(label_boxes)
            for footer in footers:
                footer_box = footer.get_window_extent(renderer)
                self.assertLessEqual(
                    footer_box.y1,
                    min(box.y0 for box in label_boxes),
                )

    def test_sensitivity_figure_renders_in_memory(self) -> None:
        fig, stats = cf.build_sensitivity_figure(self.data)
        self.assertEqual(len(fig.axes), 2)
        self.assertEqual(stats["k_values"], [5, 10, 20])
        self.assertEqual(stats["primary_k"], 5)
        self.assertEqual(
            stats["c_by_sg"]["A"],
            {5: 0.899098, 10: 1.02775, 20: 1.10591},
        )
        self.assertEqual(
            stats["recipients_ge20_by_sg"],
            {
                "A": {5: 11, 10: 2, 20: 0},
                "B": {5: 4, 10: 1, 20: 0},
                "D": {5: 0, 10: 0, 20: 0},
            },
        )
        for ax in fig.axes:
            self.assertEqual([tick.get_text() for tick in ax.get_xticklabels()], ["5", "10", "20"])
        fig.canvas.draw()
        renderer = fig.canvas.get_renderer()
        for ax in fig.axes:
            axes_top = ax.get_window_extent(renderer).y1
            for annotation in ax.texts:
                self.assertLessEqual(
                    annotation.get_window_extent(renderer).y1,
                    axes_top,
                )
        all_text = " ".join(t.get_text() for t in fig.texts) + " " + fig._suptitle.get_text()
        for phrase in (
            "conditional exploratory",
            "primary",
            "5 windows per subgenome",
            "no fineSTRUCTURE",
            "Not ancestry inference",
        ):
            self.assertIn(phrase, all_text)
        pdf, png = cf._save_figure_bytes(fig)
        self.assertTrue(pdf.startswith(b"%PDF"))
        self.assertTrue(png.startswith(b"\x89PNG\r\n\x1a\n"))
        self.assertGreater(len(pdf), 10_000)
        self.assertGreater(len(png), 20_000)

    def test_auditable_tsvs(self) -> None:
        main_bytes = cf.build_main_tsv(self.data)
        main_rows = list(
            csv.DictReader(io.StringIO(main_bytes.decode("utf-8")), delimiter="\t")
        )
        self.assertEqual(len(main_rows), 3 * 24 * 24)
        self.assertEqual(
            main_rows[0]["recipient"],
            "ABD_0339",
        )
        self.assertEqual(main_rows[0]["donor"], "ABD_0339")
        self.assertEqual(main_rows[0]["diagonal"], "true")
        self.assertEqual(sum(row["diagonal"] == "true" for row in main_rows), 72)
        for row in main_rows:
            raw = float(row["raw_chunk_count"])
            row_sum = float(row["row_sum_chunks"])
            pct = float(row["row_normalized_percent"])
            self.assertAlmostEqual(pct, 100.0 * raw / row_sum, places=7)
            self.assertGreaterEqual(raw, 0.0)
            self.assertGreater(row_sum, 0.0)
            self.assertLessEqual(pct, 100.0)
        clipped = sum(row["clipped_at_15_percent"] == "true" for row in main_rows)
        self.assertEqual(clipped, self.main["clipped_total"])

        sensitivity_bytes = cf.build_sensitivity_tsv(self.data)
        sensitivity_rows = list(
            csv.DictReader(io.StringIO(sensitivity_bytes.decode("utf-8")), delimiter="\t")
        )
        self.assertEqual(len(sensitivity_rows), 9)
        found = {
            (row["sg"], row["k"]): row
            for row in sensitivity_rows
        }
        self.assertEqual(found[("A", "5")]["recipients_ge20"], "11")
        self.assertEqual(found[("B", "5")]["recipients_ge20"], "4")
        self.assertEqual(found[("D", "5")]["recipients_ge20"], "0")
        self.assertEqual(found[("A", "10")]["recipients_ge20"], "2")
        self.assertEqual(found[("B", "10")]["recipients_ge20"], "1")
        self.assertEqual(found[("D", "10")]["recipients_ge20"], "0")

    def test_output_payload_and_hashes(self) -> None:
        _, payload = cf.build_output_payloads()
        self.assertEqual(set(payload), set(cf.OUTPUT_FILES))
        summary = json.loads(payload["summary.json"].decode("utf-8"))
        self.assertEqual(summary["status"], "PASSED")
        self.assertEqual(summary["analysis_step"], "R102b")
        self.assertEqual(summary["format"], cf.OUTPUT_FORMAT)
        self.assertEqual(summary["format"], "wheat_cp_lr24_copy_fig_v2_output_summary")
        self.assertEqual(summary["scope"]["primary_k"], 5)
        self.assertTrue(summary["scope"]["conditional_exploratory"])
        self.assertFalse(summary["scope"]["fineSTRUCTURE_used"])
        self.assertFalse(summary["scope"]["new_chromopainter_invoked"])
        self.assertFalse(summary["scope"]["formal_all"])
        self.assertEqual(summary["inputs"]["r92_ids"]["rows"], 24)
        self.assertEqual(summary["completion"]["validated_cells"], 45)
        self.assertEqual(summary["completion"]["validated_combines"], 9)
        self.assertEqual(
            summary["figure"]["panel_titles"],
            {
                "A": "Subgenome A | >=20 actual blocks: 11/24 | formal gate: not passed",
                "B": "Subgenome B | >=20 actual blocks: 4/24 | formal gate: not passed",
                "D": "Subgenome D | >=20 actual blocks: 0/24 | formal gate: not passed",
            },
        )
        for name in cf.OUTPUT_FILES:
            if name == "summary.json":
                continue
            self.assertEqual(
                summary["output_files"][name]["sha256"],
                hashlib.sha256(payload[name]).hexdigest(),
            )
            self.assertEqual(summary["output_files"][name]["bytes"], len(payload[name]))
        readme = payload["README.md"].decode("utf-8")
        self.assertTrue(readme.startswith("# R102b LR24 directed copying profiles\n"))
        self.assertIn("Conditional exploratory only", readme)
        self.assertIn("45/45", readme)
        self.assertIn("9/9", readme)
        self.assertIn("27.01%", readme)
        self.assertIn("recipient ABD_0778, donor ABD_1115", readme)
        self.assertIn("prior v1 package", readme)
        self.assertIn("Not ancestry", readme)
        self.assertNotIn("->", readme)

    def test_v1_artifacts_preserved_and_v2_recomputes_same_numbers(self) -> None:
        v1_root = cf.PRIOR_V1_OUTPUT_ROOT
        v2_root = cf.DEFAULT_OUTPUT_ROOT
        if not v2_root.exists():
            self.skipTest("v2 package has not been rendered yet")
        self.assertTrue(v1_root.is_dir())
        for name, expected_sha in V1_OUTPUT_SHA256.items():
            path = v1_root / name
            self.assertTrue(path.is_file(), name)
            self.assertEqual(
                hashlib.sha256(path.read_bytes()).hexdigest(),
                expected_sha,
                name,
            )
        v1_summary = json.loads((v1_root / "summary.json").read_text(encoding="utf-8"))
        v2_summary = json.loads((v2_root / "summary.json").read_text(encoding="utf-8"))
        for key in ("scope", "completion", "count_checks", "main_k5", "k_sensitivity"):
            self.assertEqual(v1_summary[key], v2_summary[key], key)
        for key in (
            "clipped_offdiagonal_cells",
            "global_offdiagonal_max_percent",
            "global_offdiagonal_max_position",
            "per_sg",
        ):
            self.assertEqual(v1_summary["figure"][key], v2_summary["figure"][key], key)
        for name, builder in (
            ("recipient_donor_k5.tsv", cf.build_main_tsv),
            ("k_sensitivity.tsv", cf.build_sensitivity_tsv),
        ):
            v1_bytes = (v1_root / name).read_bytes()
            v2_bytes = (v2_root / name).read_bytes()
            self.assertEqual(v1_bytes, v2_bytes, name)
            self.assertEqual(v2_bytes, builder(self.data), name)

    def test_existing_output_root_is_refused_without_writing(self) -> None:
        with self.assertRaises(cf.CopyFigureError):
            cf.render_new_output_root(output_root=cf.DEFAULT_R100_ROOT)
        with self.assertRaises(cf.CopyFigureError):
            cf._assert_fresh_output_root(cf.DEFAULT_R100_ROOT)

    def test_plotting_conventions(self) -> None:
        cf._configure_style()
        self.assertEqual(plt.rcParams["savefig.dpi"], 300)
        self.assertEqual(plt.rcParams["pdf.fonttype"], 42)
        style = sns.axes_style()
        self.assertEqual(style["axes.facecolor"], "white")
        self.assertFalse(style["axes.grid"])

    def test_no_fine_structure_dependency_in_source(self) -> None:
        source = cf.__file__
        self.assertIsNotNone(source)
        text = Path(source).read_text(encoding="utf-8")
        self.assertNotIn("import lr24_fs", text)
        self.assertNotIn("lr24_fs.py", text)
        self.assertNotIn("subprocess", text)


if __name__ == "__main__":
    unittest.main()
