"""Build the v4 Wheat Atlas from a population structure run directory."""

import argparse
import logging
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
SRC = HERE.parent / "src"
sys.path.insert(0, str(SRC / "python"))
from genetics.genomics.population.wheat_atlas import build_wheat_atlas  # noqa: E402


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, nargs="?", default=Path("wheat-atlas-right.html"),
                        help="New HTML filename in the current run directory")
    parser.add_argument("--metadata", type=Path, help="Sample metadata TSV")
    parser.add_argument("--composites", type=Path, help="Composite directory containing info and plots")
    parser.add_argument("--trees", type=Path, help="FastTree directory containing A, B and D")
    parser.add_argument("--pca-dir", type=Path, help="Directory containing {A,B,D}.pca.scores.tsv")
    args = parser.parse_args()
    run = Path.cwd()
    if args.output.resolve().parent != run or args.output.suffix != ".html":
        parser.error("Use a local HTML name")
    base = run.parent
    logging.basicConfig(level=logging.INFO, format="%(message)s")
    try:
        output = build_wheat_atlas(
            metadata=args.metadata or base / "16run_v3_meta_refresh/info/v3.4dtv.sample.popstruct.meta.tsv",
            composites=args.composites or base / "20run_v4_composites",
            trees=args.trees or base / "31run_v4_tree_delivery/FastTree",
            pca_dir=args.pca_dir or base / "22run_v4_pca/info",
            resources=SRC / "resource/popstruct",
            template_path=HERE / "wheat_browser.html",
            output=args.output,
            expected_samples=5704,
        )
    except (ValueError, OSError, KeyError) as exc:
        parser.error(str(exc))
    print(output, output.stat().st_size)


if __name__ == "__main__":
    main()
