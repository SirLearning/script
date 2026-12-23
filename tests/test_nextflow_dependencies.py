"""Catch missing local Nextflow dependencies in a clean checkout without running jobs."""

import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1] / "workflow" / "Genetics"
INCLUDE = re.compile(r"""^[ \t]*include\s*\{[^{}]*\}\s*from\s*['"](\.[^'"]+)['"]""", re.M)
ASSET = re.compile(r"""\$\{moduleDir\}/([^'"\s$]*assets/NO_\w+)""")


def test_local_nextflow_dependencies_exist():
    sources = [ROOT / "main.nf"]
    for folder in ("modules/local", "subworkflows/local", "subworkflows/tmp"):
        sources.extend(sorted((ROOT / folder).rglob("*.nf")))

    missing = []
    for source in sources:
        text = source.read_text(encoding="utf-8")
        for pattern in (INCLUDE, ASSET):
            for match in pattern.finditer(text):
                target = source.parent / match[1]
                candidates = [target]
                if pattern is INCLUDE and not target.suffix:
                    candidates.extend([target.with_suffix(".nf"), target / "main.nf"])
                if not any(path.is_file() for path in candidates):
                    line = text.count("\n", 0, match.start(1)) + 1
                    missing.append(f"{source.relative_to(ROOT)}:{line} -> {match[1]}")

    assert not missing, "Missing Nextflow dependencies:\n" + "\n".join(missing)
