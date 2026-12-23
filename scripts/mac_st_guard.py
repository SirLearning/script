#!/usr/bin/env python3
"""Safety guards for the mac-ST-B2 chr001-only review increment.

All analysis outputs must be new non-symlink paths inside the dedicated
67run directory.  Only chr001 is allowed; there is no multi-arm mode.
"""

from __future__ import annotations

import os
from pathlib import Path
from typing import Iterable

RUN_ROOT = Path(
    "/data/home/tusr1/01projects/vmap4/20stats.genome/67run_mac_segregation_batch"
)
ALLOWED_ARM = "chr001"


def require_single_chr001(arms: Iterable[str]) -> str:
    arr = [str(a) for a in arms if str(a)]
    if arr != [ALLOWED_ARM]:
        raise ValueError(
            "this review increment permits exactly {} only; got {!r}".format(
                ALLOWED_ARM, arr
            )
        )
    return ALLOWED_ARM


def require_new_output(path: Path, run_root: Path = RUN_ROOT) -> Path:
    """Require a new, non-symlink output path strictly inside run_root.

    This rejects overwrite, outside-run output, and symlink output (including
    a symlink in any component below the run root).
    """
    orig = Path(path)
    root = Path(run_root).resolve(strict=False)
    lex = Path(os.path.abspath(str(orig)))
    try:
        rel = lex.relative_to(root)
    except ValueError as exc:
        raise ValueError(
            "output is outside the dedicated run {}: {}".format(root, path)
        ) from exc
    if rel == Path("."):
        # Writing the run root itself is never a new file output.
        raise ValueError("output path must be below the run root: {}".format(path))
    if lex.is_symlink():
        raise ValueError("refusing symlink output: {}".format(path))
    if lex.exists():
        raise FileExistsError("refusing to overwrite output: {}".format(path))
    # Reject symlinks in intermediate components below the run root.
    cur = root
    for part in rel.parts:
        cur = cur / part
        if cur.is_symlink():
            raise ValueError("refusing symlink output component: {}".format(cur))
    resolved = lex.resolve(strict=False)
    if not resolved.is_relative_to(root):
        raise ValueError(
            "output resolves outside the dedicated run {}: {}".format(root, path)
        )
    return resolved


def require_new_directory(path: Path, run_root: Path = RUN_ROOT) -> Path:
    """Require a new non-symlink directory below run_root."""
    p = require_new_output(path, run_root)
    return p
