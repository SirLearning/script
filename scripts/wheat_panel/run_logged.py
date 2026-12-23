#!/usr/bin/env python3
"""Run a command with a fresh log and propagate its exit status."""
import os
import subprocess
import sys

if len(sys.argv) < 3:
    raise SystemExit("usage: run_logged.py NEW_LOG COMMAND [ARGS...]")
with open(sys.argv[1], "x") as log:
    result = subprocess.run(sys.argv[2:], stdout=log, stderr=subprocess.STDOUT, env=os.environ.copy(), check=False)
raise SystemExit(result.returncode)
