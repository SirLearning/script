"""Resource and output guards for reviewed projection batches."""
import shutil
import os
import signal
import subprocess
from pathlib import Path

PAINTING=Path("/data/home/tusr1/01projects/vmap4/22popstruct.genome/51run_finescale_ibd_multichrom/painting")
FREE_FLOOR=1024**4
CAP=2*1024**3
STAGE_RESERVE=256*1024**2


def check(reserve=STAGE_RESERVE):
    used=sum(x.stat().st_size for x in PAINTING.rglob("*") if x.is_file() and not x.is_symlink())
    free=shutil.disk_usage(PAINTING).free
    if used+reserve>CAP or free<FREE_FLOOR+reserve:
        raise OSError(f"Projection space gate: used={used}, free={free}, reserve={reserve}")
    return used,free


def batch_dir(path):
    root=(PAINTING/"projection_full_v3").resolve()
    path=Path(path)
    if path.is_symlink() or path.resolve().parent != root or not path.is_dir():
        raise ValueError("Batch directory must be a direct non-symlink child of the frozen run")
    return path


def wait_monitored(process):
    """Terminate the isolated process group if the cumulative hard gate trips."""
    while True:
        try:
            return process.wait(timeout=.5), None
        except subprocess.TimeoutExpired:
            try:
                check(reserve=0)
            except OSError as exc:
                try: os.killpg(process.pid,signal.SIGTERM)
                except ProcessLookupError: pass
                process.wait()
                return process.returncode, str(exc)
