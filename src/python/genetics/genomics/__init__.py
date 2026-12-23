"""Genomics subpackage.

``hail`` needs the Java/Hail stack, which only the ``stats`` env carries. It is
imported defensively so genotype-only runtimes (e.g. the ``popstruct`` env, see
``environment_popstruct.yml``) can use ``genomics.sample`` / ``genomics.variant``
without it. Any other import failure still surfaces.
"""

try:
    from . import hail as hail
except ModuleNotFoundError as exc:
    if exc.name != "hail":
        raise

from . import sample as sample
from . import variant as variant
