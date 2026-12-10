"""No-op stand-in for pyhdf.SD on linux/arm64 Docker builds.

Why this exists: pyhdf publishes no linux/arm64 wheel, and building it
from source needs real HDF4 headers this image deliberately omits (see
the Dockerfile's note above its apt-get block). er3t/__init__.py
eagerly imports er3t.util/.dev/.cli/.pre, which import pyhdf.SD at
module level purely to expose legacy MODIS/VIIRS-HDF4 readers and CLI
tools -- so `import er3t` needs pyhdf to be IMPORTABLE, even though
nothing in this repo's own run path (run_dev_step1.py / run_orbit.py /
cld.py) ever calls into those HDF4 readers (verified 2026-12-09).

If some future code path genuinely tries to read an HDF4 file on an
arm64 build, SD(...) raises NotImplementedError immediately and
loudly, rather than silently doing the wrong thing -- that's
deliberate. SDC.* attribute access (e.g. SDC.READ) returns a harmless
dummy value instead of raising, since those are just constants
referenced at import time by er3t's modis.py/viirs.py/daac.py, never
by our own code.
"""


class _ConstMeta(type):
    def __getattr__(cls, name):
        return 0


class SDC(metaclass=_ConstMeta):
    """Dummy stand-in for pyhdf.SD.SDC -- any attribute (SDC.READ, etc)
    resolves to 0 instead of raising, since these are only referenced
    as constants, never actually passed to a real HDF4 call here."""
    pass


class SD(metaclass=_ConstMeta):
    """Dummy stand-in for pyhdf.SD.SD. Importable, but raises loudly if
    ever actually instantiated -- this build has no working HDF4."""

    def __init__(self, *args, **kwargs):
        raise NotImplementedError(
            "pyhdf stub (linux/arm64 Docker build): HDF4 reading is not "
            "available in this image -- see Dockerfile and pyhdf_stub/ "
            "for why, and docs/DOCKER.md for the arm64 investigation."
        )

    def __getattr__(self, name):
        return 0
