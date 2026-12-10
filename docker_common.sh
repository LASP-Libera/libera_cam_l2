# Shared helpers for this repo's run_docker_*.sh scripts. Source this,
# don't execute it directly. Added 2026-12-09 when run_docker_gappy.sh
# was split out of run_docker_smoketest.sh, so the platform-detection
# and manifest-mount logic (both independently debugged/fixed this
# session -- see docs/DOCKER.md's "Still open" log) live in one place
# instead of two copies that can silently drift apart.

# Sets DOCKER_PLATFORM (respects an existing env override). Defaults to
# the HOST's native architecture (confirmed working 2026-12-09 -- see
# below), falling back to linux/amd64 if uname -m reports something
# else. History: this was native-by-default, then reverted the SAME DAY
# to a hardcoded linux/amd64 after arm64 builds failed on `pyhdf` (no
# linux/arm64 wheel exists, and building it from source needs real HDF4
# headers this Dockerfile deliberately omits). Fixed later the same day:
# pyhdf turned out to be importable-but-unused in this repo's own run
# path (only pulled in because er3t/__init__.py eagerly imports
# subpackages that import pyhdf.SD at module level for legacy
# MODIS/VIIRS-HDF4 readers we never call) -- so the Dockerfile now
# installs a no-op pyhdf stub on arm64 instead (see pyhdf_stub/ and the
# Dockerfile's own comment above its uv sync step). Confirmed working
# end-to-end: an arm64 build+single-tile run finished in 229s total,
# matching the ~190-203s native baseline, vs. 3+ hours for the same tile
# under amd64/Rosetta emulation, with output matching the native run to
# 5 decimal places. Override with DOCKER_PLATFORM=linux/amd64 if a
# genuine amd64 build is needed (e.g. matching an AWS amd64 target, once
# that's confirmed -- see docs/DOCKER.md).
detect_docker_platform() {
    if [ -z "${DOCKER_PLATFORM:-}" ]; then
        case "$(uname -m)" in
            arm64|aarch64) DOCKER_PLATFORM="linux/arm64" ;;
            *)             DOCKER_PLATFORM="linux/amd64" ;;
        esac
    fi
    echo "Building for platform: $DOCKER_PLATFORM (host arch: $(uname -m); override with DOCKER_PLATFORM=... -- see docker_common.sh for history)"
}

# Prints (one per line) every host directory a manifest's own LOCAL
# (non-s3://) file paths live in -- see docs/DOCKER.md: a manifest can
# list files outside this repo entirely (a sibling repo's DITL2 tree)
# or inside it but excluded from the build context (l2/data/, via
# .dockerignore, since it's local/generated output not a build input).
# Both need a live bind mount, not a COPY. Caller loops the output into
# `-v "$dir:$dir:ro"` args -- same absolute path on both sides, so the
# manifest JSON's paths resolve unmodified inside the container.
manifest_mount_dirs() {
    python3 - "$1" <<'PYEOF'
import json, os, sys
with open(sys.argv[1]) as f:
    manifest = json.load(f)
dirs = set()
for entry in manifest.get("files", []):
    fname = entry.get("filename", "")
    if fname.startswith("s3://") or fname.startswith("s3a://"):
        continue
    if fname.startswith("/app/"):
        # Already an in-container path -- baked into the image at build
        # time (see data/aws_test_ancillary/README.md), not a host path to
        # bind-mount. Mounting it anyway would shadow the baked-in file
        # with an empty/missing host directory instead of reading it.
        continue
    if os.path.isabs(fname):
        dirs.add(os.path.dirname(fname))
for d in sorted(dirs):
    print(d)
PYEOF
}
