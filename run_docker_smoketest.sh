#!/bin/bash
# Build the libera_cam_l2 image and run it against an EXISTING input
# manifest, to smoke-test the container build itself. See
# docs/DOCKER.md. This exercises the single-tile DEV harness
# (run_dev_step1.py) specifically, via an explicit --entrypoint
# override -- as of 2026-12-11 the image's own DEFAULT entrypoint is
# the AWS-facing wrapper (l2/run_aws_entrypoint.py -> run_orbit.py);
# see run_docker_aws_entrypoint_test.sh for the actual AWS-path
# equivalent of this script.
#
# Before running this: data/sample/surface_mask must be a REAL COPY in
# this repo checkout, not the symlink docs/GETTING_STARTED.md section
# 5b has you use for local dev -- `cp -rL` it into place first. It's
# the only cam_l2 reference data baked into the image (as of
# 2026-12-09; brdf_parms/cam_l1b are excluded from the build context
# entirely now -- see .dockerignore and docs/DOCKER.md).
#
# Platform (added 2026-12-09, after a real local smoketest on an Apple
# Silicon Mac took ~19 min under Rosetta vs. ~2 min natively per tile):
# this now builds/runs for the HOST's own architecture by default, not
# a hardcoded linux/amd64. Forcing amd64 on an arm64 Mac means every
# local build runs the whole pipeline (numpy/xarray-heavy matching and
# BRDF-grid code, not just SHDOM) through Rosetta emulation, which is
# fine for a true x86_64 target (an actual AWS deploy, if that's what
# SDC's compute turns out to need) but pure waste for local iteration.
# Override with DOCKER_PLATFORM if you specifically need to test the
# other architecture, e.g.:
#   DOCKER_PLATFORM=linux/amd64 ./run_docker_smoketest.sh manifest.json
#
# Usage:
#   ./run_docker_smoketest.sh /path/to/LIBERA_INPUT_MANIFEST_....json
set -euo pipefail

if [ "$#" -ne 1 ]; then
    echo "Usage: $0 <input-manifest.json>" >&2
    exit 1
fi

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/docker_common.sh"

detect_docker_platform

IMAGE_NAME="libera_cam_l2"
MANIFEST="$(realpath "$1")"
OUT_DIR="$(pwd)/output_l2"
mkdir -p "$OUT_DIR"

if [ -L data/sample/surface_mask ]; then
    echo "error: data/sample/surface_mask is a symlink -- docker build won't resolve it (see docs/DOCKER.md)." >&2
    echo "       cp -rL the real directory into place instead, then rerun." >&2
    exit 1
fi

docker build -t "$IMAGE_NAME" . --platform="$DOCKER_PLATFORM"

# Mount every host directory the manifest's own file paths point at --
# see docker_common.sh's manifest_mount_dirs() for why this is needed.
MOUNT_ARGS=()
while IFS= read -r dir; do
    [ -n "$dir" ] && MOUNT_ARGS+=(-v "$dir:$dir:ro")
done < <(manifest_mount_dirs "$MANIFEST")

# Static land-BRDF reference data (data/sample/brdf_parms/) the live
# per-tile path reads whenever the manifest carries no brdf_land
# override -- the common case today (no per-date VIIRS BRDF fetch
# wired up yet; see docs/DOCKER.md). Excluded from the build context
# (.dockerignore, 2026-12-09) to avoid baking ~560MB into every image
# rebuild, on the assumption it was always overridden by then --
# confirmed WRONG 2026-12-11: a real smoketest run against
# LIBERA_INPUT_MANIFEST_01M9GYNXEEZ9G559VDED763QC3.json (no brdf_land
# role) hit FileNotFoundError on this exact file inside the container,
# because read_brdf_parms() falls through to this static default --
# same file the native run's own ancillary-date-mismatch WARNING
# already named. A read-only bind mount supplies it at run time
# instead, at zero build cost (a mount isn't baked into the image).
BRDF_PARMS_DIR="$SCRIPT_DIR/data/sample/brdf_parms"
if [ -d "$BRDF_PARMS_DIR" ]; then
    MOUNT_ARGS+=(-v "$BRDF_PARMS_DIR:/app/data/sample/brdf_parms:ro")
fi

# See run_docker_gappy.sh for why MOUNT_ARGS[@] is gated behind a length
# check rather than expanded directly or via "${MOUNT_ARGS[@]:-}" (bash 3.2
# / macOS's /bin/bash, under `set -u`, mishandles both forms for a truly
# empty array). MOUNT_ARGS is never actually empty today, but this is cheap
# insurance against the same class of bug.
DOCKER_RUN_ARGS=(
    run --rm
    -v "$(dirname "$MANIFEST")":/app/manifest_in:ro
    -v "$OUT_DIR":/app/output_l2
)
if [ ${#MOUNT_ARGS[@]} -gt 0 ]; then
    DOCKER_RUN_ARGS+=("${MOUNT_ARGS[@]}")
fi
DOCKER_RUN_ARGS+=(
    --platform="$DOCKER_PLATFORM"
    --entrypoint python
    "$IMAGE_NAME"
    l2/run_dev_step1.py
    --input-manifest "/app/manifest_in/$(basename "$MANIFEST")"
    --write-l2-output --l2-output-dir /app/output_l2
)

docker "${DOCKER_RUN_ARGS[@]}"

echo "Output written to: $OUT_DIR"
