#!/bin/bash
# Run the WHOLE-ORBIT gappy pipeline (l2/run_orbit.py, every --stride'th
# day-side tile) inside the libera_cam_l2 container, against an EXISTING
# input manifest. Added 2026-12-09, the dockerized equivalent of
# run_gappy_local.sh (which calls the same run_orbit.py natively) -- the
# natural next step after run_docker_smoketest.sh's single-tile check
# passes, per the local-run -> local-docker-run -> AWS-run sequencing in
# docs/ROADMAP.md / docs/DOCKER.md.
#
# The Dockerfile's own ENTRYPOINT is run_dev_step1.py (single tile), so
# this overrides it with --entrypoint to call run_orbit.py instead --
# same image, no separate build needed if run_docker_smoketest.sh (or
# this script) already built "$IMAGE_NAME" for the platform you want.
#
# Before running this: data/sample/surface_mask must be a REAL COPY in
# this repo checkout, not the symlink docs/GETTING_STARTED.md section
# 5b has you use for local dev -- `cp -rL` it into place first.
#
# Usage:
#   ./run_docker_gappy.sh /path/to/LIBERA_INPUT_MANIFEST_....json [stride] [max-tiles] [camera-track-max-frames]
#
# stride defaults to 40, matching run_gappy_local.sh's own default so
# the two are directly comparable.
#
# max-tiles (added 2026-12-11, for a quick smoke-test of THIS script
# before committing to a real run): caps run_orbit.py's own --max-tiles
# to the first N (post-stride) day-side tiles instead of all of them.
# Omit for the real, uncapped run.
#
# camera-track-max-frames (added 2026-12-11, same reason, after a real
# quick-test run surprised Sebastian by taking much longer than
# expected): run_orbit.py's own camera_track_diagnostics() pass runs
# ONCE per run_orbit.py invocation over EVERY real camera frame in the
# WHOLE granule (measured ~0.19 s/frame on this manifest's 11813-frame
# V0-4-1 file -- roughly 37 min total), completely independent of
# --stride/--max-tiles/--skip-tiles above -- so a "quick" --max-tiles
# test still pays that same fixed ~37 min tax unless THIS is also
# capped. Omit for the real run (processes the whole granule, which is
# the point -- real stripe-width calibration diagnostics, not just a
# test artifact); pass a small number (e.g. 100) here for an actually
# quick smoke test.
set -euo pipefail

if [ "$#" -lt 1 ] || [ "$#" -gt 4 ]; then
    echo "Usage: $0 <input-manifest.json> [stride] [max-tiles] [camera-track-max-frames]" >&2
    exit 1
fi

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/docker_common.sh"

detect_docker_platform

IMAGE_NAME="libera_cam_l2"
MANIFEST="$(realpath "$1")"
STRIDE="${2:-40}"
MAX_TILES="${3:-}"
CAMERA_TRACK_MAX_FRAMES="${4:-}"
OUT_DIR="$(pwd)/l2/data/orbit_run_gappy_docker"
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

MAX_TILES_ARGS=()
if [ -n "$MAX_TILES" ]; then
    MAX_TILES_ARGS=(--max-tiles "$MAX_TILES")
fi
if [ -n "$CAMERA_TRACK_MAX_FRAMES" ]; then
    MAX_TILES_ARGS+=(--camera-track-max-frames "$CAMERA_TRACK_MAX_FRAMES")
fi

echo "Running the gappy orbit loop (stride $STRIDE$([ -n "$MAX_TILES" ] && echo ", max-tiles $MAX_TILES")) in the container -- this processes every ${STRIDE}th tile, same as run_gappy_local.sh. Output: $OUT_DIR"

# Build the full `docker run` argument list as ONE flat array, gating every
# possibly-empty array's [@] expansion behind a length check first. This is
# needed for bash 3.2 (macOS's /bin/bash) under `set -u`: that bash version
# throws "unbound variable" on "${arr[@]}" for a truly EMPTY array, and the
# common "${arr[@]:-}" workaround doesn't fix it either -- on bash 3.2 it
# substitutes a single empty-string argument instead of zero arguments,
# which then shows up as a spurious "unrecognized arguments" error from
# run_orbit.py's own argparse. ${#arr[@]} (length) is always safe, even for
# an empty array, so checking that before ever expanding "${arr[@]}" avoids
# the bug in both its forms. (Found 2026-12-11: a real overnight run with
# no --max-tiles/--camera-track-max-frames hit exactly this.)
DOCKER_RUN_ARGS=(
    run --rm
    -v "$(dirname "$MANIFEST")":/app/manifest_in:ro
    -v "$OUT_DIR":/app/l2/data/orbit_run_gappy_docker
)
if [ ${#MOUNT_ARGS[@]} -gt 0 ]; then
    DOCKER_RUN_ARGS+=("${MOUNT_ARGS[@]}")
fi
DOCKER_RUN_ARGS+=(
    --platform="$DOCKER_PLATFORM"
    --entrypoint python
    "$IMAGE_NAME"
    l2/run_orbit.py
    --input-manifest "/app/manifest_in/$(basename "$MANIFEST")"
    --out-dir /app/l2/data/orbit_run_gappy_docker
    --stride "$STRIDE"
)
if [ ${#MAX_TILES_ARGS[@]} -gt 0 ]; then
    DOCKER_RUN_ARGS+=("${MAX_TILES_ARGS[@]}")
fi

docker "${DOCKER_RUN_ARGS[@]}"

echo "Output written to: $OUT_DIR"
