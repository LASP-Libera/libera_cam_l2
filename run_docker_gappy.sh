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
#   ./run_docker_gappy.sh /path/to/LIBERA_INPUT_MANIFEST_....json [stride]
#
# stride defaults to 40, matching run_gappy_local.sh's own default so
# the two are directly comparable.
set -euo pipefail

if [ "$#" -lt 1 ] || [ "$#" -gt 2 ]; then
    echo "Usage: $0 <input-manifest.json> [stride]" >&2
    exit 1
fi

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/docker_common.sh"

detect_docker_platform

IMAGE_NAME="libera_cam_l2"
MANIFEST="$(realpath "$1")"
STRIDE="${2:-40}"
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

echo "Running the gappy orbit loop (stride $STRIDE) in the container -- this processes every ${STRIDE}th tile, same as run_gappy_local.sh. Output: $OUT_DIR"

docker run --rm \
    -v "$(dirname "$MANIFEST")":/app/manifest_in:ro \
    -v "$OUT_DIR":/app/l2/data/orbit_run_gappy_docker \
    "${MOUNT_ARGS[@]}" \
    --platform="$DOCKER_PLATFORM" \
    --entrypoint python \
    "$IMAGE_NAME" \
    l2/run_orbit.py \
    --input-manifest "/app/manifest_in/$(basename "$MANIFEST")" \
    --out-dir /app/l2/data/orbit_run_gappy_docker \
    --stride "$STRIDE"

echo "Output written to: $OUT_DIR"
